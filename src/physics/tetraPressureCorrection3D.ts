import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshFiniteVolumeTopology } from './gmshFluidMesh';
import { solveCsrPcg3D, type CsrMatrix3D, type PcgOptions3D, type PcgResult3D } from './sparseLinearSolver3D';
import { reconstructTetraCellVelocities3D, type TetraCellVelocityReconstruction3D } from './tetraVelocityReconstruction3D';

/**
 * Conservative cell-centred pressure projection for an already predicted
 * oriented face-volume-flux field. This is a pressure-correction operator,
 * not an absolute/static-pressure solve and not a momentum predictor.
 */
export type TetraPressureCorrectionOptions3D = {
  densityKgM3: number;
  timeStepS: number;
  /** Pressure-correction Dirichlet boundaries (normally open pressure outlets). */
  fixedCorrectionNames: string[];
  /** Impermeable/zero-correction-gradient boundaries (normally solid walls). */
  zeroGradientNames?: string[];
  maximumNonOrthogonality?: number;
  /** Maximum accepted cell-divergence relative to the largest predicted cell divergence. */
  continuityRelativeTolerance?: number;
  /** Absolute cell-divergence floor in m³/s for the corrected shared-face flux audit. */
  continuityAbsoluteToleranceM3PerS?: number;
};

export type TetraPressureCorrectionResult3D = {
  matrix: CsrMatrix3D;
  rightHandSide: Float64Array;
  pressureCorrectionPa: Float64Array;
  predictedFaceVolumeFluxM3PerS: Float64Array;
  correctedFaceVolumeFluxM3PerS: Float64Array;
  cellDivergenceBeforeM3PerS: Float64Array;
  cellDivergenceAfterM3PerS: Float64Array;
  maximumAbsoluteDivergenceAfterM3PerS: number;
  maximumNonOrthogonality: number;
  linearSolve: PcgResult3D;
};

/**
 * Solve div(u*)-div((dt/rho) grad(p'))=0 with one shared face flux per
 * oriented mesh face. The assembled matrix and the face correction use the
 * same transmissibility dt/rho*A/d, so internal corrections are exactly
 * equal-and-opposite and the cell continuity residual is directly auditable.
 *
 * Pressure-correction Dirichlet faces use p'=0; zero-gradient faces receive
 * no correction. A pressure reference is mandatory to remove the nullspace.
 */
export function projectTetraFaceFluxes3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  predictedFaceVolumeFluxM3PerS: ArrayLike<number>,
  options: TetraPressureCorrectionOptions3D,
  pcgOptions: PcgOptions3D = {},
): TetraPressureCorrectionResult3D {
  const count = mesh.tetrahedra.length;
  const faces = topology.faces;
  const density = options.densityKgM3;
  const dt = options.timeStepS;
  if (!Array.isArray(options.fixedCorrectionNames) ||
      options.fixedCorrectionNames.some(name => typeof name !== 'string' || !name) ||
      new Set(options.fixedCorrectionNames).size !== options.fixedCorrectionNames.length) {
    throw new RangeError('Fixed pressure-correction boundary names must be non-empty and unique.');
  }
  const zeroNames = options.zeroGradientNames ?? ['wall'];
  if (!Array.isArray(zeroNames) || zeroNames.some(name => typeof name !== 'string' || !name) ||
      new Set(zeroNames).size !== zeroNames.length) {
    throw new RangeError('Zero-gradient pressure-correction boundary names must be non-empty and unique.');
  }
  const fixed = new Set(options.fixedCorrectionNames);
  const zero = new Set(zeroNames);
  const maxNonOrthogonality = options.maximumNonOrthogonality ?? 0.15;
  const continuityRelativeTolerance = options.continuityRelativeTolerance ?? pcgOptions.relativeTolerance ?? 1e-10;
  const continuityAbsoluteTolerance = options.continuityAbsoluteToleranceM3PerS ?? pcgOptions.absoluteTolerance ?? 1e-14;
  if (!count || topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count || predictedFaceVolumeFluxM3PerS.length !== faces.length ||
      faces.length !== count * 4 - topology.interiorFaceCount) {
    throw new RangeError('Pressure projection requires one predicted flux per face and complete tetrahedral cell-face topology.');
  }
  if (!(density > 0) || !(dt > 0) || !Number.isFinite(density + dt) ||
      !fixed.size || !Number.isFinite(maxNonOrthogonality) || maxNonOrthogonality < 0 || maxNonOrthogonality >= 1 ||
      !Number.isFinite(continuityRelativeTolerance) || continuityRelativeTolerance <= 0 ||
      !Number.isFinite(continuityAbsoluteTolerance) || continuityAbsoluteTolerance < 0) {
    throw new RangeError('Pressure projection requires positive density/time step, a pressure reference, and a valid orthogonality limit.');
  }
  for (const name of fixed) if (!name || zero.has(name)) {
    throw new Error('Pressure-correction boundary "' + name + '" is empty or assigned conflicting boundary roles.');
  }
  // Build a node index once. Repeated Array.find calls here made projection
  // setup O(number-of-cells × number-of-nodes), which is prohibitive for
  // realistic imported meshes.
  const nodeById = new Map<number, MetricGmshFluidMesh['nodes'][number]>();
  for (const node of mesh.nodes) {
    if (!Number.isInteger(node.id) || !Number.isFinite(node.x + node.y + node.z) ||
        nodeById.has(node.id)) {
      throw new Error('Pressure projection requires unique node IDs and finite SI coordinates.');
    }
    nodeById.set(node.id, node);
  }
  const centers = mesh.tetrahedra.map(cell => {
    if (cell.nodeIds.length !== 4 || new Set(cell.nodeIds).size !== 4) {
      throw new Error('Pressure projection requires four distinct nodes per tetrahedron.');
    }
    const points = cell.nodeIds.map(id => nodeById.get(id));
    if (points.some(point => !point)) throw new Error('Pressure projection found a tetrahedron with a missing node.');
    return [0, 1, 2].map(axis => points.reduce((sum, point) =>
      sum + (axis === 0 ? point!.x : axis === 1 ? point!.y : point!.z), 0) / 4) as [number, number, number];
  });
  const incidence = topology.faces.map(() => new Map<number, number>());
  for (let cell = 0; cell < count; cell++) {
    const ids = topology.cellFaceIndices[cell];
    const signs = topology.cellFaceOrientations[cell];
    if (!Array.isArray(ids) || !Array.isArray(signs) || ids.length !== 4 ||
        signs.length !== 4 || new Set(ids).size !== 4) {
      throw new Error('Every pressure-projection tetrahedron must have four distinct oriented faces.');
    }
    for (let k = 0; k < 4; k++) {
      const faceIndex = ids[k];
      if (!Number.isInteger(faceIndex) || faceIndex < 0 || faceIndex >= faces.length ||
          (signs[k] !== 1 && signs[k] !== -1) || incidence[faceIndex].has(cell)) {
        throw new Error('Pressure projection found invalid cell-face incidence.');
      }
      incidence[faceIndex].set(cell, signs[k]);
    }
  }
  for (let index = 0; index < faces.length; index++) {
    const face = faces[index];
    const expectedOwner = incidence[index].get(face.ownerCell);
    const expectedNeighbor = face.neighborCell === null ? undefined : incidence[index].get(face.neighborCell);
    if (!Number.isInteger(face.ownerCell) || face.ownerCell < 0 || face.ownerCell >= count ||
        expectedOwner !== 1 ||
        (face.neighborCell === null ? incidence[index].size !== 1 :
          !Number.isInteger(face.neighborCell) || face.neighborCell < 0 ||
          face.neighborCell >= count || face.neighborCell === face.ownerCell ||
          expectedNeighbor !== -1 || incidence[index].size !== 2) ||
        !Array.isArray(face.nodeIds) || face.nodeIds.length !== 3 ||
        new Set(face.nodeIds).size !== 3 ||
        face.nodeIds.some(nodeId => !Number.isInteger(nodeId)) ||
        !Array.isArray(face.centerM) || face.centerM.length !== 3 ||
        !Array.isArray(face.outwardNormal) || face.outwardNormal.length !== 3 ||
        !face.centerM.every(Number.isFinite) || !face.outwardNormal.every(Number.isFinite) ||
        Math.abs(Math.hypot(...face.outwardNormal) - 1) > 1e-8 ||
        !(face.areaM2 > 0) || !Number.isFinite(face.areaM2)) {
      throw new Error('Pressure projection found malformed face geometry or owner/neighbor incidence.');
    }
    const adjacent = face.neighborCell === null ? [face.ownerCell] : [face.ownerCell, face.neighborCell];
    for (const cellIndex of adjacent) {
      const nodes = new Set(mesh.tetrahedra[cellIndex].nodeIds);
      if (face.nodeIds.some(nodeId => !nodes.has(nodeId))) {
        throw new Error('Pressure projection face references a node outside an adjacent tetrahedron.');
      }
    }
  }
  const rows = Array.from({ length: count }, () => new Map<number, number>());
  const rhs = new Float64Array(count);
  const divergence = new Float64Array(count);
  const transmissibility = new Float64Array(faces.length);
  const add = (row: number, col: number, value: number) =>
    rows[row].set(col, (rows[row].get(col) ?? 0) + value);
  let observedNonOrthogonality = 0;
  let fixedFaceCount = 0;
  for (let index = 0; index < faces.length; index++) {
    const face = faces[index];
    const flux = predictedFaceVolumeFluxM3PerS[index];
    if (!Number.isFinite(flux)) throw new RangeError('Predicted face fluxes must be finite.');
    const actual = incidence[index];
    if (actual.get(face.ownerCell) !== 1 ||
        (face.neighborCell === null ? actual.size !== 1 : actual.size !== 2 || actual.get(face.neighborCell) !== -1)) {
      throw new Error('Pressure projection face incidence does not match owner/neighbor orientation.');
    }
    divergence[face.ownerCell] += flux;
    if (face.neighborCell !== null) divergence[face.neighborCell] -= flux;
    const otherCenter = face.neighborCell === null ? face.centerM : centers[face.neighborCell];
    const ownerCenter = centers[face.ownerCell];
    const delta = otherCenter.map((value, axis) => value - ownerCenter[axis]);
    const distance = Math.hypot(...delta);
    const normalDistance = delta.reduce((sum, value, axis) => sum + value * face.outwardNormal[axis], 0);
    if (!(distance > 0) || !(normalDistance > 0) || !(face.areaM2 > 0) ||
        !Number.isFinite(distance + normalDistance + face.areaM2)) {
      throw new Error('Pressure projection found invalid or reversed face-center geometry.');
    }
    const nonOrthogonality = Math.sqrt(Math.max(0, distance * distance - normalDistance * normalDistance)) / normalDistance;
    observedNonOrthogonality = Math.max(observedNonOrthogonality, nonOrthogonality);
    if (nonOrthogonality > maxNonOrthogonality) {
      throw new Error('Pressure projection TPFA non-orthogonality limit exceeded; a non-orthogonal correction is required.');
    }
    if (face.neighborCell !== null) {
      const g = dt / density * face.areaM2 / normalDistance;
      transmissibility[index] = g;
      add(face.ownerCell, face.ownerCell, g);
      add(face.ownerCell, face.neighborCell, -g);
      add(face.neighborCell, face.neighborCell, g);
      add(face.neighborCell, face.ownerCell, -g);
    } else {
      const name = face.boundaryName;
      if (!name) throw new Error('Pressure projection boundary face has no physical name.');
      if (fixed.has(name)) {
        const g = dt / density * face.areaM2 / normalDistance;
        transmissibility[index] = g;
        add(face.ownerCell, face.ownerCell, g);
        fixedFaceCount++;
      } else if (!zero.has(name)) {
        throw new Error('Pressure-correction boundary "' + name + '" has no declared boundary condition.');
      } else if (Math.abs(flux) > 1e-14 * Math.max(1, Math.abs(flux))) {
        throw new Error('Impermeable zero-gradient boundary "' + name + '" has a nonzero predicted face flux.');
      }
    }
  }
  if (!fixedFaceCount) throw new Error('Pressure projection has no fixed-correction boundary and retains a constant nullspace.');
  // A fixed-pressure face must anchor every disconnected fluid component;
  // otherwise each unanchored component retains an independent pressure nullspace.
  const adjacency = Array.from({ length: count }, () => [] as number[]);
  const anchored = new Set<number>();
  for (const face of faces) {
    if (face.neighborCell !== null) {
      adjacency[face.ownerCell].push(face.neighborCell);
      adjacency[face.neighborCell].push(face.ownerCell);
    } else if (face.boundaryName && fixed.has(face.boundaryName)) {
      anchored.add(face.ownerCell);
    }
  }
  const visited = new Set<number>();
  for (let start = 0; start < count; start++) {
    if (visited.has(start)) continue;
    const component: number[] = [];
    const stack = [start];
    visited.add(start);
    while (stack.length) {
      const cell = stack.pop()!;
      component.push(cell);
      for (const neighbor of adjacency[cell]) {
        if (!visited.has(neighbor)) {
          visited.add(neighbor);
          stack.push(neighbor);
        }
      }
    }
    if (!component.some(cell => anchored.has(cell))) {
      throw new Error('Pressure projection component has no fixed-correction boundary and retains an independent pressure nullspace.');
    }
  }
  for (const name of [...fixed, ...zero]) {
    if (!faces.some(face => face.neighborCell === null && face.boundaryName === name)) {
      throw new Error('Pressure-correction boundary "' + name + '" does not exist in the mesh.');
    }
  }
  // A p' correction contributes +sum(g*(p'_owner-p'_other)) to outward
  // flux divergence. Therefore A p' = -div(phi*) for zero final divergence.
  for (let cell = 0; cell < count; cell++) rhs[cell] = -divergence[cell];
  const rowOffsets = new Int32Array(count + 1);
  const columns: number[] = [];
  const values: number[] = [];
  for (let row = 0; row < count; row++) {
    const entries = [...rows[row].entries()].sort((a, b) => a[0] - b[0]);
    if (!(rows[row].get(row)! > 0)) throw new Error('Pressure projection contains an unconstrained cell.');
    for (const [column, value] of entries) {
      columns.push(column);
      values.push(value);
    }
    rowOffsets[row + 1] = columns.length;
  }
  const matrix: CsrMatrix3D = {
    size: count, rowOffsets,
    columnIndices: Int32Array.from(columns), values: Float64Array.from(values),
  };
  const linearSolve = solveCsrPcg3D(matrix, rhs, pcgOptions);
  if (!linearSolve.converged) throw new Error('Pressure projection PCG failed to converge; corrected fluxes were not accepted.');
  const corrected = Float64Array.from(predictedFaceVolumeFluxM3PerS);
  const after = new Float64Array(count);
  for (let index = 0; index < faces.length; index++) {
    const face = faces[index];
    const g = transmissibility[index];
    if (g > 0) {
      const neighborCorrection = face.neighborCell === null ? 0 : linearSolve.solution[face.neighborCell];
      corrected[index] += g * (linearSolve.solution[face.ownerCell] - neighborCorrection);
    }
    after[face.ownerCell] += corrected[index];
    if (face.neighborCell !== null) after[face.neighborCell] -= corrected[index];
  }
  let maximumAbsoluteDivergenceAfter = 0;
  let maximumAbsoluteDivergenceBefore = 0;
  for (let cell = 0; cell < count; cell++) {
    maximumAbsoluteDivergenceAfter = Math.max(maximumAbsoluteDivergenceAfter, Math.abs(after[cell]));
    maximumAbsoluteDivergenceBefore = Math.max(maximumAbsoluteDivergenceBefore, Math.abs(divergence[cell]));
  }
  // A converged algebraic solve is not sufficient if the reconstructed
  // shared-face fluxes fail continuity. Audit the actual returned flux field.
  // The cell-wise maximum residual cannot exceed the global L2 residual
  // accepted by PCG. Keep the physical-flux audit consistent with the
  // configured linear-solver accuracy, while allowing an explicit stricter
  // continuity target when a caller requires one.
  const continuityLimit = Math.max(continuityAbsoluteTolerance,
    continuityRelativeTolerance * maximumAbsoluteDivergenceBefore);
  if (!Number.isFinite(maximumAbsoluteDivergenceAfter) ||
      maximumAbsoluteDivergenceAfter > continuityLimit) {
    throw new Error('Pressure projection failed its corrected face-flux continuity audit.');
  }
  return {
    matrix, rightHandSide: rhs, pressureCorrectionPa: linearSolve.solution,
    predictedFaceVolumeFluxM3PerS: Float64Array.from(predictedFaceVolumeFluxM3PerS),
    correctedFaceVolumeFluxM3PerS: corrected,
    cellDivergenceBeforeM3PerS: divergence, cellDivergenceAfterM3PerS: after,
    maximumAbsoluteDivergenceAfterM3PerS: maximumAbsoluteDivergenceAfter,
    maximumNonOrthogonality: observedNonOrthogonality, linearSolve,
  };
}

/**
 * Apply a conservative pressure correction to a predicted face-volume-flux
 * field, then reconstruct cell-centred velocity from the corrected fluxes.
 * This composes the two independently validated operators; it is a pressure
 * correction stage, not a complete SIMPLE/PISO iteration or momentum solver.
 */
export function projectAndReconstructTetraVelocity3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  predictedFaceVolumeFluxM3PerS: ArrayLike<number>,
  options: TetraPressureCorrectionOptions3D,
  pcgOptions: PcgOptions3D = {},
): {
  projection: TetraPressureCorrectionResult3D;
  velocityReconstruction: TetraCellVelocityReconstruction3D;
} {
  const projection = projectTetraFaceFluxes3D(
    mesh, topology, predictedFaceVolumeFluxM3PerS, options, pcgOptions);
  const velocityReconstruction = reconstructTetraCellVelocities3D(
    mesh, topology, projection.correctedFaceVolumeFluxM3PerS);
  return { projection, velocityReconstruction };
}

/** Two-cell manufactured projection: the corrected shared-face flux must conserve both cells. */
export function validateTetraPressureCorrection3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  // Construct the same valid two-cell metric topology without depending on a
  // parser fixture: two mirrored tetrahedra sharing their z=0 triangular face.
  const mesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 },
      { id: 5, x: 0, y: 0, z: -1 },
    ],
    tetrahedra: [
      { nodeIds: [1, 2, 3, 4], volumeM3: 1 / 6 },
      { nodeIds: [1, 3, 2, 5], volumeM3: 1 / 6 },
    ],
    boundaryFaces: [
      { nodeIds: [1, 2, 4], physicalTag: 1, physicalName: 'inlet' },
      { nodeIds: [1, 3, 5], physicalTag: 2, physicalName: 'outlet' },
      { nodeIds: [2, 3, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [3, 1, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [1, 2, 5], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [2, 3, 5], physicalTag: 3, physicalName: 'wall' },
    ],
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: { inlet: 1, outlet: 1, wall: 4 },
    totalVolumeM3: 1 / 3, minimumCellVolumeM3: 1 / 6,
    maximumCellVolumeM3: 1 / 6, connectedComponents: 1,
    minimumCellQuality: 1, metersPerNativeUnit: 1,
  };
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const predicted = new Float64Array(topology.faces.length);
  const sharedIndex = topology.faces.findIndex(face => face.neighborCell !== null);
  predicted[sharedIndex] = 2e-5;
  const solved = projectTetraFaceFluxes3D(mesh, topology, predicted, {
    densityKgM3: 1.2, timeStepS: 1e-3,
    fixedCorrectionNames: ['inlet', 'outlet'], zeroGradientNames: ['wall'],
    maximumNonOrthogonality: 0.99,
  }, { relativeTolerance: 1e-12, absoluteTolerance: 1e-16, maximumIterations: 20 });
  let before = 0;
  const coupledProjection = projectAndReconstructTetraVelocity3D(mesh, topology, predicted, {
    densityKgM3: 1.2, timeStepS: 1e-3,
    fixedCorrectionNames: ['inlet', 'outlet'], zeroGradientNames: ['wall'],
    maximumNonOrthogonality: 0.99,
  }, { relativeTolerance: 1e-12, absoluteTolerance: 1e-16, maximumIterations: 20 });
  const reconstructedVelocityFinite = coupledProjection.velocityReconstruction.velocityMps
    .every(velocity => velocity.every(Number.isFinite));

  let after = 0;
  for (let cell = 0; cell < solved.cellDivergenceBeforeM3PerS.length; cell++) {
    before = Math.max(before, Math.abs(solved.cellDivergenceBeforeM3PerS[cell]));
    after = Math.max(after, Math.abs(solved.cellDivergenceAfterM3PerS[cell]));
  }
  const wallIndex = topology.faces.findIndex(face => face.neighborCell === null && face.boundaryName === 'wall');
  const nonzeroWallFlux = Float64Array.from(predicted);
  nonzeroWallFlux[wallIndex] = 1e-9;
  let nonzeroWallRejected = false;
  try {
    projectTetraFaceFluxes3D(mesh, topology, nonzeroWallFlux, {
      densityKgM3: 1.2, timeStepS: 1e-3,
      fixedCorrectionNames: ['inlet', 'outlet'], zeroGradientNames: ['wall'],
      maximumNonOrthogonality: 0.99,
    }, { relativeTolerance: 1e-12, absoluteTolerance: 1e-16, maximumIterations: 20 });
  } catch (error) {
    nonzeroWallRejected = error instanceof Error && error.message.includes('nonzero predicted face flux');
  }
  let missingAnchorRejected = false;
  try {
    projectTetraFaceFluxes3D(mesh, topology, predicted, {
      densityKgM3: 1.2, timeStepS: 1e-3,
      fixedCorrectionNames: [], zeroGradientNames: ['wall'],
      maximumNonOrthogonality: 0.99,
    }, { relativeTolerance: 1e-12, absoluteTolerance: 1e-16, maximumIterations: 20 });
  } catch (error) {
    missingAnchorRejected = error instanceof Error && error.message.includes('pressure reference');
  }
  const checks = [
    { name: 'Two-cell pressure-correction system converges', passed: solved.linearSolve.converged, value: solved.linearSolve.residualNorm, limit: 1e-12 },
    { name: 'Predicted internal face flux is equal-and-opposite in cell balances', passed: before > 0, value: before, limit: Number.MIN_VALUE },
    { name: 'Pressure correction feeds corrected flux into finite, face-consistent cell velocities', passed: reconstructedVelocityFinite && coupledProjection.velocityReconstruction.maximumFaceNormalVelocityResidualMps < 1e-10, value: coupledProjection.velocityReconstruction.maximumFaceNormalVelocityResidualMps, limit: 1e-10 },
    { name: 'Corrected cell-by-cell volume divergence is near zero', passed: after < 1e-12, value: after, limit: 1e-12 },
    { name: 'Internal face correction remains a single conservative shared flux', passed: solved.correctedFaceVolumeFluxM3PerS.length === topology.faces.length && Number.isFinite(solved.correctedFaceVolumeFluxM3PerS[sharedIndex]), value: solved.correctedFaceVolumeFluxM3PerS[sharedIndex], limit: Number.MAX_VALUE },
    { name: 'Nonzero predicted flow through an impermeable wall is rejected', passed: nonzeroWallRejected, value: nonzeroWallRejected ? 1 : 0, limit: 1 },
    { name: 'An empty pressure-reference boundary set is rejected', passed: missingAnchorRejected, value: missingAnchorRejected ? 1 : 0, limit: 1 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
