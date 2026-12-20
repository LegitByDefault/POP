import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshFiniteVolumeTopology } from './gmshFluidMesh';
import { solveCsrPcg3D, type CsrMatrix3D, type PcgOptions3D, type PcgResult3D } from './sparseLinearSolver3D';

export type TetraPressureBoundaryValues3D = {
  /** Prescribed static pressure in Pa for named Dirichlet boundaries. */
  pressurePa: Record<string, number>;
  /** Named boundaries treated as zero-normal-gradient (impermeable) walls. */
  zeroGradientNames?: string[];
  /** Maximum permitted tangential/normal center-line ratio for TPFA. */
  maximumNonOrthogonality?: number;
};

export type TetraPressureSystem3D = {
  matrix: CsrMatrix3D;
  rightHandSide: Float64Array;
  cellCentersM: [number, number, number][];
  interiorFaceCount: number;
  pressureBoundaryFaceCount: number;
  zeroGradientBoundaryFaceCount: number;
  maximumNonOrthogonality: number;
};

/**
 * Assemble a cell-centred two-point finite-volume pressure Laplacian on a
 * tetrahedral mesh. The method is intentionally restricted to orthogonal
 * center-to-center connections: meshes exceeding the configured
 * non-orthogonality limit are rejected rather than silently receiving an
 * inconsistent TPFA pressure gradient. Prescribed pressure boundaries are
 * Dirichlet; named wall boundaries are homogeneous Neumann.
 *
 * This is the scalar pressure operator only. It does not by itself provide
 * momentum prediction, velocity correction, or a Navier–Stokes solution.
 */
export function assembleTetraPressurePoisson3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  boundaries: TetraPressureBoundaryValues3D,
): TetraPressureSystem3D {
  const count = mesh.tetrahedra.length;
  if (!count || topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count) {
    throw new RangeError('Pressure assembly requires matching non-empty tetrahedral cells and finite-volume topology.');
  }
  const maximumNonOrthogonality = boundaries.maximumNonOrthogonality ?? 0.15;
  if (!Number.isFinite(maximumNonOrthogonality) || maximumNonOrthogonality < 0 || maximumNonOrthogonality >= 1) {
    throw new RangeError('Maximum pressure-operator non-orthogonality must be in [0, 1).');
  }
  const pressureValues = boundaries.pressurePa ?? {};
  for (const [name, value] of Object.entries(pressureValues)) {
    if (!name || !Number.isFinite(value) || value <= 0) throw new RangeError('Prescribed pressure boundaries require non-empty names and positive finite absolute pressures.');
  }
  const zeroGradient = new Set(boundaries.zeroGradientNames ?? ['wall']);
  for (const name of zeroGradient) {
    if (Object.prototype.hasOwnProperty.call(pressureValues, name)) throw new Error('Boundary "' + name + '" cannot be both prescribed-pressure and zero-gradient.');
  }
  if (!Array.isArray(topology.faces) || topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count) {
    throw new RangeError('Pressure assembly requires complete cell-to-face incidence arrays.');
  }
  if (topology.faces.length !== count * 4 - topology.interiorFaceCount) {
    throw new Error('Pressure topology face count is inconsistent with tetrahedral cell and interior-face counts.');
  }
  const cellNodeSets = mesh.tetrahedra.map(cell => new Set(cell.nodeIds));
  if (cellNodeSets.some(nodes => nodes.size !== 4)) {
    throw new Error('Pressure assembly requires four distinct node IDs in every tetrahedron.');
  }
  const incidence = topology.faces.map(() => new Map<number, number>());
  for (let cell = 0; cell < count; cell++) {
    const indices = topology.cellFaceIndices[cell];
    const orientations = topology.cellFaceOrientations[cell];
    if (!Array.isArray(indices) || !Array.isArray(orientations) || indices.length !== orientations.length) {
      throw new RangeError('Pressure assembly found inconsistent cell-face incidence data.');
    }
    if (indices.length !== 4 || new Set(indices).size !== 4) {
      throw new Error('Every tetrahedral pressure cell must reference exactly four distinct faces.');
    }
    for (let local = 0; local < indices.length; local++) {
      const faceIndex = indices[local];
      const orientation = orientations[local];
      if (!Number.isInteger(faceIndex) || faceIndex < 0 || faceIndex >= topology.faces.length ||
          (orientation !== 1 && orientation !== -1) || incidence[faceIndex].has(cell)) {
        throw new RangeError('Pressure assembly found an invalid or duplicate cell-face incidence.');
      }
      incidence[faceIndex].set(cell, orientation);
    }
  }
  for (let index = 0; index < topology.faces.length; index++) {
    const face = topology.faces[index];
    const expected = face.neighborCell === null
      ? [[face.ownerCell, 1]]
      : [[face.ownerCell, 1], [face.neighborCell, -1]];
    const actual = incidence[index];
    if (actual.size !== expected.length || expected.some(([cell, orientation]) => actual.get(cell as number) !== orientation)) {
      throw new Error('Pressure face ' + index + ' does not match its oriented cell-face incidence.');
    }
    const faceNodeSet = new Set(face.nodeIds);
    if (faceNodeSet.size !== 3 || [...faceNodeSet].some(nodeId => !Number.isInteger(nodeId))) {
      throw new Error('Pressure face ' + index + ' has invalid or duplicate node IDs.');
    }
    for (const cellIndex of actual.keys()) {
      if ([...faceNodeSet].some(nodeId => !cellNodeSets[cellIndex].has(nodeId))) {
        throw new Error('Pressure face ' + index + ' references nodes that do not belong to its adjacent tetrahedron.');
      }
    }
  }
  const nodeById = new Map(mesh.nodes.map(node => [node.id, node]));
  const centers = mesh.tetrahedra.map(cell => {
    const points = cell.nodeIds.map(id => nodeById.get(id));
    if (points.some(point => !point)) throw new Error('Pressure assembly found a tetrahedron with a missing node.');
    return [0, 1, 2].map(axis => points.reduce((sum, point) => sum + (axis === 0 ? point!.x : axis === 1 ? point!.y : point!.z), 0) / 4) as [number, number, number];
  });
  const rows = Array.from({ length: count }, () => new Map<number, number>());
  const rhs = new Float64Array(count);
  let interiorFaceCount = 0;
  let pressureBoundaryFaceCount = 0;
  let zeroGradientBoundaryFaceCount = 0;
  let observedMaximumNonOrthogonality = 0;
  const add = (row: number, column: number, value: number) => {
    rows[row].set(column, (rows[row].get(column) ?? 0) + value);
  };
  const geometryCoefficient = (
    delta: [number, number, number],
    normal: [number, number, number],
    area: number,
    description: string,
  ) => {
    const distance = Math.hypot(...delta);
    const normalDistance = delta[0] * normal[0] + delta[1] * normal[1] + delta[2] * normal[2];
    if (!(distance > 0) || !(normalDistance > 0) || !(area > 0) ||
        !Number.isFinite(distance + normalDistance + area)) {
      throw new Error(description + ' has invalid or reversed pressure-center geometry.');
    }
    const tangentialRatio = Math.sqrt(Math.max(0, distance * distance - normalDistance * normalDistance)) / normalDistance;
    observedMaximumNonOrthogonality = Math.max(observedMaximumNonOrthogonality, tangentialRatio);
    if (tangentialRatio > maximumNonOrthogonality) {
      throw new Error(description + ' exceeds the TPFA orthogonality limit (' + tangentialRatio.toPrecision(4) + ' > ' + maximumNonOrthogonality + '); a non-orthogonal correction scheme is required.');
    }
    const coefficient = area / normalDistance;
    if (!(coefficient > 0) || !Number.isFinite(coefficient)) throw new Error(description + ' produced an invalid pressure transmissibility.');
    return coefficient;
  };

  for (const face of topology.faces) {
    if (!Number.isInteger(face.ownerCell) || face.ownerCell < 0 || face.ownerCell >= count ||
        (face.neighborCell !== null && (!Number.isInteger(face.neighborCell) || face.neighborCell < 0 || face.neighborCell >= count || face.neighborCell === face.ownerCell)) ||
        !Number.isFinite(face.areaM2) || face.areaM2 <= 0 ||
        !face.centerM.every(Number.isFinite) || !face.outwardNormal.every(Number.isFinite) ||
        Math.abs(Math.hypot(...face.outwardNormal) - 1) > 1e-8) {
      throw new RangeError('Pressure assembly received invalid finite-volume face geometry or cell indices.');
    }
    const ownerCenter = centers[face.ownerCell];
    if (!ownerCenter) throw new Error('Pressure face owner cell is out of range.');
    if (face.neighborCell !== null) {
      const neighborCenter = centers[face.neighborCell];
      if (!neighborCenter) throw new Error('Pressure face neighbor cell is out of range.');
      const delta = neighborCenter.map((value, axis) => value - ownerCenter[axis]) as [number, number, number];
      const coefficient = geometryCoefficient(delta, face.outwardNormal, face.areaM2, 'Interior face');
      add(face.ownerCell, face.ownerCell, coefficient);
      add(face.ownerCell, face.neighborCell, -coefficient);
      add(face.neighborCell, face.neighborCell, coefficient);
      add(face.neighborCell, face.ownerCell, -coefficient);
      interiorFaceCount++;
      continue;
    }
    const name = face.boundaryName;
    if (!name) throw new Error('Pressure boundary face has no physical name.');
    const delta = face.centerM.map((value, axis) => value - ownerCenter[axis]) as [number, number, number];
    // Even homogeneous-Neumann walls must have valid owner-to-face geometry;
    // otherwise a malformed face can be silently accepted because its flux is zero.
    const normalDistance = delta[0] * face.outwardNormal[0] +
      delta[1] * face.outwardNormal[1] + delta[2] * face.outwardNormal[2];
    if (!(normalDistance > 0) || !Number.isFinite(normalDistance)) {
      throw new Error('Boundary "' + name + '" has invalid or reversed owner-to-face geometry.');
    }
    if (zeroGradient.has(name)) {
      zeroGradientBoundaryFaceCount++;
      continue;
    }
    const prescribed = pressureValues[name];
    if (prescribed === undefined) throw new Error('Pressure boundary "' + name + '" is neither prescribed nor declared zero-gradient.');
    const coefficient = geometryCoefficient(delta, face.outwardNormal, face.areaM2, 'Pressure boundary "' + name + '"');
    add(face.ownerCell, face.ownerCell, coefficient);
    rhs[face.ownerCell] += coefficient * prescribed;
    pressureBoundaryFaceCount++;
  }

  for (const name of Object.keys(pressureValues)) {
    if (!topology.faces.some(face => face.neighborCell === null && face.boundaryName === name)) {
      throw new Error('Prescribed-pressure boundary "' + name + '" does not exist in the mesh topology.');
    }
  }
  for (const name of zeroGradient) {
    if (!topology.faces.some(face => face.neighborCell === null && face.boundaryName === name)) {
      throw new Error('Zero-gradient boundary "' + name + '" does not exist in the mesh topology.');
    }
  }
  if (!pressureBoundaryFaceCount) throw new Error('Pressure Poisson system has no prescribed-pressure boundary and retains a constant-pressure nullspace.');
  const rowOffsets = new Int32Array(count + 1);
  const columns: number[] = [];
  const values: number[] = [];
  for (let row = 0; row < count; row++) {
    const entries = [...rows[row].entries()].sort((a, b) => a[0] - b[0]);
    if (!(rows[row].get(row)! > 0)) throw new Error('Pressure cell ' + row + ' has no positive diagonal coupling.');
    for (const [column, value] of entries) {
      if (!Number.isFinite(value)) throw new Error('Pressure matrix contains a non-finite coefficient.');
      columns.push(column);
      values.push(value);
    }
    rowOffsets[row + 1] = columns.length;
  }
  return {
    matrix: { size: count, rowOffsets, columnIndices: Int32Array.from(columns), values: Float64Array.from(values) },
    rightHandSide: rhs,
    cellCentersM: centers,
    interiorFaceCount,
    pressureBoundaryFaceCount,
    zeroGradientBoundaryFaceCount,
    maximumNonOrthogonality: observedMaximumNonOrthogonality,
  };
}

export type TetraPressureSolveResult3D = TetraPressureSystem3D & { linearSolve: PcgResult3D };

/** Assemble and solve the restricted orthogonal-mesh pressure Laplacian. */
export function solveTetraPressurePoisson3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  boundaries: TetraPressureBoundaryValues3D,
  options: PcgOptions3D = {},
): TetraPressureSolveResult3D {
  const system = assembleTetraPressurePoisson3D(mesh, topology, boundaries);
  return { ...system, linearSolve: solveCsrPcg3D(system.matrix, system.rightHandSide, options) };
}

/**
 * Manufactured pressure-operator fixture on a regular tetrahedron. Its cell
 * centroid-to-face-centroid vectors are exactly normal to the faces, so TPFA
 * is geometrically admissible. Equal inlet/outlet face conductances make the
 * exact one-cell pressure the arithmetic mean of the two Dirichlet values.
 */
export function validateTetraPressurePoisson3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const height = Math.sqrt(2 / 3);
  const nodes = [
    { id: 1, x: 0, y: 0, z: 0 },
    { id: 2, x: 1, y: 0, z: 0 },
    { id: 3, x: 0.5, y: Math.sqrt(3) / 2, z: 0 },
    { id: 4, x: 0.5, y: Math.sqrt(3) / 6, z: height },
  ];
  const faces = [
    { nodeIds: [1, 2, 3] as [number, number, number], physicalTag: 1, physicalName: 'inlet' },
    { nodeIds: [1, 2, 4] as [number, number, number], physicalTag: 2, physicalName: 'outlet' },
    { nodeIds: [2, 3, 4] as [number, number, number], physicalTag: 3, physicalName: 'wall' },
    { nodeIds: [3, 1, 4] as [number, number, number], physicalTag: 3, physicalName: 'wall' },
  ];
  const mesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes,
    tetrahedra: [{ nodeIds: [1, 2, 3, 4], volumeM3: Math.sqrt(2) / 12 }],
    boundaryFaces: faces,
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: { inlet: 1, outlet: 1, wall: 2 },
    totalVolumeM3: Math.sqrt(2) / 12,
    minimumCellVolumeM3: Math.sqrt(2) / 12,
    maximumCellVolumeM3: Math.sqrt(2) / 12,
    connectedComponents: 1,
    minimumCellQuality: 1,
    metersPerNativeUnit: 1,
  };
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const solved = solveTetraPressurePoisson3D(mesh, topology, {
    pressurePa: { inlet: 110_000, outlet: 100_000 },
    zeroGradientNames: ['wall'],
    maximumNonOrthogonality: 1e-10,
  }, { relativeTolerance: 1e-12, absoluteTolerance: 1e-12, maximumIterations: 10 });
  const expectedPressurePa = 105_000;
  const pressureErrorPa = Math.abs(solved.linearSolve.solution[0] - expectedPressurePa);
  const residualPass = solved.linearSolve.converged &&
    solved.linearSolve.residualNorm <= Math.max(1e-12, solved.linearSolve.initialResidualNorm * 1e-12);
  const incidenceRejected = (() => {
    const malformed = {
      ...topology,
      cellFaceOrientations: [topology.cellFaceOrientations[0].slice(1)],
    };
    try {
      assembleTetraPressurePoisson3D(mesh, malformed, {
        pressurePa: { inlet: 110_000, outlet: 100_000 },
        zeroGradientNames: ['wall'],
        maximumNonOrthogonality: 1e-10,
      });
      return false;
    } catch { return true; }
  })();
  const missingBoundaryRejected = (() => {
    try {
      assembleTetraPressurePoisson3D(mesh, topology, {
        pressurePa: { inlet: 110_000, outlet: 100_000, missing: 105_000 },
        zeroGradientNames: ['wall'],
        maximumNonOrthogonality: 1e-10,
      });
      return false;
    } catch { return true; }
  })();
  const reversedWallRejected = (() => {
    const malformed = {
      ...topology,
      faces: topology.faces.map((face, index) => index === 2
        ? { ...face, outwardNormal: face.outwardNormal.map(value => -value) as [number, number, number] }
        : face),
    };
    try {
      assembleTetraPressurePoisson3D(mesh, malformed, {
        pressurePa: { inlet: 110_000, outlet: 100_000 },
        zeroGradientNames: ['wall'],
        maximumNonOrthogonality: 1e-10,
      });
      return false;
    } catch { return true; }
  })();
  const checks = [
    { name: 'Orthogonal tetrahedron assembles two pressure and two wall faces', passed: solved.pressureBoundaryFaceCount === 2 && solved.zeroGradientBoundaryFaceCount === 2, value: solved.pressureBoundaryFaceCount + solved.zeroGradientBoundaryFaceCount, limit: 4 },
    { name: 'Manufactured equal-conductance pressure solution matches 105 kPa', passed: pressureErrorPa < 1e-7, value: pressureErrorPa, limit: 1e-7 },
    { name: 'Pressure Poisson PCG residual converges to tolerance', passed: residualPass, value: solved.linearSolve.residualNorm, limit: Math.max(1e-12, solved.linearSolve.initialResidualNorm * 1e-12) },
    { name: 'Malformed cell-face incidence is rejected', passed: incidenceRejected, value: incidenceRejected ? 0 : 1, limit: 0 },
    { name: 'Unknown prescribed-pressure boundary is rejected', passed: missingBoundaryRejected, value: missingBoundaryRejected ? 0 : 1, limit: 0 },
    { name: 'Reversed zero-gradient wall face is rejected', passed: reversedWallRejected, value: reversedWallRejected ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
