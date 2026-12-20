export type Vector3M = [number, number, number];

import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshFiniteVolumeTopology } from './gmshFluidMesh';

/**
 * Reconstruct scalar gradients directly from an SI tetrahedral mesh and its
 * finite-volume face topology. The cell-neighbor stencil is derived from
 * interior faces, so callers cannot accidentally supply a stencil unrelated
 * to the mesh. Boundary cells with fewer than three independent neighbors
 * are rejected by the underlying rank-checked least-squares reconstruction.
 */
export function reconstructTetraCellScalarGradientsFromTopology3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  scalarValues: number[],
): TetraScalarGradientResult3D {
  const count = mesh.tetrahedra.length;
  if (!count || !Number.isFinite(mesh.metersPerNativeUnit) || mesh.metersPerNativeUnit <= 0 ||
      scalarValues.length !== count || topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count) {
    throw new RangeError('Topology-based scalar gradients require one scalar and valid face incidence per tetrahedron.');
  }
  const nodeById = new Map(mesh.nodes.map(node => [node.id, node]));
  if (nodeById.size !== mesh.nodes.length) throw new Error('Topology-based scalar gradients require unique mesh node IDs.');
  const centers = mesh.tetrahedra.map((cell, index) => {
    if (cell.nodeIds.length !== 4 || new Set(cell.nodeIds).size !== 4 ||
        !Number.isFinite(cell.volumeM3) || cell.volumeM3 <= 0) {
      throw new Error('Topology-based scalar gradients require valid tetrahedron ' + index + '.');
    }
    const points = cell.nodeIds.map(id => nodeById.get(id));
    if (points.some(point => !point || ![point.x, point.y, point.z].every(Number.isFinite))) {
      throw new Error('Topology-based scalar gradients found missing or non-finite cell nodes.');
    }
    return [0, 1, 2].map(axis => points.reduce((sum, point) =>
      sum + (axis === 0 ? point!.x : axis === 1 ? point!.y : point!.z), 0) *
      mesh.metersPerNativeUnit / 4) as Vector3M;
  });
  const neighbors = Array.from({ length: count }, () => new Set<number>());
  for (const face of topology.faces) {
    if (!Number.isInteger(face.ownerCell) || face.ownerCell < 0 || face.ownerCell >= count) {
      throw new Error('Topology-based scalar gradients found an invalid face owner.');
    }
    if (face.neighborCell !== null) {
      if (!Number.isInteger(face.neighborCell) || face.neighborCell < 0 ||
          face.neighborCell >= count || face.neighborCell === face.ownerCell) {
        throw new Error('Topology-based scalar gradients found an invalid face neighbor.');
      }
      neighbors[face.ownerCell].add(face.neighborCell);
      neighbors[face.neighborCell].add(face.ownerCell);
    }
  }
  const incidenceByFace = topology.faces.map(() => new Map<number, number>());
  for (let cell = 0; cell < count; cell++) {
    const incidence = topology.cellFaceIndices[cell];
    const signs = topology.cellFaceOrientations[cell];
    if (!Array.isArray(incidence) || incidence.length !== 4 ||
        !Array.isArray(signs) || signs.length !== 4 ||
        new Set(incidence).size !== 4 ||
        incidence.some((faceIndex, local) => !Number.isInteger(faceIndex) ||
          faceIndex < 0 || faceIndex >= topology.faces.length ||
          (signs[local] !== 1 && signs[local] !== -1))) {
      throw new Error('Topology-based scalar gradients found malformed cell-face incidence for cell ' + cell + '.');
    }
    for (let local = 0; local < 4; local++) {
      const faceIndex = incidence[local];
      if (incidenceByFace[faceIndex].has(cell)) {
        throw new Error('Topology-based scalar gradients found duplicate face incidence.');
      }
      incidenceByFace[faceIndex].set(cell, signs[local]);
    }
  }
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    const incidence = incidenceByFace[faceIndex];
    if (incidence.get(face.ownerCell) !== 1 ||
        (face.neighborCell === null ? incidence.size !== 1 :
          incidence.get(face.neighborCell) !== -1 || incidence.size !== 2)) {
      throw new Error('Topology-based scalar gradients found inconsistent owner/neighbor face orientation.');
    }
  }
  return reconstructTetraCellScalarGradients3D(centers, scalarValues,
    neighbors.map(stencil => [...stencil]));
}

export type TetraScalarGradientResult3D = {
  gradientsPerM: Vector3M[];
  maximumConditionPivotRatio: number;
};

/**
 * Reconstruct ∇·u and ∇(∇·u) from cell-centred velocity samples using the
 * same rank-checked least-squares neighbor stencils at both stages.
 * Stencils must be sufficiently rich for every cell; no boundary extrapolation
 * or silently degraded one-sided fallback is performed.
 */
export function reconstructTetraVelocityDivergenceGradient3D(
  cellCentersM: Vector3M[],
  cellVelocityMps: Vector3M[],
  cellNeighborIndices: number[][],
): {
  divergencePerS: number[];
  divergenceGradientPerMpsM: Vector3M[];
  maximumConditionPivotRatio: number;
} {
  const count = cellCentersM.length;
  if (!count || cellVelocityMps.length !== count ||
      cellVelocityMps.some(velocity => !Array.isArray(velocity) ||
        velocity.length !== 3 || !velocity.every(Number.isFinite))) {
    throw new RangeError('Velocity-divergence reconstruction requires one finite 3D velocity per cell center.');
  }
  // Keep stencil cardinality validation at this API boundary. Without it, a
  // malformed outer stencil array falls through to the scalar helper and is
  // misreported as a scalar/center data mismatch, obscuring the bad input.
  if (!Array.isArray(cellNeighborIndices) || cellNeighborIndices.length !== count) {
    throw new RangeError(
      'Velocity-divergence reconstruction requires one neighbor stencil per cell center: centers=' +
      count + ', neighborStencils=' + (Array.isArray(cellNeighborIndices) ? cellNeighborIndices.length : 'not-an-array') + '.',
    );
  }
  const reconstructNamedScalar = (stage: string, values: number[]) => {
    try {
      return reconstructTetraCellScalarGradients3D(cellCentersM, values, cellNeighborIndices);
    } catch (cause) {
      const detail = cause instanceof Error ? cause.message : String(cause);
      throw new Error('Velocity-divergence reconstruction ' + stage + ': ' + detail);
    }
  };
  const componentGradients = [0, 1, 2].map(component =>
    reconstructNamedScalar(
      'velocity component ' + component,
      cellVelocityMps.map(velocity => velocity[component]),
    ));
  // Divergence is the trace of the velocity-gradient tensor at each cell:
  // du_x/dx + du_y/dy + du_z/dz. The componentGradients array has three
  // entries (components), while each entry contains one gradient per cell;
  // mapping over components here incorrectly produced only three divergence
  // samples and summed each component's three spatial derivatives.
  const divergencePerS = Array.from({ length: count }, (_, cell) =>
    componentGradients[0].gradientsPerM[cell][0] +
    componentGradients[1].gradientsPerM[cell][1] +
    componentGradients[2].gradientsPerM[cell][2]);
  const divergenceGradient = reconstructNamedScalar('cell-divergence gradient', divergencePerS);
  return {
    divergencePerS,
    divergenceGradientPerMpsM: divergenceGradient.gradientsPerM,
    maximumConditionPivotRatio: Math.max(
      divergenceGradient.maximumConditionPivotRatio,
      ...componentGradients.map(result => result.maximumConditionPivotRatio),
    ),
  };
}

/**
 * Reconstruct cell-centred scalar gradients with a finite-volume
 * Green–Gauss face sum. Interior face values are linearly averaged; named
 * Dirichlet boundary values are supplied by physical group; other boundaries
 * use the owner-cell value (zero normal gradient). Unlike a neighbor-only
 * least-squares stencil, this remains defined for single-cell boundary
 * tetrahedra and preserves constant fields exactly.
 */
export function reconstructTetraCellScalarGradientsGreenGauss3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  scalarValues: ArrayLike<number>,
  dirichletBoundaryValues: Record<string, number> = {},
): Vector3M[] {
  const count = mesh.tetrahedra.length;
  if (!count || scalarValues.length !== count ||
      topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count ||
      !Array.from(scalarValues).every(Number.isFinite) ||
      Object.entries(dirichletBoundaryValues).some(([name, value]) => !name || !Number.isFinite(value))) {
    throw new RangeError('Green–Gauss gradients require finite cell scalars and valid tetrahedral topology.');
  }
  const gradients = Array.from({ length: count }, () => [0, 0, 0] as Vector3M);
  const seen = new Set<string>();
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    const owner = face.ownerCell;
    if (!Number.isInteger(owner) || owner < 0 || owner >= count ||
        !(face.areaM2 > 0) || !Number.isFinite(face.areaM2) ||
        !Array.isArray(face.outwardNormal) || face.outwardNormal.length !== 3 ||
        !face.outwardNormal.every(Number.isFinite) ||
        Math.abs(Math.hypot(...face.outwardNormal) - 1) > 1e-8) {
      throw new Error('Green–Gauss gradient found invalid face geometry or owner index.');
    }
    const other = face.neighborCell;
    let faceValue: number;
    if (other !== null) {
      if (!Number.isInteger(other) || other < 0 || other >= count || other === owner) {
        throw new Error('Green–Gauss gradient found invalid interior-face neighbor.');
      }
      faceValue = 0.5 * (scalarValues[owner] + scalarValues[other]);
      for (let axis = 0; axis < 3; axis++) {
        const contribution = faceValue * face.areaM2 * face.outwardNormal[axis];
        gradients[owner][axis] += contribution;
        gradients[other][axis] -= contribution;
      }
    } else {
      if (!face.boundaryName) throw new Error('Green–Gauss boundary face has no physical name.');
      const prescribed = dirichletBoundaryValues[face.boundaryName];
      faceValue = prescribed === undefined ? scalarValues[owner] : prescribed;
      for (let axis = 0; axis < 3; axis++) {
        gradients[owner][axis] += faceValue * face.areaM2 * face.outwardNormal[axis];
      }
      seen.add(face.boundaryName);
    }
  }
  for (const name of Object.keys(dirichletBoundaryValues)) {
    if (!seen.has(name)) throw new Error('Green–Gauss Dirichlet boundary "' + name + '" is not present in the mesh.');
  }
  return gradients.map((gradient, cell) => {
    const volume = mesh.tetrahedra[cell].volumeM3;
    if (!(volume > 0) || !Number.isFinite(volume)) {
      throw new Error('Green–Gauss gradient requires positive finite cell volume.');
    }
    const result = gradient.map(value => value / volume) as Vector3M;
    if (!result.every(Number.isFinite)) throw new Error('Green–Gauss gradient produced a non-finite result.');
    return result;
  });
}

/**
 * Compute cell-centred divergence from one conservative, owner-oriented
 * volumetric flux per mesh face. Internal face fluxes are applied with equal
 * and opposite signs to adjacent cells; the result is div(u) in 1/s.
 */
export function computeTetraFaceFluxDivergence3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  faceVolumeFluxM3PerS: ArrayLike<number>,
): number[] {
  const count = mesh.tetrahedra.length;
  if (!count || faceVolumeFluxM3PerS.length !== topology.faces.length ||
      topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count) {
    throw new RangeError('Face-flux divergence requires one finite volume flux per face and complete tetrahedral incidence.');
  }
  const netOutflow = new Float64Array(count);
  const incidence = topology.faces.map(() => new Map<number, number>());
  for (let cell = 0; cell < count; cell++) {
    const faceIndices = topology.cellFaceIndices[cell];
    const orientations = topology.cellFaceOrientations[cell];
    if (!Array.isArray(faceIndices) || faceIndices.length !== 4 ||
        !Array.isArray(orientations) || orientations.length !== 4 ||
        new Set(faceIndices).size !== 4) {
      throw new Error('Face-flux divergence requires four distinct oriented faces per tetrahedron.');
    }
    for (let local = 0; local < 4; local++) {
      const faceIndex = faceIndices[local];
      const orientation = orientations[local];
      if (!Number.isInteger(faceIndex) || faceIndex < 0 || faceIndex >= topology.faces.length ||
          (orientation !== 1 && orientation !== -1) || incidence[faceIndex].has(cell)) {
        throw new Error('Face-flux divergence found invalid cell-face incidence.');
      }
      incidence[faceIndex].set(cell, orientation);
    }
  }
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    const flux = faceVolumeFluxM3PerS[faceIndex];
    if (!Number.isFinite(flux) || incidence[faceIndex].get(face.ownerCell) !== 1) {
      throw new Error('Face-flux divergence found a non-finite flux or invalid owner orientation.');
    }
    netOutflow[face.ownerCell] += flux;
    if (face.neighborCell === null) {
      if (incidence[faceIndex].size !== 1) throw new Error('Boundary face has inconsistent flux-divergence incidence.');
    } else {
      if (!Number.isInteger(face.neighborCell) || face.neighborCell < 0 ||
          face.neighborCell >= count || face.neighborCell === face.ownerCell ||
          incidence[faceIndex].get(face.neighborCell) !== -1 || incidence[faceIndex].size !== 2) {
        throw new Error('Internal face has inconsistent owner/neighbor flux-divergence incidence.');
      }
      netOutflow[face.neighborCell] -= flux;
    }
  }
  return mesh.tetrahedra.map((cell, index) => {
    if (!(cell.volumeM3 > 0) || !Number.isFinite(cell.volumeM3)) {
      throw new Error('Face-flux divergence requires positive finite cell volume at cell ' + index + '.');
    }
    const divergence = netOutflow[index] / cell.volumeM3;
    if (!Number.isFinite(divergence)) throw new Error('Face-flux divergence is non-finite.');
    return divergence;
  });
}

/**
 * Reconstruct ∇(∇·u) from a conservative face-volume-flux field. Divergence
 * is first formed by shared-face finite-volume balance, then its gradient
 * is reconstructed with the validated topology-derived least-squares stencil.
 */
export function reconstructTetraFaceFluxDivergenceGradientFromTopology3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  faceVolumeFluxM3PerS: ArrayLike<number>,
): {
  divergencePerS: number[];
  divergenceGradientPerMpsM: Vector3M[];
} {
  const divergencePerS = computeTetraFaceFluxDivergence3D(mesh, topology, faceVolumeFluxM3PerS);
  const gradientsPerM = reconstructTetraCellScalarGradientsGreenGauss3D(
    mesh, topology, divergencePerS);
  return {
    divergencePerS,
    divergenceGradientPerMpsM: gradientsPerM,
  };
}

/**
 * Reconstruct velocity divergence and its gradient using two face-connected
 * neighbor rings from the actual tetrahedral topology. The wider stencil
 * improves boundary coverage while retaining mesh-connected samples; any
 * remaining rank-deficient cell stencil is rejected.
 */
export function reconstructTetraVelocityDivergenceGradientFromTopology3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  cellVelocityMps: Vector3M[],
): {
  divergencePerS: number[];
  divergenceGradientPerMpsM: Vector3M[];
  maximumConditionPivotRatio: number;
} {
  const count = mesh.tetrahedra.length;
  if (!count || !Number.isFinite(mesh.metersPerNativeUnit) || mesh.metersPerNativeUnit <= 0 ||
      cellVelocityMps.length !== count || topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count) {
    throw new RangeError('Topology-based velocity-divergence reconstruction requires matching SI mesh, topology, and cell velocities.');
  }
  if (cellVelocityMps.some(velocity => !Array.isArray(velocity) ||
      velocity.length !== 3 || !velocity.every(Number.isFinite))) {
    throw new RangeError('Topology-based velocity-divergence reconstruction requires finite 3D cell velocities.');
  }
  const nodeById = new Map(mesh.nodes.map(node => [node.id, node]));
  if (nodeById.size !== mesh.nodes.length) throw new Error('Velocity-divergence reconstruction requires unique mesh node IDs.');
  const centers = mesh.tetrahedra.map((cell, index) => {
    if (cell.nodeIds.length !== 4 || new Set(cell.nodeIds).size !== 4 ||
        !Number.isFinite(cell.volumeM3) || cell.volumeM3 <= 0) {
      throw new Error('Velocity-divergence reconstruction requires valid tetrahedron ' + index + '.');
    }
    const points = cell.nodeIds.map(id => nodeById.get(id));
    if (points.some(point => !point || ![point.x, point.y, point.z].every(Number.isFinite))) {
      throw new Error('Velocity-divergence reconstruction found missing or non-finite cell nodes.');
    }
    return [0, 1, 2].map(axis => points.reduce((sum, point) =>
      sum + (axis === 0 ? point!.x : axis === 1 ? point!.y : point!.z), 0) *
      mesh.metersPerNativeUnit / 4) as Vector3M;
  });
  const adjacency = Array.from({ length: count }, () => new Set<number>());
  const incidenceByFace = topology.faces.map(() => new Map<number, number>());
  for (let cell = 0; cell < count; cell++) {
    const indices = topology.cellFaceIndices[cell];
    const signs = topology.cellFaceOrientations[cell];
    if (!Array.isArray(indices) || indices.length !== 4 || new Set(indices).size !== 4 ||
        !Array.isArray(signs) || signs.length !== 4) {
      throw new Error('Velocity-divergence reconstruction found malformed face incidence for cell ' + cell + '.');
    }
    for (let local = 0; local < 4; local++) {
      const faceIndex = indices[local];
      if (!Number.isInteger(faceIndex) || faceIndex < 0 || faceIndex >= topology.faces.length ||
          (signs[local] !== 1 && signs[local] !== -1) || incidenceByFace[faceIndex].has(cell)) {
        throw new Error('Velocity-divergence reconstruction found invalid face incidence.');
      }
      incidenceByFace[faceIndex].set(cell, signs[local]);
    }
  }
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    const incidence = incidenceByFace[faceIndex];
    if (!Number.isInteger(face.ownerCell) || face.ownerCell < 0 || face.ownerCell >= count ||
        incidence.get(face.ownerCell) !== 1) {
      throw new Error('Velocity-divergence reconstruction found an invalid face owner/orientation.');
    }
    if (face.neighborCell === null) {
      if (incidence.size !== 1) throw new Error('Boundary face has inconsistent cell incidence.');
    } else {
      if (!Number.isInteger(face.neighborCell) || face.neighborCell < 0 ||
          face.neighborCell >= count || face.neighborCell === face.ownerCell ||
          incidence.get(face.neighborCell) !== -1 || incidence.size !== 2) {
        throw new Error('Velocity-divergence reconstruction found an invalid face neighbor/orientation.');
      }
      adjacency[face.ownerCell].add(face.neighborCell);
      adjacency[face.neighborCell].add(face.ownerCell);
    }
  }
  const twoRingStencils = adjacency.map((direct, cell) => {
    const expanded = new Set(direct);
    for (const neighbor of direct) {
      for (const secondRing of adjacency[neighbor]) expanded.add(secondRing);
    }
    expanded.delete(cell);
    return [...expanded];
  });
  return reconstructTetraVelocityDivergenceGradient3D(centers, cellVelocityMps, twoRingStencils);
}

/**
 * Reconstruct a cell-centred scalar gradient from an explicitly supplied
 * neighbor stencil. The weighted least-squares system is solved with pivoted
 * Gaussian elimination; rank-deficient stencils are rejected.
 *
 * This geometry-only utility is suitable for reconstructing the gradient of
 * cell divergence once a caller has obtained a conservative divergence field.
 */
export function reconstructTetraCellScalarGradients3D(
  cellCentersM: Vector3M[],
  scalarValues: number[],
  cellNeighborIndices: number[][],
): TetraScalarGradientResult3D {
  const count = cellCentersM.length;
  if (!count || scalarValues.length !== count || cellNeighborIndices.length !== count ||
      cellCentersM.some(point => !Array.isArray(point) || point.length !== 3 || !point.every(Number.isFinite)) ||
      !scalarValues.every(Number.isFinite)) {
    const invalidCenterIndex = cellCentersM.findIndex(point =>
      !Array.isArray(point) || point.length !== 3 || !point.every(Number.isFinite));
    const invalidScalarIndex = scalarValues.findIndex(value => !Number.isFinite(value));
    const shapeHint = scalarValues.length === 3 && count !== 3 &&
      scalarValues.every(Number.isFinite)
      ? 'received exactly three scalar entries for a different cell count; check whether a single 3-component vector was passed instead of one scalar per cell'
      : 'expected one finite scalar per cell center';
    throw new RangeError(
      'Scalar-gradient reconstruction input mismatch: centers=' + count +
      ', scalarValues=' + scalarValues.length +
      ', neighborStencils=' + cellNeighborIndices.length +
      ', invalidCenterIndex=' + invalidCenterIndex +
      ', invalidScalarIndex=' + invalidScalarIndex +
      ', shapeHint=' + shapeHint + '.',
    );
  }

  const gradientsPerM: Vector3M[] = [];
  let maximumConditionPivotRatio = 0;
  for (let cell = 0; cell < count; cell++) {
    const neighbors = cellNeighborIndices[cell];
    if (!Array.isArray(neighbors) || neighbors.length < 3 ||
        new Set(neighbors).size !== neighbors.length ||
        neighbors.some(index => !Number.isInteger(index) || index < 0 || index >= count || index === cell)) {
      throw new RangeError('Scalar-gradient reconstruction requires at least three distinct valid neighbors for cell ' + cell + '.');
    }
    const normal = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    const rhs = [0, 0, 0];
    for (const neighbor of neighbors) {
      const delta = cellCentersM[neighbor].map((value, axis) => value - cellCentersM[cell][axis]);
      const distanceSquared = delta.reduce((sum, value) => sum + value * value, 0);
      if (!(distanceSquared > 0) || !Number.isFinite(distanceSquared)) {
        throw new RangeError('Scalar-gradient neighbor centers must be distinct and finite.');
      }
      const weight = 1 / distanceSquared;
      const difference = scalarValues[neighbor] - scalarValues[cell];
      for (let i = 0; i < 3; i++) {
        rhs[i] += weight * delta[i] * difference;
        for (let j = 0; j < 3; j++) normal[i][j] += weight * delta[i] * delta[j];
      }
    }
    const augmented = normal.map((row, index) => [...row, rhs[index]]);
    let largestPivot = 0;
    let smallestPivot = Number.POSITIVE_INFINITY;
    for (let column = 0; column < 3; column++) {
      let pivotRow = column;
      for (let row = column + 1; row < 3; row++) {
        if (Math.abs(augmented[row][column]) > Math.abs(augmented[pivotRow][column])) pivotRow = row;
      }
      const pivot = Math.abs(augmented[pivotRow][column]);
      const matrixScale = Math.max(...normal.flat().map(Math.abs));
      if (!(pivot > 1e-12 * matrixScale) || !Number.isFinite(pivot)) {
        throw new Error('Scalar-gradient stencil is rank-deficient or ill-conditioned for cell ' + cell + '.');
      }
      [augmented[column], augmented[pivotRow]] = [augmented[pivotRow], augmented[column]];
      const diagonal = augmented[column][column];
      largestPivot = Math.max(largestPivot, Math.abs(diagonal));
      smallestPivot = Math.min(smallestPivot, Math.abs(diagonal));
      for (let j = column; j < 4; j++) augmented[column][j] /= diagonal;
      for (let row = 0; row < 3; row++) {
        if (row === column) continue;
        const factor = augmented[row][column];
        for (let j = column; j < 4; j++) augmented[row][j] -= factor * augmented[column][j];
      }
    }
    const gradient: Vector3M = [augmented[0][3], augmented[1][3], augmented[2][3]];
    if (!gradient.every(Number.isFinite)) throw new Error('Scalar-gradient reconstruction produced non-finite values.');
    gradientsPerM.push(gradient);
    maximumConditionPivotRatio = Math.max(maximumConditionPivotRatio, largestPivot / smallestPivot);
  }
  return { gradientsPerM, maximumConditionPivotRatio };
}

/** Manufactured affine-field recovery and rank-deficiency rejection checks. */
export function validateTetraCellScalarGradient3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const centers: Vector3M[] = [
    [0, 0, 0], [1, 0, 0], [0, 2, 0], [0, 0, 3], [1, 1, 1],
  ];
  const exact: Vector3M = [2.5, -1.25, 0.75];
  const values = centers.map(point => 4 + point.reduce((sum, value, axis) => sum + exact[axis] * value, 0));
  const neighbors = centers.map((_, cell) => centers.map((__, index) => index).filter(index => index !== cell));
  const recovered = reconstructTetraCellScalarGradients3D(centers, values, neighbors);
  const error = Math.max(...recovered.gradientsPerM.map(gradient =>
    Math.hypot(...gradient.map((value, axis) => value - exact[axis]))));
  const threeComponentVectorMisuseIdentified = (() => {
    try {
      reconstructTetraCellScalarGradients3D(centers, [1, 2, 3], neighbors);
      return false;
    } catch (cause) {
      return cause instanceof RangeError &&
        cause.message.includes('centers=5, scalarValues=3') &&
        cause.message.includes('single 3-component vector');
    }
  })();
  const rankDeficientRejected = (() => {
    try {
      reconstructTetraCellScalarGradients3D(
        [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]],
        [0, 1, 2, 3],
        [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]],
      );
      return false;
    } catch { return true; }
  })();
  const neighborStencilCountMismatchRejected = (() => {
    try {
      reconstructTetraVelocityDivergenceGradient3D(
        centers, centers.map((): Vector3M => [0, 0, 0]), neighbors.slice(1));
      return false;
    } catch (cause) {
      return cause instanceof RangeError &&
        cause.message.includes('centers=5, neighborStencils=4');
    }
  })();
  const isolatedMesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 },
    ],
    tetrahedra: [{ nodeIds: [1, 2, 3, 4], volumeM3: 1 / 6 }],
    boundaryFaces: [], physicalNames: new Map(), boundaryFaceCounts: {},
    totalVolumeM3: 1 / 6, minimumCellVolumeM3: 1 / 6, maximumCellVolumeM3: 1 / 6,
    connectedComponents: 1, minimumCellQuality: 1, metersPerNativeUnit: 1,
  };
  const greenGaussMesh: MetricGmshFluidMesh = {
    ...isolatedMesh,
    boundaryFaces: [
      { nodeIds: [1, 2, 3], physicalTag: 1, physicalName: 'face0' },
      { nodeIds: [1, 2, 4], physicalTag: 2, physicalName: 'face1' },
      { nodeIds: [2, 3, 4], physicalTag: 3, physicalName: 'face2' },
      { nodeIds: [3, 1, 4], physicalTag: 4, physicalName: 'face3' },
    ],
    physicalNames: new Map([['face0', 1], ['face1', 2], ['face2', 3], ['face3', 4]]),
    boundaryFaceCounts: { face0: 1, face1: 1, face2: 1, face3: 1 },
  };
  const greenGaussTopology = buildGmshFiniteVolumeTopology(greenGaussMesh);
  const affinePressureGradient: Vector3M = [2.5, -1.25, 0.75];
  const affinePressureAt = (point: Vector3M) =>
    4 + point.reduce((sum, value, axis) => sum + affinePressureGradient[axis] * value, 0);
  const affineCellPressure = [affinePressureAt([0.25, 0.25, 0.25])];
  const affineBoundaryPressure = Object.fromEntries(greenGaussTopology.faces.map(face => [
    face.boundaryName!, affinePressureAt(face.centerM),
  ]));
  const greenGaussRecovered = reconstructTetraCellScalarGradientsGreenGauss3D(
    greenGaussMesh, greenGaussTopology, affineCellPressure, affineBoundaryPressure);
  const greenGaussAffineError = Math.hypot(...greenGaussRecovered[0].map(
    (value, axis) => value - affinePressureGradient[axis]));
  const greenGaussConstant = reconstructTetraCellScalarGradientsGreenGauss3D(
    greenGaussMesh, greenGaussTopology, [7], { face0: 7, face1: 7, face2: 7, face3: 7 });
  const greenGaussConstantError = Math.hypot(...greenGaussConstant[0]);
  const isolatedTopology: GmshFiniteVolumeTopology = {
    faces: [0, 1, 2, 3].map(() => ({
      nodeIds: [1, 2, 3] as [number, number, number], ownerCell: 0, neighborCell: null,
      areaM2: 1, centerM: [0, 0, 0] as Vector3M, outwardNormal: [1, 0, 0] as Vector3M,
      boundaryName: 'wall',
    })),
    cellFaceIndices: [[0, 1, 2, 3]], cellFaceOrientations: [[1, 1, 1, 1]],
    interiorFaceCount: 0, boundaryFaceCount: 4, boundaryAreasM2: { wall: 4 },
  };
  const topologyStencilRejected = (() => {
    try {
      reconstructTetraCellScalarGradientsFromTopology3D(isolatedMesh, isolatedTopology, [1]);
      return false;
    } catch { return true; }
  })();
  const singleCellFluxDivergence = computeTetraFaceFluxDivergence3D(
    isolatedMesh, isolatedTopology, [1, -1, 0, 0]);
  const singleCellFluxDivergenceError = Math.abs(singleCellFluxDivergence[0]);
  const singleCellNonzeroFluxDivergence = computeTetraFaceFluxDivergence3D(
    isolatedMesh, isolatedTopology, [1, 0, 0, 0]);
  const singleCellNonzeroFluxDivergenceError = Math.abs(singleCellNonzeroFluxDivergence[0] - 6);
  const twoCellMesh: MetricGmshFluidMesh = {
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
  const twoCellTopology = buildGmshFiniteVolumeTopology(twoCellMesh);
  const sharedFaceIndex = twoCellTopology.faces.findIndex(face => face.neighborCell !== null);
  const sharedFaceFlux = new Float64Array(twoCellTopology.faces.length);
  sharedFaceFlux[sharedFaceIndex] = 2e-5;
  const twoCellDivergence = computeTetraFaceFluxDivergence3D(twoCellMesh, twoCellTopology, sharedFaceFlux);
  const twoCellConservationError = Math.abs(
    twoCellMesh.tetrahedra.reduce((sum, cell, index) => sum + cell.volumeM3 * twoCellDivergence[index], 0));
  const expectedTwoCellDivergence = 2e-5 / (1 / 6);
  const twoCellDivergenceError = Math.max(
    Math.abs(twoCellDivergence[twoCellTopology.faces[sharedFaceIndex].ownerCell] - expectedTwoCellDivergence),
    Math.abs(twoCellDivergence[twoCellTopology.faces[sharedFaceIndex].neighborCell!] + expectedTwoCellDivergence));
  const manufacturedCenters: Vector3M[] = [];
  for (const x of [-1, 0, 1]) for (const y of [-1, 0, 1]) for (const z of [-1, 0, 1]) {
    manufacturedCenters.push([x, y, z]);
  }
  const allToAllStencils = manufacturedCenters.map((_, cell) =>
    manufacturedCenters.map((__, index) => index).filter(index => index !== cell));
  const manufacturedVelocity = manufacturedCenters.map(([x, y, z]): Vector3M =>
    [2 * x - y, 3 * y + z, 4 * z - x]);
  const divergenceReconstruction = reconstructTetraVelocityDivergenceGradient3D(
    manufacturedCenters, manufacturedVelocity, allToAllStencils);
  const divergenceError = Math.max(...divergenceReconstruction.divergencePerS.map(value =>
    Math.abs(value - 9)));
  const divergenceGradientError = Math.max(...divergenceReconstruction.divergenceGradientPerMpsM.map(
    gradient => Math.hypot(...gradient)));
  const expectedVelocityGradients: Vector3M[] = [[2, -1, 0], [0, 3, 1], [-1, 0, 4]];
  const componentGradientError = Math.max(...expectedVelocityGradients.map((expected, component) => {
    const recovered = reconstructTetraCellScalarGradients3D(
      manufacturedCenters,
      manufacturedVelocity.map(velocity => velocity[component]),
      allToAllStencils,
    );
    return Math.max(...recovered.gradientsPerM.map(gradient =>
      Math.hypot(...gradient.map((value, axis) => value - expected[axis]))));
  }));
  const checks = [
    { name: 'Green–Gauss recovers an affine pressure gradient on a boundary tetrahedron', passed: greenGaussAffineError < 1e-10, value: greenGaussAffineError, limit: 1e-10 },
    { name: 'Green–Gauss preserves a constant pressure field', passed: greenGaussConstantError < 1e-12, value: greenGaussConstantError, limit: 1e-12 },
    { name: 'Affine scalar gradients are exactly recovered on full-rank cell stencils', passed: error < 1e-10, value: error, limit: 1e-10 },
    { name: 'Topology-derived boundary stencils without enough neighbors are rejected', passed: topologyStencilRejected, value: topologyStencilRejected ? 0 : 1, limit: 0 },
    { name: 'Internal face flux contributes equal and opposite cell divergence', passed: twoCellDivergenceError < 1e-12, value: twoCellDivergenceError, limit: 1e-12 },
    { name: 'Internal face transfer conserves volume across the two-cell mesh', passed: twoCellConservationError < 1e-14, value: twoCellConservationError, limit: 1e-14 },
    { name: 'Shared-face finite-volume fluxes produce the exact cell divergence', passed: singleCellFluxDivergenceError < 1e-12, value: singleCellFluxDivergenceError, limit: 1e-12 },
    { name: 'Cell divergence is net outward volume flux divided by cell volume', passed: singleCellNonzeroFluxDivergenceError < 1e-12, value: singleCellNonzeroFluxDivergenceError, limit: 1e-12 },
    { name: 'Each component of the 27-cell manufactured velocity field recovers its analytical gradient', passed: componentGradientError < 1e-10, value: componentGradientError, limit: 1e-10 },
    { name: 'Velocity divergence contains exactly one value per cell', passed: divergenceReconstruction.divergencePerS.length === manufacturedCenters.length, value: divergenceReconstruction.divergencePerS.length, limit: manufacturedCenters.length },
    { name: 'Affine manufactured velocity field recovers analytical cell divergence', passed: divergenceError < 1e-10, value: divergenceError, limit: 1e-10 },
    { name: 'Affine manufactured velocity field recovers zero divergence gradient', passed: divergenceGradientError < 1e-10, value: divergenceGradientError, limit: 1e-10 },
    { name: 'Scalar-gradient reconstruction identifies a three-component vector supplied instead of per-cell scalars', passed: threeComponentVectorMisuseIdentified, value: threeComponentVectorMisuseIdentified ? 0 : 1, limit: 0 },
    { name: 'Rank-deficient scalar-gradient stencils are rejected', passed: rankDeficientRejected, value: rankDeficientRejected ? 0 : 1, limit: 0 },
    { name: 'Velocity-divergence reconstruction identifies a missing per-cell neighbor stencil', passed: neighborStencilCountMismatchRejected, value: neighborStencilCountMismatchRejected ? 0 : 1, limit: 0 },
    { name: 'Scalar-gradient reconstruction reports finite conditioning', passed: Number.isFinite(recovered.maximumConditionPivotRatio), value: recovered.maximumConditionPivotRatio, limit: Number.MAX_VALUE },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
