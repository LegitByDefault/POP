import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshFiniteVolumeTopology } from './gmshFluidMesh';

export type TetraCellVelocityReconstruction3D = {
  velocityMps: [number, number, number][];
  maximumFaceNormalVelocityResidualMps: number;
  maximumConditionPivotRatio: number;
};

/**
 * Reconstruct cell-centred velocity from one conservative oriented volume
 * flux per finite-volume face. Each tetrahedron contributes four equations
 * u_cell·n_face = sign*phi_face/A_face; an area-weighted least-squares fit
 * produces a cell vector. This is a kinematic reconstruction, not a momentum
 * equation or a substitute for pressure–velocity coupling.
 */
export function reconstructTetraCellVelocities3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  faceVolumeFluxM3PerS: ArrayLike<number>,
): TetraCellVelocityReconstruction3D {
  const count = mesh.tetrahedra.length;
  if (!count || topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count ||
      faceVolumeFluxM3PerS.length !== topology.faces.length) {
    throw new RangeError('Velocity reconstruction requires one finite-volume face flux and four face incidences per tetrahedron.');
  }
  const velocities: [number, number, number][] = [];
  let maximumResidual = 0;
  let maximumPivotRatio = 0;
  for (let cell = 0; cell < count; cell++) {
    const faceIds = topology.cellFaceIndices[cell];
    const signs = topology.cellFaceOrientations[cell];
    if (!Array.isArray(faceIds) || !Array.isArray(signs) || faceIds.length !== 4 ||
        signs.length !== 4 || new Set(faceIds).size !== 4) {
      throw new Error('Velocity reconstruction requires four distinct oriented faces per tetrahedron.');
    }
    const matrix = Array.from({ length: 3 }, () => [0, 0, 0]);
    const rhs = [0, 0, 0];
    const equations: { normal: [number, number, number]; speed: number; weight: number }[] = [];
    for (let local = 0; local < 4; local++) {
      const faceIndex = faceIds[local];
      const sign = signs[local];
      const face = topology.faces[faceIndex];
      const flux = faceVolumeFluxM3PerS[faceIndex];
      if (!Number.isInteger(faceIndex) || faceIndex < 0 || faceIndex >= topology.faces.length ||
          (sign !== 1 && sign !== -1) || !face || !(face.areaM2 > 0) ||
          !Number.isFinite(face.areaM2) || !Number.isFinite(flux) ||
          !Array.isArray(face.outwardNormal) || face.outwardNormal.length !== 3 ||
          !face.outwardNormal.every(Number.isFinite)) {
        throw new Error('Velocity reconstruction found invalid face incidence, geometry, or flux.');
      }
      const normal: [number, number, number] = [
        sign * face.outwardNormal[0], sign * face.outwardNormal[1], sign * face.outwardNormal[2],
      ];
      const speed = sign * flux / face.areaM2;
      equations.push({ normal, speed, weight: face.areaM2 });
      for (let i = 0; i < 3; i++) {
        rhs[i] += face.areaM2 * normal[i] * speed;
        for (let j = 0; j < 3; j++) matrix[i][j] += face.areaM2 * normal[i] * normal[j];
      }
    }
    // Pivoted Gaussian elimination on the symmetric 3×3 normal equations.
    const augmented = matrix.map((row, i) => [...row, rhs[i]]);
    let largestPivot = 0;
    let smallestPivot = Number.POSITIVE_INFINITY;
    for (let column = 0; column < 3; column++) {
      let pivotRow = column;
      for (let row = column + 1; row < 3; row++) {
        if (Math.abs(augmented[row][column]) > Math.abs(augmented[pivotRow][column])) pivotRow = row;
      }
      const pivot = Math.abs(augmented[pivotRow][column]);
      if (!(pivot > 1e-12 * Math.max(...matrix.map(row => Math.max(...row.map(Math.abs))))) ||
          !Number.isFinite(pivot)) {
        throw new Error('Velocity reconstruction is singular or ill-conditioned for tetrahedron ' + cell + '.');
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
    const velocity: [number, number, number] = [
      augmented[0][3], augmented[1][3], augmented[2][3],
    ];
    if (!velocity.every(Number.isFinite)) throw new Error('Velocity reconstruction produced a non-finite cell velocity.');
    for (const equation of equations) {
      const predicted = velocity[0] * equation.normal[0] +
        velocity[1] * equation.normal[1] + velocity[2] * equation.normal[2];
      maximumResidual = Math.max(maximumResidual, Math.abs(predicted - equation.speed));
    }
    maximumPivotRatio = Math.max(maximumPivotRatio, largestPivot / smallestPivot);
    velocities.push(velocity);
  }
  return {
    velocityMps: velocities,
    maximumFaceNormalVelocityResidualMps: maximumResidual,
    maximumConditionPivotRatio: maximumPivotRatio,
  };
}

/** Manufactured constant-vector field on a regular tetrahedron. */
export function validateTetraCellVelocityReconstruction3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const height = Math.sqrt(2 / 3);
  const mesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0.5, y: Math.sqrt(3) / 2, z: 0 },
      { id: 4, x: 0.5, y: Math.sqrt(3) / 6, z: height },
    ],
    tetrahedra: [{ nodeIds: [1, 2, 3, 4], volumeM3: Math.sqrt(2) / 12 }],
    boundaryFaces: [
      { nodeIds: [1, 2, 3], physicalTag: 1, physicalName: 'inlet' },
      { nodeIds: [1, 2, 4], physicalTag: 2, physicalName: 'outlet' },
      { nodeIds: [2, 3, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [3, 1, 4], physicalTag: 3, physicalName: 'wall' },
    ],
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: { inlet: 1, outlet: 1, wall: 2 },
    totalVolumeM3: Math.sqrt(2) / 12,
    minimumCellVolumeM3: Math.sqrt(2) / 12,
    maximumCellVolumeM3: Math.sqrt(2) / 12,
    connectedComponents: 1, minimumCellQuality: 1, metersPerNativeUnit: 1,
  };
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const exact: [number, number, number] = [0.37, -0.21, 0.14];
  const fluxes = Float64Array.from(topology.faces, face =>
    face.areaM2 * (exact[0] * face.outwardNormal[0] +
      exact[1] * face.outwardNormal[1] + exact[2] * face.outwardNormal[2]));
  const reconstructed = reconstructTetraCellVelocities3D(mesh, topology, fluxes);
  const error = Math.hypot(
    reconstructed.velocityMps[0][0] - exact[0],
    reconstructed.velocityMps[0][1] - exact[1],
    reconstructed.velocityMps[0][2] - exact[2],
  );
  const checks = [
    { name: 'Constant 3D velocity is exactly recovered from four tetrahedral face fluxes', passed: error < 1e-10, value: error, limit: 1e-10 },
    { name: 'Reconstructed face-normal velocity residual is negligible', passed: reconstructed.maximumFaceNormalVelocityResidualMps < 1e-10, value: reconstructed.maximumFaceNormalVelocityResidualMps, limit: 1e-10 },
    { name: 'Reconstruction has finite conditioning diagnostics', passed: Number.isFinite(reconstructed.maximumConditionPivotRatio), value: reconstructed.maximumConditionPivotRatio, limit: Number.MAX_VALUE },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
