import type { EulerPrimitive3D, EulerConserved3D } from './tetraEuler';

export type LaminarTransportProperties = {
  /** Dynamic viscosity in Pa·s. Constant-property model for this kernel. */
  dynamicViscosityPaS: number;
  /** Thermal conductivity in W/(m·K). */
  thermalConductivityWPerMK: number;
};
export type PrimitiveGradients3D = {
  /** velocityGradient[velocity component][spatial coordinate], in 1/s. */
  velocityGradientPerS: [[number, number, number], [number, number, number], [number, number, number]];
  /** Absolute-temperature gradient in K/m. */
  temperatureGradientKPerM: [number, number, number];
};
export type NewtonianViscousFlux3D = {
  /** Viscous contribution to the conservative flux, per unit face area. */
  flux: EulerConserved3D;
  /** Symmetric Newtonian stress tensor in Pa, row-major by velocity component. */
  stressPa: [[number, number, number], [number, number, number], [number, number, number]];
  /** Fourier heat-flux vector in W/m², q = -k grad(T). */
  heatFluxWPerM2: [number, number, number];
};

/**
 * Constant-property, laminar Newtonian/Fourier viscous face-flux kernel.
 * Uses Stokes' hypothesis (zero bulk viscosity). The returned viscous flux
 * must be SUBTRACTED from the inviscid Euler flux in the Navier–Stokes
 * conservation law. Gradients are supplied by the caller; this function does
 * not reconstruct them or advance a flow solution.
 */
export function evaluateNewtonianViscousFlux3D(
  state: EulerPrimitive3D,
  gradients: PrimitiveGradients3D,
  transport: LaminarTransportProperties,
  outwardNormal: [number, number, number],
): NewtonianViscousFlux3D {
  if (!Number.isFinite(state.densityKgM3) || state.densityKgM3 <= 0 ||
      !Number.isFinite(state.pressurePa) || state.pressurePa <= 0 ||
      state.velocityMps.length !== 3 || !state.velocityMps.every(Number.isFinite) ||
      !Number.isFinite(transport.dynamicViscosityPaS) || transport.dynamicViscosityPaS <= 0 ||
      !Number.isFinite(transport.thermalConductivityWPerMK) || transport.thermalConductivityWPerMK < 0 ||
      !gradients.velocityGradientPerS.flat().every(Number.isFinite) ||
      !gradients.temperatureGradientKPerM.every(Number.isFinite) ||
      !outwardNormal.every(Number.isFinite) || Math.abs(Math.hypot(...outwardNormal) - 1) > 1e-8) {
    throw new RangeError('Viscous flux requires a physical state, finite gradients and transport properties, and a unit face normal.');
  }

  const mu = transport.dynamicViscosityPaS;
  const gradient = gradients.velocityGradientPerS;
  const divergence = gradient[0][0] + gradient[1][1] + gradient[2][2];
  const stress = Array.from({ length: 3 }, (_, i) =>
    Array.from({ length: 3 }, (_, j) =>
      mu * (gradient[i][j] + gradient[j][i] - (i === j ? (2 / 3) * divergence : 0))
    )
  ) as NewtonianViscousFlux3D['stressPa'];
  const heatFlux = gradients.temperatureGradientKPerM.map(value =>
    -transport.thermalConductivityWPerMK * value
  ) as [number, number, number];

  const momentumFlux: [number, number, number] = [0, 0, 0];
  let viscousWorkFlux = 0;
  let conductiveFlux = 0;
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 3; j++) {
      momentumFlux[i] += stress[i][j] * outwardNormal[j];
      viscousWorkFlux += state.velocityMps[i] * stress[i][j] * outwardNormal[j];
    }
    conductiveFlux += heatFlux[i] * outwardNormal[i];
  }
  return {
    flux: [0, ...momentumFlux, viscousWorkFlux - conductiveFlux],
    stressPa: stress,
    heatFluxWPerM2: heatFlux,
  };
}

/** Algebraic checks for Newtonian shear/normal stress and Fourier conduction. */
export function validateNewtonianViscousFlux3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const state: EulerPrimitive3D = { densityKgM3: 1.2, velocityMps: [3, 0, 0], pressurePa: 101325 };
  const transport: LaminarTransportProperties = { dynamicViscosityPaS: 0.01, thermalConductivityWPerMK: 0.02 };
  const zero: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const noGradient = evaluateNewtonianViscousFlux3D(state, zero, transport, [0, 1, 0]);
  const shear: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 2, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const shearFlux = evaluateNewtonianViscousFlux3D(state, shear, transport, [0, 1, 0]);
  const expansion: PrimitiveGradients3D = {
    velocityGradientPerS: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const expansionFlux = evaluateNewtonianViscousFlux3D(state, expansion, transport, [1, 0, 0]);
  const conduction: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [10, 0, 0],
  };
  const conductionFlux = evaluateNewtonianViscousFlux3D(state, conduction, transport, [1, 0, 0]);
  const checks = [
    { name: 'Uniform velocity and temperature have zero viscous flux', passed: noGradient.flux.every(value => Math.abs(value) < 1e-14), value: Math.max(...noGradient.flux.map(Math.abs)), limit: 1e-14 },
    { name: 'Linear Couette shear produces analytic Newtonian shear stress', passed: Math.abs(shearFlux.stressPa[0][1] - 0.02) < 1e-14 && Math.abs(shearFlux.flux[2] - 0.02) < 1e-14, value: Math.abs(shearFlux.stressPa[0][1] - 0.02), limit: 1e-14 },
    { name: 'Isotropic expansion has zero deviatoric Stokes stress', passed: Math.max(...expansionFlux.stressPa.flat().map(Math.abs)) < 1e-14, value: Math.max(...expansionFlux.stressPa.flat().map(Math.abs)), limit: 1e-14 },
    { name: 'Fourier heat flux has the correct down-gradient sign and magnitude', passed: Math.abs(conductionFlux.heatFluxWPerM2[0] + 0.2) < 1e-14 && Math.abs(conductionFlux.flux[4] + 0.2) < 1e-14, value: Math.abs(conductionFlux.flux[4] + 0.2), limit: 1e-14 },
    { name: 'Non-unit face normals are rejected', passed: (() => { try { evaluateNewtonianViscousFlux3D(state, zero, transport, [2, 0, 0]); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Negative viscosity is rejected', passed: (() => { try { evaluateNewtonianViscousFlux3D(state, zero, { ...transport, dynamicViscosityPaS: -1 }, [1, 0, 0]); return false; } catch { return true; } })(), value: 0, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}


export type ScalarGradientSample3D = {
  positionM: [number, number, number];
  value: number;
};

/** Solve a 3×3 system with pivoting; reject geometrically rank-deficient stencils. */
function solveGradientNormalEquations(matrix: number[][], rhs: number[]): [number, number, number] {
  const augmented = matrix.map((row, index) => [...row, rhs[index]]);
  for (let column = 0; column < 3; column++) {
    let pivot = column;
    for (let row = column + 1; row < 3; row++) {
      if (Math.abs(augmented[row][column]) > Math.abs(augmented[pivot][column])) pivot = row;
    }
    if (Math.abs(augmented[pivot][column]) <= 1e-12 * Math.max(1, ...matrix.flat().map(Math.abs))) {
      throw new Error('Tetrahedral gradient stencil is rank-deficient; add geometrically independent neighboring samples.');
    }
    [augmented[column], augmented[pivot]] = [augmented[pivot], augmented[column]];
    const divisor = augmented[column][column];
    for (let j = column; j < 4; j++) augmented[column][j] /= divisor;
    for (let row = 0; row < 3; row++) {
      if (row === column) continue;
      const factor = augmented[row][column];
      for (let j = column; j < 4; j++) augmented[row][j] -= factor * augmented[column][j];
    }
  }
  return [augmented[0][3], augmented[1][3], augmented[2][3]];
}

/**
 * Weighted least-squares gradient of a scalar cell-centred field.
 * Coordinates are SI metres. The caller supplies neighboring cell-centre
 * samples; boundary ghost values and mesh-stencil selection are not inferred.
 */
export function reconstructLeastSquaresGradient3D(
  originM: [number, number, number],
  originValue: number,
  samples: ScalarGradientSample3D[],
  distanceWeightPower = 2,
): [number, number, number] {
  if (!Number.isFinite(distanceWeightPower) || distanceWeightPower < 0 || distanceWeightPower > 6) {
    throw new RangeError('Gradient distance-weight power must be finite and between zero and six.');
  }
  if (!originM.every(Number.isFinite) || !Number.isFinite(originValue) || samples.length < 3 ||
      samples.some(sample => !sample.positionM.every(Number.isFinite) || !Number.isFinite(sample.value))) {
    throw new RangeError('Gradient reconstruction requires finite origin data and at least three finite neighboring samples.');
  }
  const normal = [[0,0,0],[0,0,0],[0,0,0]];
  const rhs = [0,0,0];
  for (const sample of samples) {
    const delta = sample.positionM.map((value, axis) => value - originM[axis]);
    const distanceSquared = delta.reduce((sum, value) => sum + value * value, 0);
    if (!Number.isFinite(distanceSquared) || distanceSquared <= 0) throw new RangeError('Gradient sample locations must differ from the origin.');
    const weight = 1 / Math.pow(distanceSquared, distanceWeightPower / 2);
    const difference = sample.value - originValue;
    for (let i = 0; i < 3; i++) {
      rhs[i] += weight * delta[i] * difference;
      for (let j = 0; j < 3; j++) normal[i][j] += weight * delta[i] * delta[j];
    }
  }
  return solveGradientNormalEquations(normal, rhs);
}

/** Reconstruct velocity and ideal-gas temperature gradients from a cell stencil. */
export function reconstructPrimitiveGradients3D(
  originM: [number, number, number],
  origin: EulerPrimitive3D,
  samples: { positionM: [number, number, number]; state: EulerPrimitive3D }[],
  specificGasConstantJPerKgK = 287.05,
  distanceWeightPower = 2,
): PrimitiveGradients3D {
  if (!Number.isFinite(specificGasConstantJPerKgK) || specificGasConstantJPerKgK <= 0) {
    throw new RangeError('Specific gas constant must be finite and positive.');
  }
  const temperature = (state: EulerPrimitive3D) => {
    if (!Number.isFinite(state.densityKgM3) || state.densityKgM3 <= 0 ||
        !Number.isFinite(state.pressurePa) || state.pressurePa <= 0) {
      throw new RangeError('Gradient reconstruction requires positive density and absolute pressure.');
    }
    return state.pressurePa / (state.densityKgM3 * specificGasConstantJPerKgK);
  };
  if (origin.velocityMps.length !== 3 || !origin.velocityMps.every(Number.isFinite) ||
      samples.some(sample => sample.state.velocityMps.length !== 3 || !sample.state.velocityMps.every(Number.isFinite))) {
    throw new RangeError('Velocity samples must contain three finite components.');
  }
  const velocityGradientPerS = [0, 1, 2].map(component =>
    reconstructLeastSquaresGradient3D(
      originM, origin.velocityMps[component],
      samples.map(sample => ({ positionM: sample.positionM, value: sample.state.velocityMps[component] })),
      distanceWeightPower,
    )
  ) as PrimitiveGradients3D['velocityGradientPerS'];
  const temperatureGradientKPerM = reconstructLeastSquaresGradient3D(
    originM, temperature(origin),
    samples.map(sample => ({ positionM: sample.positionM, value: temperature(sample.state) })),
    distanceWeightPower,
  );
  return { velocityGradientPerS, temperatureGradientKPerM };
}

/** Regression checks for exact affine-field recovery and invalid stencils. */
export function validateTetraGradientReconstruction3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const positions: [number, number, number][] = [[1,0,0],[0,2,0],[0,0,3],[1,1,1]];
  const gradient: [number, number, number] = [2,-3,0.5];
  const samples = positions.map(positionM => ({
    positionM,
    value: 7 + positionM.reduce((sum, value, axis) => sum + gradient[axis] * value, 0),
  }));
  const recovered = reconstructLeastSquaresGradient3D([0,0,0], 7, samples);
  const uniformWeighted = reconstructLeastSquaresGradient3D([0,0,0], 7, samples, 0);
  const stronglyWeighted = reconstructLeastSquaresGradient3D([0,0,0], 7, samples, 4);
  const error = Math.hypot(...recovered.map((value, axis) => value - gradient[axis]));
  const uniformWeightError = Math.hypot(...uniformWeighted.map((value, axis) => value - gradient[axis]));
  const strongWeightError = Math.hypot(...stronglyWeighted.map((value, axis) => value - gradient[axis]));
  const invalidWeightRejected = (() => {
    try {
      reconstructLeastSquaresGradient3D([0,0,0], 7, samples, 7);
      return false;
    } catch { return true; }
  })();
  const rankDeficientRejected = (() => {
    try {
      reconstructLeastSquaresGradient3D([0,0,0], 0, [
        { positionM: [1,0,0], value: 1 },
        { positionM: [2,0,0], value: 2 },
        { positionM: [3,0,0], value: 3 },
      ]);
      return false;
    } catch { return true; }
  })();
  const checks = [
    { name: 'Inverse-square weighted least-squares reconstruction exactly recovers an affine 3D field', passed: error < 1e-10, value: error, limit: 1e-10 },
    { name: 'Uniform distance weighting exactly recovers an affine 3D field', passed: uniformWeightError < 1e-10, value: uniformWeightError, limit: 1e-10 },
    { name: 'Fourth-power distance weighting exactly recovers an affine 3D field', passed: strongWeightError < 1e-10, value: strongWeightError, limit: 1e-10 },
    { name: 'Unsupported distance-weight powers are rejected', passed: invalidWeightRejected, value: invalidWeightRejected ? 0 : 1, limit: 0 },
    { name: 'Rank-deficient stencils are rejected instead of returning a false gradient', passed: rankDeficientRejected, value: rankDeficientRejected ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}


export type TetraCellGradientStencil3D = {
  centerM: [number, number, number];
  neighborCellIndices: number[];
  samples: { positionM: [number, number, number]; state: EulerPrimitive3D }[];
};

/**
 * Build cell-centred least-squares stencils from the actual tetrahedral
 * finite-volume adjacency. Only interior face-neighbors are included;
 * boundary ghost states are deliberately not invented here.
 */
export function buildTetraCellGradientStencils3D(
  mesh: import('./gmshFluidMesh').MetricGmshFluidMesh,
  topology: import('./gmshFluidMesh').GmshFiniteVolumeTopology,
  states: EulerPrimitive3D[],
  neighborRings = 1,
): TetraCellGradientStencil3D[] {
  const count = mesh.tetrahedra.length;
  if (!Number.isInteger(neighborRings) || neighborRings < 1 || neighborRings > 3) {
    throw new RangeError('Gradient stencil neighbor rings must be an integer from one through three.');
  }
  if (!count || states.length !== count || topology.cellFaceIndices.length !== count) {
    throw new Error('Gradient stencils require one state and one face-index list per tetrahedral cell.');
  }
  const nodes = new Map(mesh.nodes.map(node => [node.id, node]));
  const centers = mesh.tetrahedra.map(cell => {
    const points = cell.nodeIds.map(id => nodes.get(id));
    if (points.some(point => !point)) throw new Error('Gradient stencil cell references a missing mesh node.');
    return [0, 1, 2].map(axis =>
      points.reduce((sum, point) => sum + (axis === 0 ? point!.x : axis === 1 ? point!.y : point!.z), 0) / 4
    ) as [number, number, number];
  });
  const neighborSets = mesh.tetrahedra.map(() => new Set<number>());
  for (const face of topology.faces) {
    if (!Number.isInteger(face.ownerCell) || face.ownerCell < 0 || face.ownerCell >= count ||
        (face.neighborCell !== null && (!Number.isInteger(face.neighborCell) || face.neighborCell < 0 || face.neighborCell >= count))) {
      throw new Error('Gradient stencil topology contains an invalid cell index.');
    }
    if (face.neighborCell !== null) {
      if (face.neighborCell === face.ownerCell) throw new Error('A cell cannot be its own gradient-stencil neighbor.');
      neighborSets[face.ownerCell].add(face.neighborCell);
      neighborSets[face.neighborCell].add(face.ownerCell);
    }
  }
  return centers.map((centerM, cellIndex) => {
    const visited = new Set<number>([cellIndex]);
    let frontier = [cellIndex];
    const neighborCellIndices: number[] = [];
    for (let ring = 0; ring < neighborRings; ring++) {
      const next: number[] = [];
      for (const current of frontier) {
        for (const neighbor of neighborSets[current]) {
          if (visited.has(neighbor)) continue;
          visited.add(neighbor);
          neighborCellIndices.push(neighbor);
          next.push(neighbor);
        }
      }
      frontier = next;
      if (!frontier.length) break;
    }
    neighborCellIndices.sort((a, b) => a - b);
    // Distinct tetrahedra can share a centroid in degenerate or symmetric
    // meshes. Such a sample carries no directional information and would
    // make the least-squares system singular, so retain only unique positions.
    const seenPositions = new Set<string>();
    const usableNeighborIndices = neighborCellIndices.filter(index => {
      const position = centers[index];
      const distanceSquared = position.reduce(
        (sum, value, axis) => sum + (value - centerM[axis]) ** 2, 0,
      );
      const key = position.join(',');
      if (distanceSquared <= 1e-24 || seenPositions.has(key)) return false;
      seenPositions.add(key);
      return true;
    });
    return {
      centerM,
      neighborCellIndices: usableNeighborIndices,
      samples: usableNeighborIndices.map(index => ({ positionM: centers[index], state: states[index] })),
    };
  });
}

/** Regression checks for mesh-derived cell centres and reciprocal face neighbors. */
export function validateTetraCellGradientStencils3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const mesh = {
    tetrahedra: [
      { nodeIds: [1, 2, 3, 4] as [number, number, number, number], volumeM3: 1 / 6 },
      { nodeIds: [2, 3, 4, 5] as [number, number, number, number], volumeM3: 1 / 6 },
      { nodeIds: [2, 4, 5, 6] as [number, number, number, number], volumeM3: 1 / 6 },
    ],
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 },
      { id: 5, x: 1, y: 1, z: 1 }, { id: 6, x: 2, y: 2, z: 2 },
    ],
  } as import('./gmshFluidMesh').MetricGmshFluidMesh;
  const topology = {
    faces: [
      { ownerCell: 0, neighborCell: 1 },
      { ownerCell: 1, neighborCell: 2 },
    ],
    cellFaceIndices: [[0], [0, 1], [1]],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology;
  const states: EulerPrimitive3D[] = [
    { densityKgM3: 1, velocityMps: [1, 0, 0], pressurePa: 100000 },
    { densityKgM3: 1, velocityMps: [2, 0, 0], pressurePa: 100000 },
    { densityKgM3: 1, velocityMps: [3, 0, 0], pressurePa: 100000 },
  ];
  const stencils = buildTetraCellGradientStencils3D(mesh, topology, states);
  const twoRingStencils = buildTetraCellGradientStencils3D(mesh, topology, states, 2);
  const wallTwoRingStencils = buildTetraWallGradientStencils3D(mesh, topology, states, { neighborRings: 2 });
  const centerError = Math.hypot(...stencils[0].centerM.map((value, axis) => value - [0.25, 0.25, 0.25][axis]));
  const reciprocal = stencils[0].neighborCellIndices[0] === 1 &&
    stencils[1].neighborCellIndices.includes(0) &&
    stencils[0].samples[0].state === states[1] &&
    stencils[1].samples.some(sample => sample.state === states[0]);
  const ringSelection = stencils[0].neighborCellIndices.length === 1 &&
    twoRingStencils[0].neighborCellIndices.length === 2 &&
    twoRingStencils[0].neighborCellIndices.includes(1) &&
    twoRingStencils[0].neighborCellIndices.includes(2);
  const wallBuilderUsesRingOption = wallTwoRingStencils[0].neighborCellIndices.length === 2 &&
    wallTwoRingStencils[0].neighborCellIndices.includes(1) &&
    wallTwoRingStencils[0].neighborCellIndices.includes(2);
  const invalidRingCountRejected = (() => {
    try { buildTetraCellGradientStencils3D(mesh, topology, states, 4); return false; }
    catch { return true; }
  })();
  const checks = [
    { name: 'Cell centres are calculated from the four SI mesh vertices', passed: centerError < 1e-14, value: centerError, limit: 1e-14 },
    { name: 'Interior face adjacency creates reciprocal neighbor-state samples', passed: reciprocal, value: reciprocal ? 0 : 1, limit: 0 },
    { name: 'Two-ring stencils include second-hop cells without changing one-ring defaults', passed: ringSelection, value: ringSelection ? 0 : 1, limit: 0 },
    { name: 'Wall-gradient builder forwards its configured neighbor-ring count', passed: wallBuilderUsesRingOption, value: wallBuilderUsesRingOption ? 0 : 1, limit: 0 },
    { name: 'Unsupported gradient-stencil ring counts are rejected', passed: invalidRingCountRejected, value: invalidRingCountRejected ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}


export type WallThermalBoundary3D =
  | { mode: 'adiabatic' }
  | { mode: 'isothermal'; temperatureK: number };

export type TetraWallGradientOptions3D = {
  /** Number of cell-adjacency rings used for least-squares viscous gradients; defaults to the immediate one-ring stencil. */
  neighborRings?: number;
  /** Optional SI cell centroids used to enforce the exact wall-normal no-slip gradient at each wall face. */
  cellCentersM?: [number, number, number][];
  wallBoundaryNames?: string[];
  wallVelocityMps?: [number, number, number];
  /** Optional per-boundary wall velocities, overriding wallVelocityMps. */
  wallVelocityByBoundaryNameMps?: Record<string, [number, number, number]>;
  /** Explicit transmissive boundaries that need reflected zero-normal-gradient stencil samples. */
  zeroGradientBoundaryNames?: string[];
  thermalBoundary?: WallThermalBoundary3D;
};

/**
 * Add reflected ghost samples for explicitly tagged stationary/moving solid
 * walls. Velocity uses a mirror state about the wall velocity (no-slip);
 * temperature is either mirrored for zero normal heat flux or mirrored about
 * an explicitly supplied isothermal wall temperature. Callers may separately
 * name transmissive boundaries for reflected zero-normal-gradient samples;
 * no open-boundary ghost is added unless explicitly requested. Rank-deficient
 * stencils still fail rather than receiving a guessed gradient.
 */
export function buildTetraWallGradientStencils3D(
  mesh: import('./gmshFluidMesh').MetricGmshFluidMesh,
  topology: import('./gmshFluidMesh').GmshFiniteVolumeTopology,
  states: EulerPrimitive3D[],
  options: TetraWallGradientOptions3D = {},
): TetraCellGradientStencil3D[] {
  const base = buildTetraCellGradientStencils3D(mesh, topology, states, options.neighborRings ?? 1);
  const wallNames = new Set(options.wallBoundaryNames ?? ['wall', 'piston']);
  const zeroGradientNames = new Set(options.zeroGradientBoundaryNames ?? []);
  const wallVelocity = options.wallVelocityMps ?? [0, 0, 0];
  const thermal = options.thermalBoundary ?? { mode: 'adiabatic' as const };
  const gasConstant = 287.05;
  if (!wallVelocity.every(Number.isFinite) ||
      Object.values(options.wallVelocityByBoundaryNameMps ?? {}).some(velocity => !velocity.every(Number.isFinite)) ||
      (thermal.mode !== 'adiabatic' && thermal.mode !== 'isothermal') ||
      (thermal.mode === 'isothermal' && (!Number.isFinite(thermal.temperatureK) || thermal.temperatureK <= 0))) {
    throw new RangeError('Wall gradient conditions require finite wall velocity and a valid thermal boundary condition.');
  }
  const centers = base.map(stencil => stencil.centerM);
  const output = base.map(stencil => ({ ...stencil, samples: [...stencil.samples] }));
  for (const face of topology.faces) {
    if (face.neighborCell !== null) continue;
    const boundaryName = face.boundaryName ?? '';
    const isWall = wallNames.has(boundaryName);
    const isZeroGradient = zeroGradientNames.has(boundaryName);
    if (!isWall && !isZeroGradient) continue;
    if (isWall && isZeroGradient) throw new Error(`Boundary group \"${boundaryName}\" cannot be both no-slip wall and zero-gradient.`);
    const cellIndex = face.ownerCell;
    if (!Number.isInteger(cellIndex) || cellIndex < 0 || cellIndex >= states.length ||
        !face.centerM.every(Number.isFinite) || !face.outwardNormal.every(Number.isFinite) ||
        Math.abs(Math.hypot(...face.outwardNormal) - 1) > 1e-8) {
      throw new Error('Wall gradient topology contains invalid face geometry or owner-cell index.');
    }
    const center = centers[cellIndex];
    const signedDistance = center.reduce((sum, value, axis) =>
      sum + (value - face.centerM[axis]) * face.outwardNormal[axis], 0);
    if (!Number.isFinite(signedDistance) || Math.abs(signedDistance) <= 1e-14) {
      throw new Error('Wall face is coincident with its owner-cell centroid; cannot construct a reflected ghost sample.');
    }
    const positionM = center.map((value, axis) =>
      value - 2 * signedDistance * face.outwardNormal[axis]
    ) as [number, number, number];
    const owner = states[cellIndex];
    if (!Number.isFinite(owner.densityKgM3) || owner.densityKgM3 <= 0 ||
        !Number.isFinite(owner.pressurePa) || owner.pressurePa <= 0 ||
        owner.velocityMps.length !== 3 || !owner.velocityMps.every(Number.isFinite)) {
      throw new RangeError('Wall ghost construction requires a physical owner-cell state.');
    }
    if (isZeroGradient) {
      output[cellIndex].samples.push({ positionM, state: { ...owner, velocityMps: [...owner.velocityMps] as [number, number, number] } });
      continue;
    }
    const ownerTemperature = owner.pressurePa / (owner.densityKgM3 * gasConstant);
    const ghostTemperature = thermal.mode === 'isothermal'
      ? 2 * thermal.temperatureK - ownerTemperature
      : ownerTemperature;
    if (!Number.isFinite(ghostTemperature) || ghostTemperature <= 0) {
      throw new RangeError('Isothermal wall reflection produced a non-positive ghost temperature.');
    }
    const faceWallVelocity = options.wallVelocityByBoundaryNameMps?.[boundaryName] ?? wallVelocity;
    const state: EulerPrimitive3D = {
      densityKgM3: owner.densityKgM3,
      velocityMps: owner.velocityMps.map((value, axis) =>
        2 * faceWallVelocity[axis] - value
      ) as [number, number, number],
      pressurePa: owner.densityKgM3 * gasConstant * ghostTemperature,
    };
    output[cellIndex].samples.push({ positionM, state });
  }
  return output;
}

/** Checks no-slip mirror states, adiabatic/isothermal thermal mirrors and boundary filtering. */
export function validateTetraWallGradientStencils3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const mesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 },
    ],
    tetrahedra: [{ nodeIds: [1, 2, 3, 4] as [number, number, number, number], volumeM3: 1 / 6 }],
    boundaryFaces: [],
    physicalNames: new Map<string, number>(),
    boundaryFaceCounts: {},
    totalVolumeM3: 1 / 6,
    minimumCellVolumeM3: 1 / 6,
    maximumCellVolumeM3: 1 / 6,
    connectedComponents: 1,
    minimumCellQuality: 1,
    metersPerNativeUnit: 1,
  } as import('./gmshFluidMesh').MetricGmshFluidMesh;
  const topology = {
    faces: [
      { ownerCell: 0, neighborCell: null, boundaryName: 'wall', centerM: [0, 0, 1/3], outwardNormal: [0, 0, -1], areaM2: 0.5 },
      { ownerCell: 0, neighborCell: null, boundaryName: 'wall', centerM: [0, 1/3, 0], outwardNormal: [0, -1, 0], areaM2: 0.5 },
      { ownerCell: 0, neighborCell: null, boundaryName: 'wall', centerM: [1/3, 0, 0], outwardNormal: [-1, 0, 0], areaM2: 0.5 },
      { ownerCell: 0, neighborCell: null, boundaryName: 'inlet', centerM: [1/3, 1/3, 1/3], outwardNormal: [1, 1, 1].map(v => v / Math.sqrt(3)), areaM2: Math.sqrt(3)/2 },
    ],
    cellFaceIndices: [[0, 1, 2, 3]],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology;
  const owner: EulerPrimitive3D = {
    densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
  };
  const adiabatic = buildTetraWallGradientStencils3D(mesh, topology, [owner])[0];
  const isothermal = buildTetraWallGradientStencils3D(mesh, topology, [owner], {
    thermalBoundary: { mode: 'isothermal', temperatureK: 350 },
    wallVelocityMps: [0.5, 0, 0],
  })[0];
  const expectedTemperature = owner.pressurePa / (owner.densityKgM3 * 287.05);
  const velocityError = Math.max(...adiabatic.samples.slice(-3).map(sample =>
    Math.hypot(...sample.state.velocityMps.map((value, axis) => value + owner.velocityMps[axis]))
  ));
  const adiabaticTemperatureError = Math.max(...adiabatic.samples.slice(-3).map(sample =>
    Math.abs(sample.state.pressurePa / (sample.state.densityKgM3 * 287.05) - expectedTemperature)
  ));
  const isothermalTemperatureError = Math.max(...isothermal.samples.slice(-3).map(sample =>
    Math.abs(sample.state.pressurePa / (sample.state.densityKgM3 * 287.05) - (700 - expectedTemperature))
  ));
  const filtered = buildTetraWallGradientStencils3D(mesh, topology, [owner], { wallBoundaryNames: ['piston'] })[0];
  const zeroGradient = buildTetraWallGradientStencils3D(mesh, topology, [owner], { zeroGradientBoundaryNames: ['inlet'] })[0];
  const zeroGradientGhost = zeroGradient.samples[zeroGradient.samples.length - 1];
  const zeroGradientError = Math.max(
    ...zeroGradientGhost.state.velocityMps.map((value, axis) => Math.abs(value - owner.velocityMps[axis])),
    Math.abs(zeroGradientGhost.state.pressurePa - owner.pressurePa),
    Math.abs(zeroGradientGhost.state.densityKgM3 - owner.densityKgM3),
  );
  const checks = [
    { name: 'No-slip wall ghost velocities mirror about a stationary wall', passed: velocityError < 1e-12, value: velocityError, limit: 1e-12 },
    { name: 'Adiabatic wall ghosts preserve owner-cell temperature', passed: adiabaticTemperatureError < 1e-10, value: adiabaticTemperatureError, limit: 1e-10 },
    { name: 'Isothermal wall ghosts mirror temperature about the specified wall temperature', passed: isothermalTemperatureError < 1e-10, value: isothermalTemperatureError, limit: 1e-10 },
    { name: 'Only explicitly selected solid boundary groups add no-slip ghost samples', passed: filtered.samples.length === 0, value: filtered.samples.length, limit: 0 },
    { name: 'Explicit transmissive boundaries add reflected zero-normal-gradient samples', passed: zeroGradient.samples.length === 4 && zeroGradientError < 1e-12 && Math.hypot(...zeroGradientGhost.positionM.map((value, axis) => value - [0.25, 0.25, 0.25][axis])) > 0, value: zeroGradientError, limit: 1e-12 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}


export type LimitedScalarGradient3D = {
  gradient: [number, number, number];
  limiterCoefficient: number;
};

/**
 * Barth–Jespersen-style scalar gradient limiter. It scales a reconstructed
 * cell gradient so predictions at the supplied neighbor/ghost sample points
 * remain within the local sample-value extrema. This is a cell-stencil
 * limiter, not a proof of boundedness at every point on a highly skewed face.
 */
export function limitLeastSquaresGradient3D(
  originM: [number, number, number],
  originValue: number,
  gradient: [number, number, number],
  samples: ScalarGradientSample3D[],
): LimitedScalarGradient3D {
  if (!originM.every(Number.isFinite) || !Number.isFinite(originValue) ||
      !gradient.every(Number.isFinite) ||
      samples.some(sample => !sample.positionM.every(Number.isFinite) || !Number.isFinite(sample.value))) {
    throw new RangeError('Gradient limiting requires finite origin, gradient, and sample values.');
  }
  let minimum = originValue;
  let maximum = originValue;
  for (const sample of samples) {
    minimum = Math.min(minimum, sample.value);
    maximum = Math.max(maximum, sample.value);
  }
  let coefficient = 1;
  for (const sample of samples) {
    const delta = sample.positionM.reduce(
      (sum, value, axis) => sum + gradient[axis] * (value - originM[axis]), 0,
    );
    if (delta > 0) coefficient = Math.min(coefficient, (maximum - originValue) / delta);
    else if (delta < 0) coefficient = Math.min(coefficient, (minimum - originValue) / delta);
  }
  coefficient = Math.max(0, Math.min(1, coefficient));
  return {
    gradient: gradient.map(value => value * coefficient) as [number, number, number],
    limiterCoefficient: coefficient,
  };
}

/**
 * A smooth quadratic duct-like velocity profile is not locally linear. The
 * least-squares derivative at an off-centre sample is exact for this symmetric
 * stencil, but a monotonicity limiter clips it because its linear extrapolation
 * overshoots the neighboring maximum. That clipping changes the viscous shear
 * and must not be used for the Navier–Stokes gradient path.
 */
export function validateViscousGradientSmoothExtrema3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const originM: [number, number, number] = [0.25, 0.25, 0.25];
  const profile = (y: number) => 1 - y * y;
  const positions: [number, number, number][] = [
    [0.25, 0, 0.25], [0.25, 0.5, 0.25],
    [0, 0.25, 0.25], [0.5, 0.25, 0.25],
    [0.25, 0.25, 0], [0.25, 0.25, 0.5],
  ];
  const samples = positions.map(positionM => ({
    positionM,
    value: profile(positionM[1]),
  }));
  const originValue = profile(originM[1]);
  const exactDerivative = -2 * originM[1];
  const reconstructed = reconstructLeastSquaresGradient3D(
    originM, originValue, samples,
  );
  const limited = limitLeastSquaresGradient3D(
    originM, originValue, reconstructed, samples,
  );
  const rawError = Math.abs(reconstructed[1] - exactDerivative);
  const limitedError = Math.abs(limited.gradient[1] - exactDerivative);
  const checks = [
    {
      name: 'Least-squares reconstruction retains the exact derivative of a smooth quadratic duct profile',
      passed: rawError < 1e-10,
      value: rawError,
      limit: 1e-10,
    },
    {
      name: 'Monotonicity limiting demonstrably clips a physically valid viscous gradient at a smooth profile',
      passed: limited.limiterCoefficient < 0.999 && limitedError > rawError + 0.1,
      value: limitedError,
      limit: rawError + 0.1,
    },
  ];
  return { passed: checks.every(check => check.passed), checks };
}

/** Regression checks for local boundedness and preservation of admissible affine gradients. */
export function validateTetraGradientLimiter3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const origin: [number, number, number] = [0, 0, 0];
  const boundedSamples: ScalarGradientSample3D[] = [
    { positionM: [1, 0, 0], value: 1 },
    { positionM: [0, 1, 0], value: 1 },
    { positionM: [0, 0, 1], value: 1 },
  ];
  const limited = limitLeastSquaresGradient3D(origin, 0, [3, 0, 0], boundedSamples);
  const predictions = boundedSamples.map(sample =>
    limited.gradient.reduce((sum, value, axis) => sum + value * sample.positionM[axis], 0),
  );
  const boundedError = Math.max(...predictions.map(value => Math.max(0, value - 1, -value)));
  const affineSamples: ScalarGradientSample3D[] = [
    { positionM: [1, 0, 0], value: 2 },
    { positionM: [0, 1, 0], value: -3 },
    { positionM: [0, 0, 1], value: 0.5 },
    { positionM: [1, 1, 1], value: -0.5 },
  ];
  const affine = limitLeastSquaresGradient3D(origin, 0, [2, -3, 0.5], affineSamples);
  const affineError = Math.hypot(...affine.gradient.map((value, axis) => value - [2, -3, 0.5][axis]));
  const invalidRejected = (() => {
    try {
      limitLeastSquaresGradient3D(origin, 0, [Number.NaN, 0, 0], []);
      return false;
    } catch { return true; }
  })();
  const checks = [
    { name: 'Limiter scales an overshooting reconstruction into local sample bounds', passed: limited.limiterCoefficient > 0 && limited.limiterCoefficient < 1 && boundedError < 1e-12, value: boundedError, limit: 1e-12 },
    { name: 'Limiter leaves an admissible affine 3D gradient unchanged', passed: affine.limiterCoefficient === 1 && affineError < 1e-12, value: affineError, limit: 1e-12 },
    { name: 'Non-finite gradients are rejected', passed: invalidRejected, value: invalidRejected ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}


export type TetraViscousAssembly3D = {
  /** Cell-integrated viscous contribution to dU/dt; subtract this from Euler residuals. */
  cellResiduals: EulerConserved3D[];
  /** Per-face viscous flux integrated over area, oriented owner-outward. */
  integratedFaceFluxes: EulerConserved3D[];
  maximumViscousMomentumFluxMagnitude: number;
};

/**
 * Assemble viscous face contributions conservatively on the tetrahedral
 * finite-volume topology. Interior-face gradients/states are arithmetic
 * averages; tagged solid-wall faces use the owner gradient and wall velocity.
 * Unspecified non-wall boundaries are deliberately omitted until their
 * viscous boundary conditions are supplied. Caller subtracts this residual
 * from the inviscid Euler residual.
 *
 * The transient tetrahedral integrator calls this kernel for its viscous residual.
 */
export function assembleTetraViscousFaceFluxes3D(
  topology: import('./gmshFluidMesh').GmshFiniteVolumeTopology,
  cellStates: EulerPrimitive3D[],
  cellGradients: PrimitiveGradients3D[],
  transport: LaminarTransportProperties,
  options: TetraWallGradientOptions3D = {},
): TetraViscousAssembly3D {
  if (!cellStates.length || cellGradients.length !== cellStates.length) {
    throw new Error('Viscous face assembly requires one state and gradient per tetrahedral cell.');
  }
  if (options.cellCentersM && (
    options.cellCentersM.length !== cellStates.length ||
    options.cellCentersM.some(center => !center || center.length !== 3 || !center.every(Number.isFinite))
  )) {
    throw new RangeError('Viscous wall correction requires one finite SI cell centre per tetrahedral cell.');
  }
  const wallNames = new Set(options.wallBoundaryNames ?? ['wall', 'piston']);
  const wallVelocity = options.wallVelocityMps ?? [0, 0, 0];
  if (!wallVelocity.every(Number.isFinite) ||
      Object.values(options.wallVelocityByBoundaryNameMps ?? {}).some(velocity => !velocity.every(Number.isFinite))) {
    throw new RangeError('Wall velocities must be finite.');
  }
  const cellResiduals = cellStates.map(() => [0, 0, 0, 0, 0] as EulerConserved3D);
  const integratedFaceFluxes: EulerConserved3D[] = [];
  let maximumViscousMomentumFluxMagnitude = 0;
  for (const face of topology.faces) {
    const owner = face.ownerCell;
    if (!Number.isInteger(owner) || owner < 0 || owner >= cellStates.length ||
        !Number.isFinite(face.areaM2) || face.areaM2 <= 0 ||
        !face.outwardNormal.every(Number.isFinite) ||
        Math.abs(Math.hypot(...face.outwardNormal) - 1) > 1e-8) {
      throw new Error('Viscous assembly received invalid face geometry or owner-cell index.');
    }
    const neighbor = face.neighborCell;
    const isWall = neighbor === null && wallNames.has(face.boundaryName ?? '');
    if (neighbor === null && !isWall) {
      integratedFaceFluxes.push([0, 0, 0, 0, 0]);
      continue;
    }
    if (neighbor !== null && (!Number.isInteger(neighbor) || neighbor < 0 || neighbor >= cellStates.length || neighbor === owner)) {
      throw new Error('Viscous assembly received an invalid interior-face neighbor.');
    }
    // Interpolate cell-centred states and gradients to the actual face plane.
    // On a general tetrahedral mesh the face is not equidistant from the two
    // cell centroids; arithmetic averaging therefore samples the wrong point.
    // Linear normal interpolation is exact for fields varying linearly between
    // centroids and reduces to the arithmetic average on symmetric faces.
    let ownerWeight = 1;
    let neighborWeight = 0;
    if (neighbor !== null && options.cellCentersM) {
      if (!face.centerM?.every(Number.isFinite)) {
        throw new Error('Interior viscous interpolation requires a finite face centre when cell centres are supplied.');
      }
      const ownerDistance = Math.abs(options.cellCentersM[owner].reduce(
        (sum, value, axis) => sum + (value - face.centerM[axis]) * face.outwardNormal[axis], 0,
      ));
      const neighborDistance = Math.abs(options.cellCentersM[neighbor].reduce(
        (sum, value, axis) => sum + (value - face.centerM[axis]) * face.outwardNormal[axis], 0,
      ));
      const distanceSum = ownerDistance + neighborDistance;
      if (!(ownerDistance > 0) || !(neighborDistance > 0) || !Number.isFinite(distanceSum)) {
        throw new Error('Interior viscous interpolation requires positive finite centroid-to-face distances.');
      }
      ownerWeight = neighborDistance / distanceSum;
      neighborWeight = ownerDistance / distanceSum;
    } else if (neighbor !== null) {
      ownerWeight = neighborWeight = 0.5;
    }
    const state = neighbor === null ? cellStates[owner] : {
      densityKgM3: ownerWeight * cellStates[owner].densityKgM3 + neighborWeight * cellStates[neighbor].densityKgM3,
      pressurePa: ownerWeight * cellStates[owner].pressurePa + neighborWeight * cellStates[neighbor].pressurePa,
      velocityMps: cellStates[owner].velocityMps.map((value, axis) =>
        ownerWeight * value + neighborWeight * cellStates[neighbor!].velocityMps[axis]
      ) as [number, number, number],
    };
    const gradients = neighbor === null ? cellGradients[owner] : {
      velocityGradientPerS: cellGradients[owner].velocityGradientPerS.map((row, i) =>
        row.map((value, j) => ownerWeight * value + neighborWeight * cellGradients[neighbor!].velocityGradientPerS[i][j])
      ) as PrimitiveGradients3D['velocityGradientPerS'],
      temperatureGradientKPerM: cellGradients[owner].temperatureGradientKPerM.map((value, axis) =>
        ownerWeight * value + neighborWeight * cellGradients[neighbor!].temperatureGradientKPerM[axis]
      ) as [number, number, number],
    };
    const faceWallVelocity = options.wallVelocityByBoundaryNameMps?.[face.boundaryName ?? ''] ?? wallVelocity;
    const fluxState = isWall ? { ...state, velocityMps: [...faceWallVelocity] as [number, number, number] } : state;
    let faceGradients = gradients;
    if (isWall && options.cellCentersM) {
      if (!face.centerM?.every(Number.isFinite)) {
        throw new Error('Wall viscous flux requires a finite wall-face centre when cell centres are supplied.');
      }
      const center = options.cellCentersM[owner];
      const signedDistance = center.reduce(
        (sum, value, axis) => sum + (value - face.centerM[axis]) * face.outwardNormal[axis], 0,
      );
      if (!Number.isFinite(signedDistance) || signedDistance >= -1e-14) {
        throw new Error('Wall viscous flux requires the owner-cell centre to lie strictly inside the wall face.');
      }
      const distance = -signedDistance;
      // Enforce the no-slip face value at the actual face centroid. On a
      // tetrahedron the owner centroid-to-face-centroid vector is generally
      // not parallel to the face normal. Ignoring its tangential component
      // incorrectly attributes the tangential extrapolation to the normal
      // derivative and biases wall shear on skewed faces.
      const faceOffset = face.centerM.map((value, axis) => value - center[axis]) as [number, number, number];
      const tangentialOffset = faceOffset.map((value, axis) =>
        value - distance * face.outwardNormal[axis]
      ) as [number, number, number];
      const velocityGradientPerS = gradients.velocityGradientPerS.map((row, component) => {
        const reconstructedNormal = row.reduce((sum, value, axis) => sum + value * face.outwardNormal[axis], 0);
        const tangentialExtrapolation = row.reduce((sum, value, axis) =>
          sum + value * tangentialOffset[axis], 0);
        const targetNormal = (
          faceWallVelocity[component] - cellStates[owner].velocityMps[component] - tangentialExtrapolation
        ) / distance;
        return row.map((value, axis) =>
          value + (targetNormal - reconstructedNormal) * face.outwardNormal[axis]
        ) as [number, number, number];
      }) as PrimitiveGradients3D['velocityGradientPerS'];
      let temperatureGradientKPerM = gradients.temperatureGradientKPerM;
      if ((options.thermalBoundary ?? { mode: 'adiabatic' as const }).mode === 'adiabatic') {
        const reconstructedNormal = temperatureGradientKPerM.reduce(
          (sum, value, axis) => sum + value * face.outwardNormal[axis], 0,
        );
        temperatureGradientKPerM = temperatureGradientKPerM.map((value, axis) =>
          value - reconstructedNormal * face.outwardNormal[axis]
        ) as [number, number, number];
      } else {
        const ownerState = cellStates[owner];
        const ownerTemperature = ownerState.pressurePa / (ownerState.densityKgM3 * 287.05);
        const targetNormal = ((options.thermalBoundary as { mode: 'isothermal'; temperatureK: number }).temperatureK -
          ownerTemperature) / distance;
        const reconstructedNormal = temperatureGradientKPerM.reduce(
          (sum, value, axis) => sum + value * face.outwardNormal[axis], 0,
        );
        temperatureGradientKPerM = temperatureGradientKPerM.map((value, axis) =>
          value + (targetNormal - reconstructedNormal) * face.outwardNormal[axis]
        ) as [number, number, number];
      }
      faceGradients = { velocityGradientPerS, temperatureGradientKPerM };
    }
    const evaluated = evaluateNewtonianViscousFlux3D(fluxState, faceGradients, transport, face.outwardNormal);
    const integrated = evaluated.flux.map(value => value * face.areaM2) as EulerConserved3D;
    integratedFaceFluxes.push(integrated);
    for (let component = 1; component <= 3; component++) {
      maximumViscousMomentumFluxMagnitude = Math.max(maximumViscousMomentumFluxMagnitude, Math.abs(integrated[component]));
    }
    // Navier–Stokes total flux is F_Euler - F_viscous.
    for (let component = 0; component < 5; component++) {
      cellResiduals[owner][component] -= integrated[component];
      if (neighbor !== null) cellResiduals[neighbor][component] += integrated[component];
    }
  }
  return { cellResiduals, integratedFaceFluxes, maximumViscousMomentumFluxMagnitude };
}

/** Checks shared-face equal/opposite assembly and omission of unspecified open-boundary viscous fluxes. */
export function validateTetraViscousFaceAssembly3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const topology = {
    faces: [
      { ownerCell: 0, neighborCell: 1, boundaryName: null, outwardNormal: [0, 1, 0], areaM2: 2 },
      { ownerCell: 0, neighborCell: null, boundaryName: 'outlet', outwardNormal: [1, 0, 0], areaM2: 1 },
    ],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology;
  const states: EulerPrimitive3D[] = [
    { densityKgM3: 1.2, velocityMps: [1, 0, 0], pressurePa: 101325 },
    { densityKgM3: 1.2, velocityMps: [2, 0, 0], pressurePa: 101325 },
  ];
  const gradient: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 2, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 10, 0],
  };
  const transport = { dynamicViscosityPaS: 0.01, thermalConductivityWPerMK: 0.02 };
  const assembled = assembleTetraViscousFaceFluxes3D(topology, states, [gradient, gradient], transport);
  const equalOppositeError = Math.max(...assembled.cellResiduals[0].map((value, index) =>
    Math.abs(value + assembled.cellResiduals[1][index])
  ));
  const openBoundaryFluxMagnitude = Math.max(...assembled.integratedFaceFluxes[1].map(Math.abs));
  const wallTopology = {
    faces: [{
      ownerCell: 0, neighborCell: null, boundaryName: 'wall',
      centerM: [0, 0, 0], outwardNormal: [0, 1, 0], areaM2: 1,
    }],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology;
  const wallState: EulerPrimitive3D = {
    densityKgM3: 1, velocityMps: [1, 0, 0], pressurePa: 101325,
  };
  const zeroGradient: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const correctedWall = assembleTetraViscousFaceFluxes3D(
    wallTopology, [wallState], [zeroGradient], transport,
    { wallBoundaryNames: ['wall'], cellCentersM: [[0, -1, 0]] },
  );
  const wallNormalShearError = Math.abs(correctedWall.integratedFaceFluxes[0][1] + transport.dynamicViscosityPaS);
  // Repeat the no-slip check on a rotated face with a moving wall and a
  // velocity component normal to the wall. This exercises the full tensor
  // correction rather than only one axis-aligned shear component.
  const rotatedNormal = [1 / Math.sqrt(14), 2 / Math.sqrt(14), 3 / Math.sqrt(14)] as [number, number, number];
  const rotatedOwnerCenter = rotatedNormal.map(value => -0.5 * value) as [number, number, number];
  const rotatedOwnerVelocity: [number, number, number] = [1, -2, 0.5];
  const rotatedWallVelocity: [number, number, number] = [0.2, 0.3, -0.1];
  const rotatedWall = assembleTetraViscousFaceFluxes3D({
    faces: [{
      ownerCell: 0, neighborCell: null, boundaryName: 'moving-wall',
      centerM: [0, 0, 0], outwardNormal: rotatedNormal, areaM2: 1,
    }],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology,
  [{ densityKgM3: 1, velocityMps: rotatedOwnerVelocity, pressurePa: 101325 }],
  [zeroGradient], transport, {
    wallBoundaryNames: ['moving-wall'],
    wallVelocityByBoundaryNameMps: { 'moving-wall': rotatedWallVelocity },
    cellCentersM: [rotatedOwnerCenter],
  });
  const deltaVelocity = rotatedWallVelocity.map((value, axis) => value - rotatedOwnerVelocity[axis]);
  const normalVelocityDifference = deltaVelocity.reduce((sum, value, axis) => sum + value * rotatedNormal[axis], 0);
  const expectedRotatedTraction = [0, 1, 2].map(component => {
    const gradientNormal = deltaVelocity[component] / 0.5;
    const transposeContribution = rotatedNormal[component] * normalVelocityDifference / 0.5;
    const isotropicContribution = (2 / 3) * normalVelocityDifference / 0.5 * rotatedNormal[component];
    return transport.dynamicViscosityPaS * (gradientNormal + transposeContribution - isotropicContribution);
  });
  const rotatedWallStressError = Math.hypot(...expectedRotatedTraction.map((value, axis) =>
    rotatedWall.integratedFaceFluxes[0][axis + 1] - value
  ));
  // A skewed tetrahedral cell has a tangential centroid-to-face-centroid
  // offset. A linear field with its exact face value must retain its exact
  // gradient after the no-slip correction; a normal-only secant does not.
  const skewedNormal: [number, number, number] = [0, -1, 0];
  const skewedCenter: [number, number, number] = [0.3, 0.5, 0.4];
  const skewedGradient: [number, number, number] = [2, 3, 4];
  const skewedOwnerVelocity = skewedGradient.reduce((sum, value, axis) =>
    sum + value * skewedCenter[axis], 0);
  const skewedWall = assembleTetraViscousFaceFluxes3D({
    faces: [{
      ownerCell: 0, neighborCell: null, boundaryName: 'skewed-wall',
      centerM: [0, 0, 0], outwardNormal: skewedNormal, areaM2: 1,
    }],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology,
  [{ densityKgM3: 1, velocityMps: [skewedOwnerVelocity, 0, 0], pressurePa: 101325 }],
  [{
    velocityGradientPerS: [skewedGradient, [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 0, 0],
  }], transport, {
    wallBoundaryNames: ['skewed-wall'],
    cellCentersM: [skewedCenter],
  });
  const skewedExpectedTraction = transport.dynamicViscosityPaS * (
    skewedGradient[0] * skewedNormal[0] +
    skewedGradient[1] * skewedNormal[1] +
    skewedGradient[2] * skewedNormal[2]
  );
  const skewedWallTractionError = Math.abs(
    skewedWall.integratedFaceFluxes[0][1] - skewedExpectedTraction
  );
  // Verify the interior-face stress contraction against an independently
  // evaluated affine velocity-gradient tensor on a skew face. Both cells
  // carry the same exact affine gradient, so face averaging must preserve it.
  const affineGradient: PrimitiveGradients3D = {
    velocityGradientPerS: [[1, 2, 3], [4, -1, 5], [6, 7, 0.5]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const affineNormal: [number, number, number] = [1 / 3, 2 / 3, 2 / 3];
  const affineArea = 0.7;
  const affineAssembly = assembleTetraViscousFaceFluxes3D({
    faces: [{
      ownerCell: 0, neighborCell: 1, boundaryName: null,
      outwardNormal: affineNormal, areaM2: affineArea,
    }],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology,
  [states[0], states[1]], [affineGradient, affineGradient], transport);
  const affineDivergence = 1 - 1 + 0.5;
  const affineStress = affineGradient.velocityGradientPerS.map((row, i) =>
    row.map((value, j) => transport.dynamicViscosityPaS *
      (value + affineGradient.velocityGradientPerS[j][i] -
        (i === j ? (2 / 3) * affineDivergence : 0)))
  );
  const affineExpected = [0, 1, 2].map(i =>
    affineArea * affineStress[i].reduce((sum, value, axis) => sum + value * affineNormal[axis], 0)
  );
  const affineInteriorTractionError = Math.hypot(...affineExpected.map((value, axis) =>
    affineAssembly.integratedFaceFluxes[0][axis + 1] - value
  ));
  const unequalDistanceTopology = {
    faces: [{
      ownerCell: 0, neighborCell: 1, boundaryName: null,
      centerM: [0, 0, 0], outwardNormal: [0, 1, 0], areaM2: 1,
    }],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology;
  const lowShear: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 2, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const highShear: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 6, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const unequalDistanceAssembly = assembleTetraViscousFaceFluxes3D(
    unequalDistanceTopology, states, [lowShear, highShear], transport,
    { cellCentersM: [[0, -1, 0], [0, 2, 0]] },
  );
  const unequalDistanceExpected = transport.dynamicViscosityPaS * (2 * 2 + 1 * 6) / 3;
  const unequalDistanceInterpolationError = Math.abs(
    unequalDistanceAssembly.integratedFaceFluxes[0][1] - unequalDistanceExpected,
  );
  const checks = [
    { name: 'Skew interior face preserves the analytic affine Newtonian traction', passed: affineInteriorTractionError < 1e-12, value: affineInteriorTractionError, limit: 1e-12 },
    { name: 'Unequal centroid-to-face distances use linear face-plane gradient interpolation', passed: unequalDistanceInterpolationError < 1e-12, value: unequalDistanceInterpolationError, limit: 1e-12 },
    { name: 'Interior viscous face contributes equal and opposite cell residuals', passed: equalOppositeError < 1e-12, value: equalOppositeError, limit: 1e-12 },
    { name: 'Unspecified outlet viscous boundary flux is not fabricated', passed: openBoundaryFluxMagnitude === 0, value: openBoundaryFluxMagnitude, limit: 0 },
    { name: 'Integrated viscous face flux is finite and nonzero for the shear fixture', passed: assembled.integratedFaceFluxes[0].every(Number.isFinite) && Math.abs(assembled.integratedFaceFluxes[0][1]) > 0, value: Math.abs(assembled.integratedFaceFluxes[0][1]), limit: 0 },
    { name: 'Wall face applies exact owner-to-wall no-slip normal velocity gradient', passed: wallNormalShearError < 1e-12, value: wallNormalShearError, limit: 1e-12 },
    { name: 'Rotated moving wall applies the full no-slip viscous stress tensor', passed: rotatedWallStressError < 1e-12, value: rotatedWallStressError, limit: 1e-12 },
    { name: 'Skewed wall correction accounts for tangential centroid-to-face offset', passed: skewedWallTractionError < 1e-12, value: skewedWallTractionError, limit: 1e-12 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}


export type ViscousTimeStepLimit3D = {
  maximumTimeStepS: number;
  limitingCellIndex: number;
  limitingCellLengthM: number;
  limitingKinematicViscosityM2PerS: number;
  limitingThermalDiffusivityM2PerS: number;
};

/** Explicit laminar diffusion-step estimate using h = 3V/sum(face areas). */
export function computeViscousTimeStepLimit3D(
  mesh: import('./gmshFluidMesh').MetricGmshFluidMesh,
  topology: import('./gmshFluidMesh').GmshFiniteVolumeTopology,
  states: EulerPrimitive3D[],
  transport: LaminarTransportProperties,
  options: { cfl?: number; specificHeatCvJPerKgK?: number } = {},
): ViscousTimeStepLimit3D {
  const cfl = options.cfl ?? 0.2;
  const cv = options.specificHeatCvJPerKgK ?? 717.5;
  if (!Number.isFinite(cfl) || cfl <= 0 || cfl > 0.5 || !Number.isFinite(cv) || cv <= 0 ||
      !Number.isFinite(transport.dynamicViscosityPaS) || transport.dynamicViscosityPaS <= 0 ||
      !Number.isFinite(transport.thermalConductivityWPerMK) || transport.thermalConductivityWPerMK < 0 ||
      states.length !== mesh.tetrahedra.length || topology.cellFaceIndices.length !== states.length) {
    throw new RangeError('Viscous time-step estimate requires valid CFL, heat capacity, transport properties, and one state/face list per cell.');
  }
  let maximumTimeStepS = Number.POSITIVE_INFINITY;
  let limitingCellIndex = -1;
  let limitingCellLengthM = 0;
  let limitingKinematicViscosityM2PerS = 0;
  let limitingThermalDiffusivityM2PerS = 0;
  for (let cellIndex = 0; cellIndex < states.length; cellIndex++) {
    const state = states[cellIndex];
    const cell = mesh.tetrahedra[cellIndex];
    const faceIndices = topology.cellFaceIndices[cellIndex];
    if (!Number.isFinite(state.densityKgM3) || state.densityKgM3 <= 0 ||
        !Number.isFinite(cell.volumeM3) || cell.volumeM3 <= 0 || !faceIndices.length) {
      throw new RangeError('Viscous time-step estimate encountered a nonphysical cell state, volume, or empty face list.');
    }
    let totalArea = 0;
    for (const faceIndex of faceIndices) {
      const face = topology.faces[faceIndex];
      if (!face || !Number.isFinite(face.areaM2) || face.areaM2 <= 0) {
        throw new RangeError('Viscous time-step estimate encountered an invalid cell-face area.');
      }
      totalArea += face.areaM2;
    }
    const length = 3 * cell.volumeM3 / totalArea;
    const nu = transport.dynamicViscosityPaS / state.densityKgM3;
    const alpha = transport.thermalConductivityWPerMK / (state.densityKgM3 * cv);
    const diffusivity = Math.max(nu, alpha);
    if (!Number.isFinite(length) || length <= 0 || !Number.isFinite(diffusivity) || diffusivity <= 0) {
      throw new RangeError('Viscous time-step estimate produced an invalid geometric length or diffusivity.');
    }
    const step = cfl * length * length / (2 * diffusivity);
    if (step < maximumTimeStepS) {
      maximumTimeStepS = step;
      limitingCellIndex = cellIndex;
      limitingCellLengthM = length;
      limitingKinematicViscosityM2PerS = nu;
      limitingThermalDiffusivityM2PerS = alpha;
    }
  }
  if (!Number.isFinite(maximumTimeStepS) || maximumTimeStepS <= 0) {
    throw new Error('No finite viscous time-step limit could be calculated.');
  }
  return { maximumTimeStepS, limitingCellIndex, limitingCellLengthM,
    limitingKinematicViscosityM2PerS, limitingThermalDiffusivityM2PerS };
}

/** Checks inverse diffusivity scaling and rejection of invalid inputs. */
export function validateViscousTimeStepLimit3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const mesh = { tetrahedra: [{ nodeIds: [1, 2, 3, 4] as [number, number, number, number], volumeM3: 1 }] } as import('./gmshFluidMesh').MetricGmshFluidMesh;
  const topology = { faces: [0, 1, 2, 3].map(() => ({ areaM2: 1 })), cellFaceIndices: [[0, 1, 2, 3]] } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology;
  const states: EulerPrimitive3D[] = [{ densityKgM3: 1, velocityMps: [0, 0, 0], pressurePa: 101325 }];
  const base = computeViscousTimeStepLimit3D(mesh, topology, states, { dynamicViscosityPaS: 1, thermalConductivityWPerMK: 0 });
  const doubledMu = computeViscousTimeStepLimit3D(mesh, topology, states, { dynamicViscosityPaS: 2, thermalConductivityWPerMK: 0 });
  const thermalBase = computeViscousTimeStepLimit3D(mesh, topology, states, { dynamicViscosityPaS: 0.001, thermalConductivityWPerMK: 717.5 });
  const doubledK = computeViscousTimeStepLimit3D(mesh, topology, states, { dynamicViscosityPaS: 0.001, thermalConductivityWPerMK: 1435 });
  const invalidRejected = (() => {
    try { computeViscousTimeStepLimit3D(mesh, topology, states, { dynamicViscosityPaS: 0, thermalConductivityWPerMK: 0 }); return false; }
    catch { return true; }
  })();
  const momentumRatio = doubledMu.maximumTimeStepS / base.maximumTimeStepS;
  const thermalRatio = doubledK.maximumTimeStepS / thermalBase.maximumTimeStepS;
  const checks = [
    { name: 'Doubling kinematic viscosity halves the explicit diffusion time-step limit', passed: Math.abs(momentumRatio - 0.5) < 1e-12, value: Math.abs(momentumRatio - 0.5), limit: 1e-12 },
    { name: 'Doubling thermal diffusivity halves the explicit diffusion time-step limit', passed: Math.abs(thermalRatio - 0.5) < 1e-12, value: Math.abs(thermalRatio - 0.5), limit: 1e-12 },
    { name: 'Invalid transport properties are rejected', passed: invalidRejected, value: invalidRejected ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
