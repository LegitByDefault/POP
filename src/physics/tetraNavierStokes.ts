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
): [number, number, number] {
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
    const weight = 1 / distanceSquared;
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
    )
  ) as PrimitiveGradients3D['velocityGradientPerS'];
  const temperatureGradientKPerM = reconstructLeastSquaresGradient3D(
    originM, temperature(origin),
    samples.map(sample => ({ positionM: sample.positionM, value: temperature(sample.state) })),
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
  const error = Math.hypot(...recovered.map((value, axis) => value - gradient[axis]));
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
    { name: 'Weighted least-squares reconstruction exactly recovers an affine 3D field', passed: error < 1e-10, value: error, limit: 1e-10 },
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
): TetraCellGradientStencil3D[] {
  const count = mesh.tetrahedra.length;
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
    const neighborCellIndices = [...neighborSets[cellIndex]].sort((a, b) => a - b);
    return {
      centerM,
      neighborCellIndices,
      samples: neighborCellIndices.map(index => ({ positionM: centers[index], state: states[index] })),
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
    ],
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 },
      { id: 5, x: 1, y: 1, z: 1 },
    ],
  } as import('./gmshFluidMesh').MetricGmshFluidMesh;
  const topology = {
    faces: [{ ownerCell: 0, neighborCell: 1 }],
    cellFaceIndices: [[0], [0]],
  } as unknown as import('./gmshFluidMesh').GmshFiniteVolumeTopology;
  const states: EulerPrimitive3D[] = [
    { densityKgM3: 1, velocityMps: [1, 0, 0], pressurePa: 100000 },
    { densityKgM3: 1, velocityMps: [2, 0, 0], pressurePa: 100000 },
  ];
  const stencils = buildTetraCellGradientStencils3D(mesh, topology, states);
  const centerError = Math.hypot(...stencils[0].centerM.map((value, axis) => value - [0.25, 0.25, 0.25][axis]));
  const reciprocal = stencils[0].neighborCellIndices[0] === 1 &&
    stencils[1].neighborCellIndices[0] === 0 &&
    stencils[0].samples[0].state === states[1] &&
    stencils[1].samples[0].state === states[0];
  const checks = [
    { name: 'Cell centres are calculated from the four SI mesh vertices', passed: centerError < 1e-14, value: centerError, limit: 1e-14 },
    { name: 'Interior face adjacency creates reciprocal neighbor-state samples', passed: reciprocal, value: reciprocal ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
