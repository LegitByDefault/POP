import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshBoundaryFace } from './gmshFluidMesh';
import { solveTransientTetraEuler, subsonicPressureBoundaryState3D, type TransientTetraEulerCheckpoint } from './transientTetraEuler';
import { calculateRectangularDuctPressureDrop, evaluateRectangularDuctVelocityMps } from './threeDimensionalBenchmarks';
import { physicalNormalFlux3D, type EulerPrimitive3D } from './tetraEuler';
import { assembleTetraViscousFaceFluxes3D, buildTetraWallGradientStencils3D, reconstructPrimitiveGradients3D, validateViscousGradientSmoothExtrema3D } from './tetraNavierStokes';

type Point = { id: number; x: number; y: number; z: number };
const faceKey = (ids: number[]) => [...ids].sort((a, b) => a - b).join(':');
const tetraFaces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]] as const;
const determinant = (a: number[], b: number[], c: number[]) =>
  a[0] * (b[1] * c[2] - b[2] * c[1]) -
  a[1] * (b[0] * c[2] - b[2] * c[0]) +
  a[2] * (b[0] * c[1] - b[1] * c[0]);

function makeDuctMesh(cells: number): MetricGmshFluidMesh {
  const length = 0.05, height = 0.01, width = 0.02;
  const nx = cells * 2, ny = cells, nz = cells;
  const nodes: Point[] = [];
  const nodeId = (i: number, j: number, k: number) => 1 + i + (nx + 1) * (j + (ny + 1) * k);
  for (let k = 0; k <= nz; k++) for (let j = 0; j <= ny; j++) for (let i = 0; i <= nx; i++) {
    nodes.push({ id: nodeId(i, j, k), x: length * i / nx, y: height * j / ny, z: width * k / nz });
  }
  const tetrahedra: MetricGmshFluidMesh['tetrahedra'] = [];
  const tetrahedronQualities: number[] = [];
  const owners = new Map<string, number[]>();
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const v000 = nodeId(i,j,k), v100 = nodeId(i+1,j,k), v010 = nodeId(i,j+1,k), v110 = nodeId(i+1,j+1,k);
    const v001 = nodeId(i,j,k+1), v101 = nodeId(i+1,j,k+1), v011 = nodeId(i,j+1,k+1), v111 = nodeId(i+1,j+1,k+1);
    const splits: [number,number,number,number][] = [
      [v000,v100,v110,v111], [v000,v110,v010,v111], [v000,v010,v011,v111],
      [v000,v011,v001,v111], [v000,v001,v101,v111], [v000,v101,v100,v111],
    ];
    for (const ids of splits) {
      const p = ids.map(id => nodes[id - 1]);
      const volume = Math.abs(determinant(
        [p[1].x-p[0].x,p[1].y-p[0].y,p[1].z-p[0].z],
        [p[2].x-p[0].x,p[2].y-p[0].y,p[2].z-p[0].z],
        [p[3].x-p[0].x,p[3].y-p[0].y,p[3].z-p[0].z],
      )) / 6;
      const edgeSquareSum = [[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]].reduce(
        (sum, [a,b]) => sum +
          (p[a].x-p[b].x)**2 + (p[a].y-p[b].y)**2 + (p[a].z-p[b].z)**2,
        0,
      );
      const quality = 12 * Math.pow(3 * volume, 2 / 3) / edgeSquareSum;
      if (!Number.isFinite(volume) || volume <= 0 || !Number.isFinite(quality) || quality <= 0) {
        throw new Error('Rectangular-duct fixture contains an invalid tetrahedron.');
      }
      tetrahedra.push({ nodeIds: ids, volumeM3: volume });
      tetrahedronQualities.push(quality);
      const cellIndex = tetrahedra.length - 1;
      for (const face of tetraFaces) {
        const key = faceKey(face.map(index => ids[index]));
        const list = owners.get(key) ?? [];
        list.push(cellIndex);
        owners.set(key, list);
      }
    }
  }
  const byId = new Map(nodes.map(node => [node.id, node]));
  const boundaryFaces: GmshBoundaryFace[] = [];
  const counts: Record<string, number> = {};
  for (const [key, adjacent] of owners) {
    if (adjacent.length > 2) throw new Error('Duct fixture generated a non-manifold face.');
    if (adjacent.length !== 1) continue;
    const ids = key.split(':').map(Number) as [number,number,number];
    const p = ids.map(id => byId.get(id)!);
    const x = p.reduce((sum, point) => sum + point.x, 0) / 3;
    const name = Math.abs(x) < 1e-12 ? 'inlet'
      : Math.abs(x - length) < 1e-12 ? 'outlet' : 'wall';
    const physicalTag = name === 'inlet' ? 1 : name === 'outlet' ? 2 : 3;
    boundaryFaces.push({ nodeIds: ids, physicalTag, physicalName: name });
    counts[name] = (counts[name] ?? 0) + 1;
  }
  const volumes = tetrahedra.map(cell => cell.volumeM3);
  const adjacency = tetrahedra.map(() => new Set<number>());
  for (const adjacent of owners.values()) {
    if (adjacent.length > 2) throw new Error('Rectangular-duct fixture contains a non-manifold tetrahedral face.');
    if (adjacent.length === 2) {
      adjacency[adjacent[0]].add(adjacent[1]);
      adjacency[adjacent[1]].add(adjacent[0]);
    }
  }
  const visited = new Set<number>();
  let connectedComponents = 0;
  for (let seed = 0; seed < tetrahedra.length; seed++) {
    if (visited.has(seed)) continue;
    connectedComponents++;
    const pending = [seed];
    visited.add(seed);
    while (pending.length) {
      const cell = pending.pop()!;
      for (const neighbor of adjacency[cell]) {
        if (visited.has(neighbor)) continue;
        visited.add(neighbor);
        pending.push(neighbor);
      }
    }
  }
  const minimumCellQuality = Math.min(...tetrahedronQualities);
  return {
    format: 'Gmsh 2.2 ASCII', nodes, tetrahedra, boundaryFaces,
    physicalNames: new Map([['inlet',1],['outlet',2],['wall',3]]),
    boundaryFaceCounts: counts,
    totalVolumeM3: volumes.reduce((sum,value)=>sum+value,0),
    minimumCellVolumeM3: Math.min(...volumes),
    maximumCellVolumeM3: Math.max(...volumes),
    connectedComponents, minimumCellQuality, metersPerNativeUnit: 1,
  };
}

function evaluateRectangularDuctVelocityDerivativePerM(
  yM: number,
  zM: number,
  axis: 'y' | 'z',
  input: { lengthM: number; widthM: number; heightM: number; dynamicViscosityPaS: number; volumetricFlowM3PerS: number },
  pressureDropPa: number,
  stepM: number,
): number {
  const maximum = axis === 'y' ? input.heightM : input.widthM;
  const coordinate = axis === 'y' ? yM : zM;
  if (![yM, zM, pressureDropPa, stepM, maximum].every(Number.isFinite) ||
      yM < 0 || yM > input.heightM || zM < 0 || zM > input.widthM ||
      stepM <= 0 || maximum <= 0) {
    throw new RangeError(
      `Invalid duct derivative sample: axis=${axis}, y=${yM}, z=${zM}, step=${stepM}, pressureDrop=${pressureDropPa} Pa.`,
    );
  }
  const evaluate = (offsetM: number) => evaluateRectangularDuctVelocityMps(
    axis === 'y' ? yM + offsetM : yM,
    axis === 'z' ? zM + offsetM : zM,
    input,
    pressureDropPa,
  );
  if (coordinate < stepM) {
    return (-3 * evaluate(0) + 4 * evaluate(stepM) - evaluate(2 * stepM)) / (2 * stepM);
  }
  if (coordinate > maximum - stepM) {
    return (3 * evaluate(0) - 4 * evaluate(-stepM) + evaluate(-2 * stepM)) / (2 * stepM);
  }
  return (evaluate(stepM) - evaluate(-stepM)) / (2 * stepM);
}

export function validateRectangularDuctProfileDerivativeSampling3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number }[];
} {
  const input = {
    lengthM: 0.05, widthM: 0.02, heightM: 0.01,
    dynamicViscosityPaS: 1, volumetricFlowM3PerS: 1,
  };
  const pressureDropPa = 100;
  const coarseStepM = 5e-6;
  const fineStepM = coarseStepM / 2;
  const checks: { name: string; passed: boolean; value: number }[] = [];
  for (const axis of ['y', 'z'] as const) {
    const maximum = axis === 'y' ? input.heightM : input.widthM;
    for (const fraction of [0, 0.25, 0.5, 0.75, 1]) {
      const yM = axis === 'y' ? maximum * fraction : input.heightM * 0.5;
      const zM = axis === 'z' ? maximum * fraction : input.widthM * 0.5;
      const coarse = evaluateRectangularDuctVelocityDerivativePerM(
        yM, zM, axis, input, pressureDropPa, coarseStepM,
      );
      const fine = evaluateRectangularDuctVelocityDerivativePerM(
        yM, zM, axis, input, pressureDropPa, fineStepM,
      );
      const velocityScalePerM = Math.max(
        Math.abs(evaluateRectangularDuctVelocityMps(yM, zM, input, pressureDropPa)) / maximum,
        1e-12,
      );
      const relativeStepDifference = Math.abs(coarse - fine) /
        Math.max(Math.abs(fine), velocityScalePerM * 1e-8);
      checks.push({
        name: `${axis}-derivative at ${fraction * 100}% of duct span is finite`,
        passed: Number.isFinite(coarse) && Number.isFinite(fine),
        value: fine,
      });
      checks.push({
        name: `${axis}-derivative at ${fraction * 100}% is stable under step halving`,
        passed: Number.isFinite(relativeStepDifference) && relativeStepDifference < 2e-4,
        value: relativeStepDifference,
      });
    }
  }
  return { passed: checks.every(check => check.passed), checks };
}

function fitPressureDropPa(mesh: MetricGmshFluidMesh, states: EulerPrimitive3D[], lengthM: number): number {
  if (!Number.isFinite(lengthM) || lengthM <= 0) throw new RangeError('Duct pressure fit requires a positive finite length.');
  if (!mesh.tetrahedra.length || states.length !== mesh.tetrahedra.length) {
    throw new Error(`Duct pressure regression requires one state per tetrahedron (cells=${mesh.tetrahedra.length}, states=${states.length}).`);
  }
  const points = mesh.tetrahedra.map((cell,index) => {
    const nodeX = cell.nodeIds.map(id => mesh.nodes[id - 1]?.x);
    const x = nodeX.reduce((sum,value) => sum + (value ?? Number.NaN),0) / 4;
    const pressurePa = states[index]?.pressurePa;
    if (!nodeX.every(Number.isFinite) || !Number.isFinite(x) ||
        !Number.isFinite(pressurePa) || pressurePa <= 0) {
      throw new RangeError(
        `Duct pressure regression received an invalid cell sample: cell=${index}, x=${x} m, ` +
        `pressure=${pressurePa} Pa, nodeX=[${nodeX.join(', ')}] m.`,
      );
    }
    return { x, p: pressurePa };
  });
  const meanX = points.reduce((sum,p)=>sum+p.x,0)/points.length;
  const meanP = points.reduce((sum,p)=>sum+p.p,0)/points.length;
  const numerator = points.reduce((sum,p)=>sum+(p.x-meanX)*(p.p-meanP),0);
  const denominator = points.reduce((sum,p)=>sum+(p.x-meanX)**2,0);
  if (!Number.isFinite(numerator) || !Number.isFinite(denominator) || !(denominator > 0)) {
    throw new Error(`Duct pressure regression is invalid: covariance=${numerator}, axialVariance=${denominator} m².`);
  }
  const pressureDropPa = -numerator / denominator * lengthM;
  if (!Number.isFinite(pressureDropPa) || pressureDropPa <= 0) {
    throw new RangeError(
      `Duct pressure regression produced a non-physical pressure drop: ${pressureDropPa} Pa ` +
      `(slope=${numerator / denominator} Pa/m, length=${lengthM} m, cells=${points.length}).`,
    );
  }
  return pressureDropPa;
}

/** Regression checks for finite, physically directed pressure-profile fitting. */
export function validateRectangularDuctPressureFit3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const mesh = makeDuctMesh(2);
  const lengthM = 0.05;
  const states = mesh.tetrahedra.map(cell => {
    const x = cell.nodeIds.reduce((sum,id) => sum + mesh.nodes[id - 1].x,0) / 4;
    return {
      densityKgM3: 1.2,
      velocityMps: [0, 0, 0] as [number, number, number],
      pressurePa: 200 - (100 / lengthM) * x,
    };
  });
  const fittedPressureDropPa = fitPressureDropPa(mesh, states, lengthM);
  const pressureDropErrorPa = Math.abs(fittedPressureDropPa - 100);
  const invalidPressureRejected = (() => {
    try {
      fitPressureDropPa(mesh, states.map((state,index) => index === 0
        ? { ...state, pressurePa: Number.NaN } : state), lengthM);
      return false;
    } catch (error) {
      return error instanceof RangeError && String(error).includes('cell=0');
    }
  })();
  const reversedPressureRejected = (() => {
    try {
      fitPressureDropPa(mesh, states.map(state => ({ ...state, pressurePa: 100 + 100 * (
        mesh.tetrahedra[states.indexOf(state)].nodeIds.reduce((sum,id) => sum + mesh.nodes[id - 1].x,0) / 4
      ) / lengthM })), lengthM);
      return false;
    } catch (error) {
      return error instanceof RangeError && String(error).includes('non-physical pressure drop');
    }
  })();
  const checks = [
    { name: 'Linear axial pressure profile recovers the imposed pressure drop', passed: pressureDropErrorPa < 1e-9, value: pressureDropErrorPa, limit: 1e-9 },
    { name: 'Non-finite cell pressure is rejected with its cell index', passed: invalidPressureRejected, value: invalidPressureRejected ? 0 : 1, limit: 0 },
    { name: 'Pressure rise toward the outlet is rejected as a non-physical drop', passed: reversedPressureRejected, value: reversedPressureRejected ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}

/**
 * Fast manufactured-solution probe for the tetrahedral velocity-gradient
 * reconstruction used by the viscous operator. It bypasses time integration:
 * exact fully-developed duct velocities are sampled at cell centroids, wall
 * ghost states are built by the production stencil builder, and the recovered
 * cross-sectional gradients are compared with the analytical derivatives.
 *
 * This separates mesh/stencil reconstruction error from errors in the
 * transiently evolved velocity field without running the multi-hour benchmark.
 */
function gradientStencilConditionNumber3D(
  origin: [number, number, number],
  samples: { positionM: [number, number, number] }[],
): number {
  const matrix = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (const sample of samples) {
    const delta = sample.positionM.map((value, axis) => value - origin[axis]);
    const distanceSquared = delta.reduce((sum, value) => sum + value * value, 0);
    if (!(distanceSquared > 0)) continue;
    const weight = 1 / distanceSquared;
    for (let row = 0; row < 3; row++) {
      for (let column = 0; column < 3; column++) {
        matrix[row][column] += weight * delta[row] * delta[column];
      }
    }
  }
  // Jacobi diagonalization of the symmetric 3x3 weighted geometry matrix.
  for (let sweep = 0; sweep < 16; sweep++) {
    let p = 0, q = 1;
    if (Math.abs(matrix[0][2]) > Math.abs(matrix[p][q])) { p = 0; q = 2; }
    if (Math.abs(matrix[1][2]) > Math.abs(matrix[p][q])) { p = 1; q = 2; }
    if (Math.abs(matrix[p][q]) < 1e-14 * Math.max(1, ...matrix.map((row, i) => Math.abs(row[i])))) break;
    const angle = 0.5 * Math.atan2(2 * matrix[p][q], matrix[q][q] - matrix[p][p]);
    const cosine = Math.cos(angle), sine = Math.sin(angle);
    const app = cosine * cosine * matrix[p][p] - 2 * sine * cosine * matrix[p][q] + sine * sine * matrix[q][q];
    const aqq = sine * sine * matrix[p][p] + 2 * sine * cosine * matrix[p][q] + cosine * cosine * matrix[q][q];
    for (let k = 0; k < 3; k++) {
      if (k === p || k === q) continue;
      const akp = cosine * matrix[k][p] - sine * matrix[k][q];
      const akq = sine * matrix[k][p] + cosine * matrix[k][q];
      matrix[k][p] = matrix[p][k] = akp;
      matrix[k][q] = matrix[q][k] = akq;
    }
    matrix[p][p] = app;
    matrix[q][q] = aqq;
    matrix[p][q] = matrix[q][p] = 0;
  }
  const eigenvalues = [matrix[0][0], matrix[1][1], matrix[2][2]];
  const minimum = Math.min(...eigenvalues);
  const maximum = Math.max(...eigenvalues);
  return minimum > 0 ? maximum / minimum : Number.POSITIVE_INFINITY;
}

/**
 * Fit the fully-developed axial velocity with a local quadratic in the two
 * cross-sectional coordinates. Coordinates are scaled by local cell widths
 * before forming the six-term basis, avoiding unit-driven conditioning.
 * This is a diagnostic candidate for curved-profile gradients, not yet used
 * by the production solver.
 */
function reconstructQuadraticCrossSectionGradient(
  centerM: [number, number, number],
  originVelocity: number,
  samples: { positionM: [number, number, number]; state: EulerPrimitive3D }[],
  heightM: number,
  widthM: number,
  cellsPerAxis: number,
): [number, number] {
  const scaleY = heightM / cellsPerAxis;
  const scaleZ = widthM / cellsPerAxis;
  const normal = Array.from({ length: 6 }, () => Array(6).fill(0));
  const rhs = Array(6).fill(0);
  const addSample = (dy: number, dz: number, value: number) => {
    const y = dy / scaleY, z = dz / scaleZ;
    const basis = [1, y, z, y * y, y * z, z * z];
    for (let row = 0; row < 6; row++) {
      rhs[row] += basis[row] * value;
      for (let column = 0; column < 6; column++) {
        normal[row][column] += basis[row] * basis[column];
      }
    }
  };
  addSample(0, 0, originVelocity);
  for (const sample of samples) {
    addSample(
      sample.positionM[1] - centerM[1],
      sample.positionM[2] - centerM[2],
      sample.state.velocityMps[0],
    );
  }
  const augmented = normal.map((row, index) => [...row, rhs[index]]);
  const matrixScale = Math.max(1, ...normal.flat().map(Math.abs));
  for (let column = 0; column < 6; column++) {
    let pivot = column;
    for (let row = column + 1; row < 6; row++) {
      if (Math.abs(augmented[row][column]) > Math.abs(augmented[pivot][column])) pivot = row;
    }
    if (Math.abs(augmented[pivot][column]) <= 1e-11 * matrixScale) {
      throw new Error('Quadratic cross-section stencil is rank-deficient.');
    }
    [augmented[column], augmented[pivot]] = [augmented[pivot], augmented[column]];
    const divisor = augmented[column][column];
    for (let j = column; j < 7; j++) augmented[column][j] /= divisor;
    for (let row = 0; row < 6; row++) {
      if (row === column) continue;
      const factor = augmented[row][column];
      for (let j = column; j < 7; j++) augmented[row][j] -= factor * augmented[column][j];
    }
  }
  return [augmented[1][6] / scaleY, augmented[2][6] / scaleZ];
}

export function diagnoseRectangularDuctGradientStencil3D(cellsPerAxis: number): {
  cellsPerAxis: number;
  tetrahedra: number;
  relativeL2Error: number;
  twoRingRelativeL2Error: number;
  twoRingQuadraticRelativeL2Error: number;
  twoRingQuadraticRankDeficientCellCount: number;
  threeRingRelativeL2Error: number;
  maximumAbsoluteErrorPerS: number;
  wallNormalGradientRelativeL2Error: number;
  reconstructedWallNormalGradientRelativeL2Error: number;
  maximumWallNormalGradientErrorPerS: number;
  maximumReconstructedWallNormalGradientErrorPerS: number;
  interiorFaceViscousFluxRelativeL2Error: number;
  weightedInteriorFaceViscousFluxRelativeL2Error: number;
  minimumInteriorFaceDistanceRatio: number;
  maximumInteriorFaceDistanceRatio: number;
  correctedInteriorFaceViscousFluxRelativeL2Error: number;
  maximumInteriorFaceViscousFluxErrorPa: number;
  productionCellViscousDivergenceRelativeL2Error: number;
  twoRingCellViscousDivergenceRelativeL2Error: number;
  threeRingCellViscousDivergenceRelativeL2Error: number;
  exactFaceQuadratureDivergenceRelativeL2Error: number;
  productionWallViscousTractionRelativeL2Error: number;
  productionAxialFaceViscousTractionRmsPa: number;
  maximumProductionAxialFaceViscousTractionPa: number;
  wallFaceViscousDivergenceErrorRelativeL2: number;
  interiorFaceViscousDivergenceErrorRelativeL2: number;
  axialFaceViscousDivergenceErrorRelativeL2: number;
  crossSectionFaceViscousDivergenceErrorRelativeL2: number;
  inletOutletFaceViscousDivergenceErrorRelativeL2: number;
  wallYFaceViscousDivergenceErrorRelativeL2: number;
  wallZFaceViscousDivergenceErrorRelativeL2: number;
  crossSectionYFaceViscousDivergenceErrorRelativeL2: number;
  crossSectionZFaceViscousDivergenceErrorRelativeL2: number;
  wallYFaceTractionRelativeL2Error: number;
  wallZFaceTractionRelativeL2Error: number;
  interiorYFaceTractionRelativeL2Error: number;
  interiorZFaceTractionRelativeL2Error: number;
  weightingRelativeL2Errors: { distanceWeightPower: number; oneRing: number; twoRing: number; threeRing: number }[];
  interiorStencilSampleCountMin: number;
  interiorStencilSampleCountMean: number;
  interiorStencilSampleCountMax: number;
  twoRingInteriorStencilSampleCountMin: number;
  twoRingInteriorStencilSampleCountMean: number;
  twoRingInteriorStencilSampleCountMax: number;
  twoRingInteriorStencilConditionNumberMax: number;
  interiorStencilConditionNumberMax: number;
  wallAdjacentStencilCount: number;
  wallAdjacentStencilSampleCountMean: number;
  wallAdjacentStencilConditionNumberMax: number;
  nonWallInteriorStencilSampleCountMean: number;
  nonWallInteriorStencilConditionNumberMax: number;
} {
  if (!Number.isInteger(cellsPerAxis) || cellsPerAxis < 2 || cellsPerAxis > 12) {
    throw new RangeError('Stencil diagnostic requires an integer cross-section resolution from 2 to 12.');
  }
  const lengthM = 0.05, widthM = 0.02, heightM = 0.01;
  const pressureDropPa = 100, viscosityPaS = 1;
  const mesh = makeDuctMesh(cellsPerAxis);
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const input = {
    lengthM, widthM, heightM, dynamicViscosityPaS: viscosityPaS,
    volumetricFlowM3PerS: 1,
  };
  const states = mesh.tetrahedra.map(cell => {
    const points = cell.nodeIds.map(id => mesh.nodes[id - 1]);
    const y = points.reduce((sum, point) => sum + point.y, 0) / 4;
    const z = points.reduce((sum, point) => sum + point.z, 0) / 4;
    const velocity = evaluateRectangularDuctVelocityMps(y, z, input, pressureDropPa);
    return {
      densityKgM3: 1.2,
      pressurePa: 101325,
      velocityMps: [velocity, 0, 0] as [number, number, number],
    };
  });
  const stencils = buildTetraWallGradientStencils3D(mesh, topology, states, {
    wallBoundaryNames: ['wall'],
    zeroGradientBoundaryNames: ['inlet', 'outlet'],
    thermalBoundary: { mode: 'adiabatic' },
  });
  // Compare face-neighbor, two-ring and three-ring graph stencils, and several
  // distance-weight exponents. This is diagnostic only: production continues
  // to use the established one-ring inverse-square weighting (power=2).
  const adjacency = mesh.tetrahedra.map(() => new Set<number>());
  for (const face of topology.faces) {
    if (face.neighborCell === null) continue;
    adjacency[face.ownerCell].add(face.neighborCell);
    adjacency[face.neighborCell].add(face.ownerCell);
  }
  const expandedSamples = stencils.map((stencil, cellIndex) => {
    let frontier = new Set(stencil.neighborCellIndices);
    const visited = new Set(frontier);
    const byRing: number[][] = [[], []];
    for (let ring = 0; ring < 2; ring++) {
      const next = new Set<number>();
      for (const neighbor of frontier) {
        for (const candidate of adjacency[neighbor]) {
          if (candidate !== cellIndex && !visited.has(candidate)) {
            visited.add(candidate);
            next.add(candidate);
            byRing[ring].push(candidate);
          }
        }
      }
      frontier = next;
    }
    const position = (index: number): [number, number, number] => {
      const points = mesh.tetrahedra[index].nodeIds.map(id => mesh.nodes[id - 1]);
      return [0, 1, 2].map(axis =>
        points.reduce((sum, point) => sum + (axis === 0 ? point.x : axis === 1 ? point.y : point.z), 0) / 4
      ) as [number, number, number];
    };
    return [2, 3].map(ringCount => {
      const seenPositions = new Set(stencil.samples.map(sample => sample.positionM.join(',')));
      const extraSamples = byRing.slice(0, ringCount - 1).flat().flatMap(index => {
        const positionM = position(index);
        const distanceSquared = positionM.reduce(
          (sum, value, axis) => sum + (value - stencil.centerM[axis]) ** 2, 0,
        );
        const key = positionM.join(',');
        if (distanceSquared <= 1e-24 || seenPositions.has(key)) return [];
        seenPositions.add(key);
        return [{ positionM, state: states[index] }];
      });
      return { samples: [...stencil.samples, ...extraSamples] };
    });
  });
  const interiorStencilEntries = stencils.map((stencil, index) => ({ stencil, index })).filter(({ stencil }) =>
    stencil.centerM[0] >= 0.1 * lengthM && stencil.centerM[0] <= 0.9 * lengthM
  );
  const wallAdjacentCellIndices = new Set(topology.faces
    .filter(face => face.neighborCell === null && face.boundaryName === 'wall')
    .map(face => face.ownerCell));
  const wallAdjacentInteriorStencils = interiorStencilEntries.filter(({ index }) =>
    wallAdjacentCellIndices.has(index)
  );
  const nonWallInteriorStencils = interiorStencilEntries.filter(({ index }) =>
    !wallAdjacentCellIndices.has(index)
  );
  if (!wallAdjacentInteriorStencils.length || !nonWallInteriorStencils.length) {
    throw new Error('Stencil conditioning diagnostic requires both wall-adjacent and non-wall interior cells.');
  }
  const interiorStencils = interiorStencilEntries.map(({ stencil }) => stencil);
  const interiorSampleCounts = interiorStencils.map(stencil => stencil.samples.length);
  const twoRingInteriorStencils = interiorStencilEntries.map(({ index }) => ({
    centerM: stencils[index].centerM,
    samples: expandedSamples[index][0].samples,
  }));
  const twoRingInteriorSampleCounts = twoRingInteriorStencils.map(stencil => stencil.samples.length);
  const twoRingInteriorStencilConditionNumberMax = Math.max(...twoRingInteriorStencils.map(stencil =>
    gradientStencilConditionNumber3D(stencil.centerM, stencil.samples)
  ));
  const interiorStencilConditionNumberMax = Math.max(...interiorStencils.map(stencil =>
    gradientStencilConditionNumber3D(stencil.centerM, stencil.samples)
  ));
  const wallAdjacentStencilConditionNumberMax = Math.max(...wallAdjacentInteriorStencils.map(({ stencil }) =>
    gradientStencilConditionNumber3D(stencil.centerM, stencil.samples)
  ));
  const nonWallInteriorStencilConditionNumberMax = Math.max(...nonWallInteriorStencils.map(({ stencil }) =>
    gradientStencilConditionNumber3D(stencil.centerM, stencil.samples)
  ));
  const wallAdjacentStencilSampleCountMean = wallAdjacentInteriorStencils.reduce(
    (sum, { stencil }) => sum + stencil.samples.length, 0,
  ) / wallAdjacentInteriorStencils.length;
  const nonWallInteriorStencilSampleCountMean = nonWallInteriorStencils.reduce(
    (sum, { stencil }) => sum + stencil.samples.length, 0,
  ) / nonWallInteriorStencils.length;
  const h = Math.min(heightM, widthM) * 1e-4;
  const powers = [0, 1, 2, 4];
  const errorSquared = powers.map(() => [0, 0, 0]);
  const quadraticErrorSquared = { error: 0, reference: 0 };
  let twoRingQuadraticRankDeficientCellCount = 0;
  const referenceSquared = [0, 0, 0];
  const maximumAbsoluteErrorPerS = powers.map(() => [0, 0, 0]);
  let totalVolume = 0;
  for (let index = 0; index < mesh.tetrahedra.length; index++) {
    const cell = mesh.tetrahedra[index];
    const center = stencils[index].centerM;
    if (center[0] < 0.1 * lengthM || center[0] > 0.9 * lengthM) continue;
    const exactY = evaluateRectangularDuctVelocityDerivativePerM(
      center[1], center[2], 'y', input, pressureDropPa, h,
    );
    const exactZ = evaluateRectangularDuctVelocityDerivativePerM(
      center[1], center[2], 'z', input, pressureDropPa, h,
    );
    const referenceMagnitudeSquared = exactY ** 2 + exactZ ** 2;
    const reconstructions = [
      stencils[index].samples,
      expandedSamples[index][0].samples,
      expandedSamples[index][1].samples,
    ];
    try {
      const quadratic = reconstructQuadraticCrossSectionGradient(
        center, states[index].velocityMps[0], expandedSamples[index][0].samples,
        heightM, widthM, cellsPerAxis,
      );
      const quadraticErrorY = quadratic[0] - exactY;
      const quadraticErrorZ = quadratic[1] - exactZ;
      quadraticErrorSquared.error += cell.volumeM3 * (quadraticErrorY ** 2 + quadraticErrorZ ** 2);
      quadraticErrorSquared.reference += cell.volumeM3 * referenceMagnitudeSquared;
    } catch {
      twoRingQuadraticRankDeficientCellCount++;
    }
    for (let variant = 0; variant < reconstructions.length; variant++) {
      for (let powerIndex = 0; powerIndex < powers.length; powerIndex++) {
        const reconstructed = reconstructPrimitiveGradients3D(
          center, states[index], reconstructions[variant], 287.05, powers[powerIndex],
        ).velocityGradientPerS[0];
        const errorY = reconstructed[1] - exactY;
        const errorZ = reconstructed[2] - exactZ;
        errorSquared[powerIndex][variant] += cell.volumeM3 * (errorY ** 2 + errorZ ** 2);
        maximumAbsoluteErrorPerS[powerIndex][variant] = Math.max(
          maximumAbsoluteErrorPerS[powerIndex][variant], Math.hypot(errorY, errorZ),
        );
      }
      referenceSquared[variant] += cell.volumeM3 * referenceMagnitudeSquared;
    }
    totalVolume += cell.volumeM3;
  }
  if (!(totalVolume > 0) || referenceSquared.some(value => !(value > 0))) {
    throw new Error('Stencil diagnostic did not produce a non-empty physical comparison region.');
  }
  const relativeErrors = errorSquared.map(row =>
    row.map((value, variant) => Math.sqrt(value / referenceSquared[variant])),
  );
  const derivativeAt = (y: number, z: number, axis: 'y' | 'z'): number =>
    evaluateRectangularDuctVelocityDerivativePerM(
      y, z, axis, input, pressureDropPa, h,
    );
  const wallNormalErrorSquared = { error: 0, reference: 0 };
  const reconstructedWallNormalErrorSquared = { error: 0, reference: 0 };
  let maximumWallNormalGradientErrorPerS = 0;
  let maximumReconstructedWallNormalGradientErrorPerS = 0;
  for (const face of topology.faces) {
    if (face.neighborCell !== null || face.boundaryName !== 'wall') continue;
    const center = stencils[face.ownerCell].centerM;
    const signedDistance = center.reduce(
      (sum, value, axis) => sum + (value - face.centerM[axis]) * face.outwardNormal[axis], 0,
    );
    const distance = -signedDistance;
    if (!(distance > 0)) throw new Error('Wall-normal diagnostic found an invalid owner-to-face distance.');
    const exactY = derivativeAt(face.centerM[1], face.centerM[2], 'y');
    const exactZ = derivativeAt(face.centerM[1], face.centerM[2], 'z');
    const exactNormal = exactY * face.outwardNormal[1] + exactZ * face.outwardNormal[2];
    const rawGradient = reconstructPrimitiveGradients3D(
      center, states[face.ownerCell], stencils[face.ownerCell].samples,
    ).velocityGradientPerS[0];
    // Match production's skew-aware no-slip correction: first account for
    // the tangential centroid-to-face-centroid extrapolation, then enforce
    // the remaining wall-value difference along the face normal.
    const faceOffset = face.centerM.map((value, axis) => value - center[axis]);
    const tangentialOffset = faceOffset.map((value, axis) =>
      value - distance * face.outwardNormal[axis]
    );
    const tangentialExtrapolation = rawGradient.reduce(
      (sum, value, axis) => sum + value * tangentialOffset[axis], 0,
    );
    const productionNormal = (
      -states[face.ownerCell].velocityMps[0] - tangentialExtrapolation
    ) / distance;
    const reconstructedNormal = rawGradient[1] * face.outwardNormal[1] + rawGradient[2] * face.outwardNormal[2];
    const error = productionNormal - exactNormal;
    const reconstructedError = reconstructedNormal - exactNormal;
    wallNormalErrorSquared.error += face.areaM2 * error ** 2;
    reconstructedWallNormalErrorSquared.error += face.areaM2 * reconstructedError ** 2;
    wallNormalErrorSquared.reference += face.areaM2 * exactNormal ** 2;
    reconstructedWallNormalErrorSquared.reference += face.areaM2 * exactNormal ** 2;
    maximumWallNormalGradientErrorPerS = Math.max(maximumWallNormalGradientErrorPerS, Math.abs(error));
    maximumReconstructedWallNormalGradientErrorPerS = Math.max(
      maximumReconstructedWallNormalGradientErrorPerS, Math.abs(reconstructedError),
    );
  }
  if (!(wallNormalErrorSquared.reference > 0)) {
    throw new Error('Wall-normal diagnostic did not produce a non-empty wall comparison.');
  }
  // Compare the actual interior-face viscous traction produced by the
  // arithmetic average of cell gradients with the analytical traction at
  // each face centre. Also measure a standard non-orthogonal correction based
  // on the cell-to-cell velocity jump; neither variant changes production.
  let interiorFaceErrorSquared = 0;
  let weightedInteriorFaceErrorSquared = 0;
  let correctedInteriorFaceErrorSquared = 0;
  let interiorFaceReferenceSquared = 0;
  let maximumInteriorFaceViscousFluxErrorPa = 0;
  let minimumInteriorFaceDistanceRatio = Number.POSITIVE_INFINITY;
  let maximumInteriorFaceDistanceRatio = 0;
  for (const face of topology.faces) {
    if (face.neighborCell === null || face.centerM[0] < 0.1 * lengthM || face.centerM[0] > 0.9 * lengthM) continue;
    const owner = face.ownerCell, neighbor = face.neighborCell;
    const ownerGradient = reconstructPrimitiveGradients3D(
      stencils[owner].centerM, states[owner], stencils[owner].samples,
    ).velocityGradientPerS[0];
    const neighborGradient = reconstructPrimitiveGradients3D(
      stencils[neighbor].centerM, states[neighbor], stencils[neighbor].samples,
    ).velocityGradientPerS[0];
    const averageGradient = ownerGradient.map((value, axis) =>
      0.5 * (value + neighborGradient[axis])
    ) as [number, number, number];
    const ownerDistance = Math.abs(stencils[owner].centerM.reduce(
      (sum, value, axis) => sum + (value - face.centerM[axis]) * face.outwardNormal[axis], 0,
    ));
    const neighborDistance = Math.abs(stencils[neighbor].centerM.reduce(
      (sum, value, axis) => sum + (value - face.centerM[axis]) * face.outwardNormal[axis], 0,
    ));
    const distanceSum = ownerDistance + neighborDistance;
    const distanceRatio = Math.max(ownerDistance, neighborDistance) / Math.min(ownerDistance, neighborDistance);
    minimumInteriorFaceDistanceRatio = Math.min(minimumInteriorFaceDistanceRatio, distanceRatio);
    maximumInteriorFaceDistanceRatio = Math.max(maximumInteriorFaceDistanceRatio, distanceRatio);
    if (!(ownerDistance > 0) || !(neighborDistance > 0) || !Number.isFinite(distanceSum)) {
      throw new Error('Interior-face diagnostic found invalid centroid-to-face distances.');
    }
    const weightedGradient = ownerGradient.map((value, axis) =>
      (neighborDistance * value + ownerDistance * neighborGradient[axis]) / distanceSum
    ) as [number, number, number];
    const centerDelta = stencils[neighbor].centerM.map((value, axis) =>
      value - stencils[owner].centerM[axis]
    ) as [number, number, number];
    const deltaSquared = centerDelta.reduce((sum, value) => sum + value * value, 0);
    if (!(deltaSquared > 0)) throw new Error('Interior-face diagnostic found coincident cell centres.');
    const velocityJump = states[neighbor].velocityMps[0] - states[owner].velocityMps[0];
    const predictedJump = averageGradient.reduce((sum, value, axis) => sum + value * centerDelta[axis], 0);
    const correctedGradient = averageGradient.map((value, axis) =>
      value + (velocityJump - predictedJump) * centerDelta[axis] / deltaSquared
    ) as [number, number, number];
    const exactY = derivativeAt(face.centerM[1], face.centerM[2], 'y');
    const exactZ = derivativeAt(face.centerM[1], face.centerM[2], 'z');
    const exactTraction = viscosityPaS * (
      exactY * face.outwardNormal[1] + exactZ * face.outwardNormal[2]
    );
    const averageTraction = viscosityPaS * (
      averageGradient[1] * face.outwardNormal[1] + averageGradient[2] * face.outwardNormal[2]
    );
    const weightedTraction = viscosityPaS * (
      weightedGradient[1] * face.outwardNormal[1] + weightedGradient[2] * face.outwardNormal[2]
    );
    const correctedTraction = viscosityPaS * (
      correctedGradient[1] * face.outwardNormal[1] + correctedGradient[2] * face.outwardNormal[2]
    );
    const weight = face.areaM2;
    interiorFaceErrorSquared += weight * (averageTraction - exactTraction) ** 2;
    weightedInteriorFaceErrorSquared += weight * (weightedTraction - exactTraction) ** 2;
    correctedInteriorFaceErrorSquared += weight * (correctedTraction - exactTraction) ** 2;
    interiorFaceReferenceSquared += weight * exactTraction ** 2;
    maximumInteriorFaceViscousFluxErrorPa = Math.max(
      maximumInteriorFaceViscousFluxErrorPa,
      Math.abs(averageTraction - exactTraction),
    );
  }
  if (!(interiorFaceReferenceSquared > 0)) {
    throw new Error('Interior-face viscous-flux diagnostic produced no physical comparison area.');
  }
  const interiorFaceViscousFluxRelativeL2Error = Math.sqrt(
    interiorFaceErrorSquared / interiorFaceReferenceSquared,
  );
  const weightedInteriorFaceViscousFluxRelativeL2Error = Math.sqrt(
    weightedInteriorFaceErrorSquared / interiorFaceReferenceSquared,
  );
  const correctedInteriorFaceViscousFluxRelativeL2Error = Math.sqrt(
    correctedInteriorFaceErrorSquared / interiorFaceReferenceSquared,
  );
  // Compare the complete finite-volume viscous momentum divergence against
  // the manufactured Poisson source for fully developed duct flow:
  // mu * Laplacian(u_x) = dp/dx = -pressureDropPa / lengthM.
  // This includes production wall correction and shared interior-face assembly.
  const productionGradients = stencils.map((stencil, index) =>
    reconstructPrimitiveGradients3D(stencil.centerM, states[index], stencil.samples)
  );
  const assembledViscous = assembleTetraViscousFaceFluxes3D(
    topology, states, productionGradients,
    { dynamicViscosityPaS: viscosityPaS, thermalConductivityWPerMK: 0 },
    { wallBoundaryNames: ['wall'], cellCentersM: stencils.map(stencil => stencil.centerM),
      zeroGradientBoundaryNames: ['inlet', 'outlet'], thermalBoundary: { mode: 'adiabatic' } },
  );
  let productionWallTractionErrorSquared = 0;
  let productionWallTractionReferenceSquared = 0;
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    if (face.neighborCell !== null || face.boundaryName !== 'wall') continue;
    const exactY = derivativeAt(face.centerM[1], face.centerM[2], 'y');
    const exactZ = derivativeAt(face.centerM[1], face.centerM[2], 'z');
    const exactTraction = viscosityPaS * (
      exactY * face.outwardNormal[1] + exactZ * face.outwardNormal[2]
    );
    const productionTraction = assembledViscous.integratedFaceFluxes[faceIndex][1] / face.areaM2;
    productionWallTractionErrorSquared += face.areaM2 * (productionTraction - exactTraction) ** 2;
    productionWallTractionReferenceSquared += face.areaM2 * exactTraction ** 2;
  }
  if (!(productionWallTractionReferenceSquared > 0)) {
    throw new Error('Production wall-traction diagnostic produced no physical comparison area.');
  }
  const productionWallViscousTractionRelativeL2Error = Math.sqrt(
    productionWallTractionErrorSquared / productionWallTractionReferenceSquared,
  );
  const directionalTraction = {
    wallY: { error: 0, reference: 0 },
    wallZ: { error: 0, reference: 0 },
    interiorY: { error: 0, reference: 0 },
    interiorZ: { error: 0, reference: 0 },
  };
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    const isWall = face.neighborCell === null && face.boundaryName === 'wall';
    const isInteriorCrossSection = face.neighborCell !== null &&
      Math.abs(face.outwardNormal[0]) < 0.9 &&
      face.centerM[0] >= 0.1 * lengthM && face.centerM[0] <= 0.9 * lengthM;
    if (!isWall && !isInteriorCrossSection) continue;
    const axis = Math.abs(face.outwardNormal[1]) >= Math.abs(face.outwardNormal[2]) ? 'Y' : 'Z';
    const group = isWall ? (axis === 'Y' ? directionalTraction.wallY : directionalTraction.wallZ)
      : (axis === 'Y' ? directionalTraction.interiorY : directionalTraction.interiorZ);
    const exactY = derivativeAt(face.centerM[1], face.centerM[2], 'y');
    const exactZ = derivativeAt(face.centerM[1], face.centerM[2], 'z');
    const exactTraction = viscosityPaS * (
      exactY * face.outwardNormal[1] + exactZ * face.outwardNormal[2]
    );
    const productionTraction = assembledViscous.integratedFaceFluxes[faceIndex][1] / face.areaM2;
    group.error += face.areaM2 * (productionTraction - exactTraction) ** 2;
    group.reference += face.areaM2 * exactTraction ** 2;
  }
  const directionalTractionError = (group: { error: number; reference: number }) => {
    if (!(group.reference > 0)) throw new Error('Directional face-traction diagnostic has no physical reference area.');
    return Math.sqrt(group.error / group.reference);
  };
  // Fully developed manufactured flow has no axial velocity gradient, so
  // the x-momentum traction on an x-normal interior face is exactly zero.
  // Measure the production assembler's axial-face traction separately: this
  // term is omitted by the cross-sectional face-gradient diagnostic above.
  let axialFaceTractionSquaredArea = 0;
  let axialFaceArea = 0;
  let maximumProductionAxialFaceViscousTractionPa = 0;
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    if (face.neighborCell === null || Math.abs(face.outwardNormal[0]) < 0.9 ||
        face.centerM[0] < 0.1 * lengthM || face.centerM[0] > 0.9 * lengthM) continue;
    const traction = assembledViscous.integratedFaceFluxes[faceIndex][1] / face.areaM2;
    axialFaceTractionSquaredArea += face.areaM2 * traction ** 2;
    axialFaceArea += face.areaM2;
    maximumProductionAxialFaceViscousTractionPa = Math.max(
      maximumProductionAxialFaceViscousTractionPa, Math.abs(traction),
    );
  }
  if (!(axialFaceArea > 0)) {
    throw new Error('Axial-face viscous-traction diagnostic produced no interior axial faces.');
  }
  const productionAxialFaceViscousTractionRmsPa = Math.sqrt(
    axialFaceTractionSquaredArea / axialFaceArea,
  );
  // Integrate the manufactured traction over each triangular face with a
  // symmetric three-point degree-two triangle rule. Evaluating only at the
  // face centroid is not an exact reference for the nonlinear rectangular-duct
  // profile and can hide a separate face-quadrature contribution to divergence.
  const exactFaceDivergence = mesh.tetrahedra.map(() => 0);
  const triangleQuadrature = [
    [2 / 3, 1 / 6, 1 / 6],
    [1 / 6, 2 / 3, 1 / 6],
    [1 / 6, 1 / 6, 2 / 3],
  ] as const;
  for (const face of topology.faces) {
    const vertices = face.nodeIds.map(id => mesh.nodes[id - 1]);
    if (vertices.length !== 3 || vertices.some(vertex => !vertex)) {
      throw new Error('Exact viscous face quadrature encountered a missing triangle vertex.');
    }
    const integrated = triangleQuadrature.reduce((sum, barycentric) => {
      const y = barycentric.reduce((value, weight, index) => value + weight * vertices[index].y, 0);
      const z = barycentric.reduce((value, weight, index) => value + weight * vertices[index].z, 0);
      const exactY = derivativeAt(y, z, 'y');
      const exactZ = derivativeAt(y, z, 'z');
      const traction = viscosityPaS * (
        exactY * face.outwardNormal[1] + exactZ * face.outwardNormal[2]
      );
      return sum + traction * face.areaM2 / triangleQuadrature.length;
    }, 0);
    exactFaceDivergence[face.ownerCell] += integrated;
    if (face.neighborCell !== null) exactFaceDivergence[face.neighborCell] -= integrated;
  }
  let productionDivergenceErrorSquared = 0;
  let exactQuadratureErrorSquared = 0;
  let divergenceReferenceSquared = 0;
  const faceErrorByGroup = {
    wall: mesh.tetrahedra.map(() => 0),
    interior: mesh.tetrahedra.map(() => 0),
    axial: mesh.tetrahedra.map(() => 0),
    crossSection: mesh.tetrahedra.map(() => 0),
    inletOutlet: mesh.tetrahedra.map(() => 0),
    wallY: mesh.tetrahedra.map(() => 0),
    wallZ: mesh.tetrahedra.map(() => 0),
    crossSectionY: mesh.tetrahedra.map(() => 0),
    crossSectionZ: mesh.tetrahedra.map(() => 0),
  };
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    const exactY = derivativeAt(face.centerM[1], face.centerM[2], 'y');
    const exactZ = derivativeAt(face.centerM[1], face.centerM[2], 'z');
    const exactTraction = viscosityPaS * (
      exactY * face.outwardNormal[1] + exactZ * face.outwardNormal[2]
    );
    const productionTraction = assembledViscous.integratedFaceFluxes[faceIndex][1] / face.areaM2;
    const integratedError = (productionTraction - exactTraction) * face.areaM2;
    const applyError = (target: number[]) => {
      target[face.ownerCell] += integratedError;
      if (face.neighborCell !== null) target[face.neighborCell] -= integratedError;
    };
    if (face.neighborCell !== null) {
      applyError(faceErrorByGroup.interior);
      applyError(Math.abs(face.outwardNormal[0]) >= 0.9
        ? faceErrorByGroup.axial : faceErrorByGroup.crossSection);
      if (Math.abs(face.outwardNormal[0]) < 0.9) {
        applyError(Math.abs(face.outwardNormal[1]) >= Math.abs(face.outwardNormal[2])
          ? faceErrorByGroup.crossSectionY : faceErrorByGroup.crossSectionZ);
      }
    } else if (face.boundaryName === 'wall') {
      applyError(faceErrorByGroup.wall);
      applyError(Math.abs(face.outwardNormal[1]) >= 0.9
        ? faceErrorByGroup.wallY : faceErrorByGroup.wallZ);
    } else if (face.boundaryName === 'inlet' || face.boundaryName === 'outlet') {
      applyError(faceErrorByGroup.inletOutlet);
    }
  }
  for (let index = 0; index < mesh.tetrahedra.length; index++) {
    const center = stencils[index].centerM;
    if (center[0] < 0.1 * lengthM || center[0] > 0.9 * lengthM) continue;
    const expectedIntegratedDivergence = -(pressureDropPa / lengthM) * mesh.tetrahedra[index].volumeM3;
    const productionIntegratedDivergence = -assembledViscous.cellResiduals[index][1];
    const exactQuadratureIntegratedDivergence = exactFaceDivergence[index];
    productionDivergenceErrorSquared += (productionIntegratedDivergence - expectedIntegratedDivergence) ** 2;
    exactQuadratureErrorSquared += (exactQuadratureIntegratedDivergence - expectedIntegratedDivergence) ** 2;
    divergenceReferenceSquared += expectedIntegratedDivergence ** 2;
  }
  if (!(divergenceReferenceSquared > 0)) {
    throw new Error('Cell viscous-divergence diagnostic produced no interior comparison cells.');
  }
  const productionCellViscousDivergenceRelativeL2Error = Math.sqrt(
    productionDivergenceErrorSquared / divergenceReferenceSquared,
  );
  // Reassemble the same manufactured state with the existing two- and
  // three-ring diagnostic stencils. This tests whether wider LS support
  // improves the actual finite-volume viscous divergence, not just pointwise
  // gradient error. The transient duct benchmark separately exercises the
  // configurable two-ring production path against the fully evolved flow.
  const expandedDivergenceErrors = [0, 1].map(variantIndex => {
    const ringGradients = stencils.map((stencil, cellIndex) =>
      reconstructPrimitiveGradients3D(
        stencil.centerM, states[cellIndex], expandedSamples[cellIndex][variantIndex].samples,
      )
    );
    const assembled = assembleTetraViscousFaceFluxes3D(
      topology, states, ringGradients,
      { dynamicViscosityPaS: viscosityPaS, thermalConductivityWPerMK: 0 },
      { wallBoundaryNames: ['wall'], cellCentersM: stencils.map(stencil => stencil.centerM),
        zeroGradientBoundaryNames: ['inlet', 'outlet'], thermalBoundary: { mode: 'adiabatic' } },
    );
    let errorSquared = 0;
    for (let cellIndex = 0; cellIndex < mesh.tetrahedra.length; cellIndex++) {
      const center = stencils[cellIndex].centerM;
      if (center[0] < 0.1 * lengthM || center[0] > 0.9 * lengthM) continue;
      const expected = -(pressureDropPa / lengthM) * mesh.tetrahedra[cellIndex].volumeM3;
      const actual = -assembled.cellResiduals[cellIndex][1];
      errorSquared += (actual - expected) ** 2;
    }
    return Math.sqrt(errorSquared / divergenceReferenceSquared);
  });
  const twoRingCellViscousDivergenceRelativeL2Error = expandedDivergenceErrors[0];
  const threeRingCellViscousDivergenceRelativeL2Error = expandedDivergenceErrors[1];
  const exactFaceQuadratureDivergenceRelativeL2Error = Math.sqrt(
    exactQuadratureErrorSquared / divergenceReferenceSquared,
  );
  const groupError = (values: number[]) => {
    let squared = 0;
    for (let index = 0; index < values.length; index++) {
      const center = stencils[index].centerM;
      if (center[0] < 0.1 * lengthM || center[0] > 0.9 * lengthM) continue;
      squared += values[index] ** 2;
    }
    return Math.sqrt(squared / divergenceReferenceSquared);
  };
  const wallFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.wall);
  const interiorFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.interior);
  const axialFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.axial);
  const crossSectionFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.crossSection);
  const inletOutletFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.inletOutlet);
  const wallYFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.wallY);
  const wallZFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.wallZ);
  const crossSectionYFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.crossSectionY);
  const crossSectionZFaceViscousDivergenceErrorRelativeL2 = groupError(faceErrorByGroup.crossSectionZ);
  const productionPowerIndex = powers.indexOf(2);
  return {
    cellsPerAxis,
    tetrahedra: mesh.tetrahedra.length,
    relativeL2Error: relativeErrors[productionPowerIndex][0],
    twoRingRelativeL2Error: relativeErrors[productionPowerIndex][1],
    twoRingQuadraticRelativeL2Error: twoRingQuadraticRankDeficientCellCount === 0
      ? Math.sqrt(quadraticErrorSquared.error / quadraticErrorSquared.reference)
      : Number.POSITIVE_INFINITY,
    twoRingQuadraticRankDeficientCellCount,
    threeRingRelativeL2Error: relativeErrors[productionPowerIndex][2],
    maximumAbsoluteErrorPerS: maximumAbsoluteErrorPerS[productionPowerIndex][0],
    wallNormalGradientRelativeL2Error: Math.sqrt(
      wallNormalErrorSquared.error / wallNormalErrorSquared.reference,
    ),
    reconstructedWallNormalGradientRelativeL2Error: Math.sqrt(
      reconstructedWallNormalErrorSquared.error / reconstructedWallNormalErrorSquared.reference,
    ),
    maximumWallNormalGradientErrorPerS,
    maximumReconstructedWallNormalGradientErrorPerS,
    interiorFaceViscousFluxRelativeL2Error,
    weightedInteriorFaceViscousFluxRelativeL2Error,
    minimumInteriorFaceDistanceRatio,
    maximumInteriorFaceDistanceRatio,
    correctedInteriorFaceViscousFluxRelativeL2Error,
    maximumInteriorFaceViscousFluxErrorPa,
    productionCellViscousDivergenceRelativeL2Error,
    twoRingCellViscousDivergenceRelativeL2Error,
    threeRingCellViscousDivergenceRelativeL2Error,
    exactFaceQuadratureDivergenceRelativeL2Error,
    productionWallViscousTractionRelativeL2Error,
    productionAxialFaceViscousTractionRmsPa,
    maximumProductionAxialFaceViscousTractionPa,
    wallFaceViscousDivergenceErrorRelativeL2,
    interiorFaceViscousDivergenceErrorRelativeL2,
    axialFaceViscousDivergenceErrorRelativeL2,
    crossSectionFaceViscousDivergenceErrorRelativeL2,
    inletOutletFaceViscousDivergenceErrorRelativeL2,
    wallYFaceViscousDivergenceErrorRelativeL2,
    wallZFaceViscousDivergenceErrorRelativeL2,
    crossSectionYFaceViscousDivergenceErrorRelativeL2,
    crossSectionZFaceViscousDivergenceErrorRelativeL2,
    wallYFaceTractionRelativeL2Error: directionalTractionError(directionalTraction.wallY),
    wallZFaceTractionRelativeL2Error: directionalTractionError(directionalTraction.wallZ),
    interiorYFaceTractionRelativeL2Error: directionalTractionError(directionalTraction.interiorY),
    interiorZFaceTractionRelativeL2Error: directionalTractionError(directionalTraction.interiorZ),
    interiorStencilSampleCountMin: Math.min(...interiorSampleCounts),
    interiorStencilSampleCountMean: interiorSampleCounts.reduce((sum, value) => sum + value, 0) / interiorSampleCounts.length,
    interiorStencilSampleCountMax: Math.max(...interiorSampleCounts),
    twoRingInteriorStencilSampleCountMin: Math.min(...twoRingInteriorSampleCounts),
    twoRingInteriorStencilSampleCountMean: twoRingInteriorSampleCounts.reduce((sum, value) => sum + value, 0) / twoRingInteriorSampleCounts.length,
    twoRingInteriorStencilSampleCountMax: Math.max(...twoRingInteriorSampleCounts),
    twoRingInteriorStencilConditionNumberMax,
    interiorStencilConditionNumberMax,
    wallAdjacentStencilCount: wallAdjacentInteriorStencils.length,
    wallAdjacentStencilSampleCountMean,
    wallAdjacentStencilConditionNumberMax,
    nonWallInteriorStencilSampleCountMean,
    nonWallInteriorStencilConditionNumberMax,
    weightingRelativeL2Errors: powers.map((distanceWeightPower, index) => ({
      distanceWeightPower,
      oneRing: relativeErrors[index][0],
      twoRing: relativeErrors[index][1],
      threeRing: relativeErrors[index][2],
    })),
  };
}

export type DuctBenchmarkProgress = {
  phase: string;
  timeS: number;
  finalTimeS: number;
  steps: number;
  maximumSteps: number;
};

/**
 * Pressure-driven, laminar rectangular-duct calculation on actual tetrahedra.
 * Inlet/outlet pressure states drive the transient solver; pressure drop is
 * recovered from the computed cell-pressure field, while flow rate and wall
 * shear are taken from solver diagnostics and compared with the analytical
 * fully-developed rectangular-duct reference. This is a coarse experimental
 * benchmark, not a production CFD certification.
 */
export function validateTetraRectangularDuctPressureDrop3D(
  onProgress?: (progress: DuctBenchmarkProgress) => void,
  onSolverCheckpoint?: (stageId: string, checkpoint: TransientTetraEulerCheckpoint) => void,
  resume?: { stageId: string; checkpoint: TransientTetraEulerCheckpoint },
): {
  passed: boolean;
  meshRuns: {
    cellsPerAxis: number; tetrahedra: number; timeS: number; steps: number;
    connectedComponents: number; minimumCellQuality: number;
    computedPressureDropPa: number; referencePressureDropPa: number; velocityProfileRelativeL2Error: number; viscousGradientRelativeL2Error: number; analyticalStencilGradientRelativeL2Error: number;
    volumetricFlowM3PerS: number; timeAveragedVolumetricFlowM3PerS: number; interiorBulkFlowM3PerS: number; interiorToFinalOutletFlowRatio: number; centroidSampledReferenceFlowM3PerS: number; interiorToSampledReferenceFlowRatio: number; expectedVolumetricFlowM3PerS: number; flowRateRelativeError: number; finalToMeanFlowRatio: number; sampledOutletFlowM3PerS: { timeMs: number; flowM3PerS: number }[]; wallShearPa: number; referenceMeanWallShearPa: number;
    pressureDropRelativeError: number; wallShearRelativeError: number;
    massBalanceRelativeError: number;
  }[];
  timeStepRuns: { cfl: number; steps: number; pressureDropPa: number; wallShearPa: number; volumetricFlowM3PerS: number; combinedRelativeDifference: number; stateRelativeDifference: number; transientStateChange: number }[];
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const lengthM = 0.05, widthM = 0.02, heightM = 0.01;
  const viscosityPaS = 1.0, temperatureK = 293.15;
  const inletPressurePa = 101375, outletPressurePa = 101275;
  const imposedPressureDropPa = inletPressurePa - outletPressurePa;
  const gamma = 1.4, gasConstant = 287.05;
  // Extend the physical transient well beyond the prior 0.5 ms run so the
  // pressure-driven start-up has more time to approach its developed regime.
  const simulationDurationS = 0.002;
  // Include a substantially finer 12×6×6 mesh to test whether the apparent
  // excess flow on the 8×4×4 mesh is a spatial-resolution error.
  const meshRuns = [2,4,6].map(cellsPerAxis => {
    const mesh = makeDuctMesh(cellsPerAxis);
    const topology = buildGmshFiniteVolumeTopology(mesh);
    const initialPressure = 0.5 * (inletPressurePa + outletPressurePa);
    const initialDensity = initialPressure / (gasConstant * temperatureK);
    const initial = mesh.tetrahedra.map((): EulerPrimitive3D => ({
      densityKgM3: initialDensity, pressurePa: initialPressure, velocityMps: [0,0,0],
    }));
    const sampledOutletFlowM3PerS: { timeMs: number; flowM3PerS: number }[] = [];
    const flowFromSample = (sampleStates: EulerPrimitive3D[]) => Math.abs(topology.faces.reduce((sum, face) => {
      if (face.neighborCell !== null || face.boundaryName !== 'outlet') return sum;
      const left = sampleStates[face.ownerCell];
      const right = subsonicPressureBoundaryState3D(left, face.outwardNormal, outletPressurePa, gamma);
      const massFlow = physicalNormalFlux3D(right, face.outwardNormal, gamma)[0] * face.areaM2;
      return sum + massFlow / right.densityKgM3;
    }, 0));
    const sampleTimesS = [0.0005, 0.001, 0.0015, simulationDurationS];
    const result = solveTransientTetraEuler(mesh, topology, initial, {
      finalTimeS: simulationDurationS, cfl: 0.18, viscousCfl: 0.18, gamma, maximumSteps: 200000,
      sampleTimesS,
      onStateSample: sample => sampledOutletFlowM3PerS.push({
        timeMs: sample.timeS * 1000,
        flowM3PerS: flowFromSample(sample.cellStates),
      }),
      onProgress: progress => onProgress?.({ ...progress, phase: `Mesh ${cellsPerAxis * 2}×${cellsPerAxis}×${cellsPerAxis} blocks` }),
      checkpointEverySteps: 1000,
      onCheckpoint: checkpoint => onSolverCheckpoint?.(`mesh-${cellsPerAxis}`, checkpoint),
      resumeFrom: resume?.stageId === `mesh-${cellsPerAxis}` ? resume.checkpoint : undefined,
      boundaryModes: { inlet: 'transmissive', outlet: 'transmissive', wall: 'slip-wall' },
      boundaryPressuresPa: { inlet: inletPressurePa, outlet: outletPressurePa },
      viscousTransport: { dynamicViscosityPaS: viscosityPaS, thermalConductivityWPerMK: 0 },
      viscousWallOptions: {
        neighborRings: 2,
        wallBoundaryNames: ['wall'],
        zeroGradientBoundaryNames: ['inlet','outlet'],
        thermalBoundary: { mode: 'adiabatic' },
      },
    });
    const computedPressureDropPa = fitPressureDropPa(mesh, result.cellStates, lengthM);
    if (!Number.isFinite(computedPressureDropPa) || computedPressureDropPa <= 0) {
      const pressures = result.cellStates.map(state => state.pressurePa);
      const finitePressures = pressures.filter(Number.isFinite);
      const minimumPressurePa = finitePressures.length ? Math.min(...finitePressures) : Number.NaN;
      const maximumPressurePa = finitePressures.length ? Math.max(...finitePressures) : Number.NaN;
      throw new Error(
        `Mesh ${cellsPerAxis * 2}×${cellsPerAxis}×${cellsPerAxis} completed, but its fitted axial pressure drop is not positive and finite: ` +
        `fit=${computedPressureDropPa} Pa; finite cell-pressure range=${minimumPressurePa}–${maximumPressurePa} Pa; ` +
        `non-finite pressure cells=${pressures.length - finitePressures.length}.`,
      );
    }
    // Compare the computed axial cell-centred velocity profile with the
    // independent fully-developed rectangular-duct solution at the fitted
    // numerical pressure drop. Exclude the first and last 10% of duct length
    // so the metric focuses on cross-sectional profile shape rather than
    // local pressure-boundary effects.
    const profileReference = {
      lengthM, widthM, heightM, dynamicViscosityPaS: viscosityPaS,
      volumetricFlowM3PerS: 1,
    };
    const allProfileCells = mesh.tetrahedra.map((cell, index) => {
      const points = cell.nodeIds.map(id => mesh.nodes[id - 1]);
      const x = points.reduce((sum, point) => sum + point.x, 0) / 4;
      const y = points.reduce((sum, point) => sum + point.y, 0) / 4;
      const z = points.reduce((sum, point) => sum + point.z, 0) / 4;
      const exact = evaluateRectangularDuctVelocityMps(y, z, profileReference, computedPressureDropPa);
      return { x, volume: cell.volumeM3, numerical: result.cellStates[index].velocityMps[0], exact };
    });
    const profileCells = allProfileCells.filter(cell => cell.x >= 0.1 * lengthM && cell.x <= 0.9 * lengthM);
    // Integrate the exact analytical profile at the same tetrahedron centroids
    // and with the same cell volumes used by the finite-volume solution. This
    // isolates mesh-centroid quadrature bias from a genuine numerical-flow error.
    const centroidSampledReferenceFlowM3PerS = allProfileCells.reduce(
      (sum, cell) => sum + cell.volume * cell.exact, 0,
    ) / lengthM;
    const profileErrorNumerator = profileCells.reduce((sum, cell) =>
      sum + cell.volume * (cell.numerical - cell.exact) ** 2, 0);
    const profileErrorDenominator = profileCells.reduce((sum, cell) =>
      sum + cell.volume * cell.exact ** 2, 0);
    const velocityProfileRelativeL2Error = Math.sqrt(
      profileErrorNumerator / Math.max(profileErrorDenominator, 1e-30)
    );
    // Independently inspect the velocity gradients that feed Newtonian stress.
    // Reconstruct them from the final numerical cell states using the exact
    // same tetrahedral face-neighbor and reflected wall/open-boundary stencils
    // used by the transient viscous operator, then compare against derivatives
    // of the analytical fully-developed profile at the same cell centroids.
    const gradientStencils = buildTetraWallGradientStencils3D(mesh, topology, result.cellStates, {
      neighborRings: 2,
      wallBoundaryNames: ['wall'],
      zeroGradientBoundaryNames: ['inlet', 'outlet'],
      thermalBoundary: { mode: 'adiabatic' },
    });
    const gradientErrorTerms = profileCells.map(cell => {
      const index = allProfileCells.indexOf(cell);
      const center = gradientStencils[index].centerM;
      const h = Math.min(heightM, widthM) * 1e-4;
      const exactY = evaluateRectangularDuctVelocityDerivativePerM(
        center[1], center[2], 'y', profileReference, computedPressureDropPa, h,
      );
      const exactZ = evaluateRectangularDuctVelocityDerivativePerM(
        center[1], center[2], 'z', profileReference, computedPressureDropPa, h,
      );
      const reconstructed = reconstructPrimitiveGradients3D(
        gradientStencils[index].centerM, result.cellStates[index], gradientStencils[index].samples,
      ).velocityGradientPerS[0];
      return {
        volume: cell.volume,
        errorSquared: (reconstructed[1] - exactY) ** 2 + (reconstructed[2] - exactZ) ** 2,
        referenceSquared: exactY ** 2 + exactZ ** 2,
      };
    });
    const viscousGradientRelativeL2Error = Math.sqrt(
      gradientErrorTerms.reduce((sum, term) => sum + term.volume * term.errorSquared, 0) /
      Math.max(gradientErrorTerms.reduce((sum, term) => sum + term.volume * term.referenceSquared, 0), 1e-30)
    );
    // Separate mesh/stencil error from errors in the evolved flow field. Feed
    // the exact analytical duct profile through the same least-squares and
    // reflected-wall reconstruction, then compare its recovered gradients
    // with analytical derivatives at the same tetrahedron centroids.
    const analyticalStates = mesh.tetrahedra.map(cell => {
      const points = cell.nodeIds.map(id => mesh.nodes[id - 1]);
      const y = points.reduce((sum, point) => sum + point.y, 0) / 4;
      const z = points.reduce((sum, point) => sum + point.z, 0) / 4;
      return {
        densityKgM3: initialDensity,
        pressurePa: initialPressure,
        velocityMps: [evaluateRectangularDuctVelocityMps(y, z, profileReference, computedPressureDropPa), 0, 0] as [number, number, number],
      };
    });
    const analyticalStencils = buildTetraWallGradientStencils3D(mesh, topology, analyticalStates, {
      neighborRings: 2,
      wallBoundaryNames: ['wall'],
      zeroGradientBoundaryNames: ['inlet', 'outlet'],
      thermalBoundary: { mode: 'adiabatic' },
    });
    const analyticalGradientErrorTerms = profileCells.map(cell => {
      const index = allProfileCells.indexOf(cell);
      const center = analyticalStencils[index].centerM;
      const h = Math.min(heightM, widthM) * 1e-4;
      const exactY = evaluateRectangularDuctVelocityDerivativePerM(
        center[1], center[2], 'y', profileReference, computedPressureDropPa, h,
      );
      const exactZ = evaluateRectangularDuctVelocityDerivativePerM(
        center[1], center[2], 'z', profileReference, computedPressureDropPa, h,
      );
      const reconstructed = reconstructPrimitiveGradients3D(
        analyticalStencils[index].centerM, analyticalStates[index], analyticalStencils[index].samples,
      ).velocityGradientPerS[0];
      return {
        volume: cell.volume,
        errorSquared: (reconstructed[1] - exactY) ** 2 + (reconstructed[2] - exactZ) ** 2,
        referenceSquared: exactY ** 2 + exactZ ** 2,
      };
    });
    const analyticalStencilGradientRelativeL2Error = Math.sqrt(
      analyticalGradientErrorTerms.reduce((sum, term) => sum + term.volume * term.errorSquared, 0) /
      Math.max(analyticalGradientErrorTerms.reduce((sum, term) => sum + term.volume * term.referenceSquared, 0), 1e-30)
    );
    // Use the solver's time-integrated boundary volume flux directly. Dividing
    // integrated mass by a fixed reference density is not equivalent when the
    // characteristic outlet state varies during the transient.
    const timeAveragedVolumetricFlowM3PerS = Math.abs(
      (result.boundaryVolumeFluxM3.outlet ?? 0) / result.timeS
    );
    const volumetricFlowM3PerS = flowFromSample(result.cellStates);
    // Independent bulk-flow estimate from the volume integral of cell-centred
    // axial velocity: Q_bulk = (1/L) * integral_V(u_x dV). This is not the
    // boundary numerical flux, so disagreement helps isolate outlet-flux
    // reconstruction from an interior velocity-profile/viscous-operator error.
    const interiorBulkFlowM3PerS = mesh.tetrahedra.reduce(
      (sum, cell, index) => sum + result.cellStates[index].velocityMps[0] * cell.volumeM3,
      0,
    ) / lengthM;
    const interiorToFinalOutletFlowRatio = volumetricFlowM3PerS > 0
      ? interiorBulkFlowM3PerS / volumetricFlowM3PerS : Number.POSITIVE_INFINITY;
    const interiorToSampledReferenceFlowRatio = centroidSampledReferenceFlowM3PerS > 0
      ? interiorBulkFlowM3PerS / centroidSampledReferenceFlowM3PerS : Number.POSITIVE_INFINITY;
    const finalToMeanFlowRatio = timeAveragedVolumetricFlowM3PerS > 0
      ? volumetricFlowM3PerS / timeAveragedVolumetricFlowM3PerS : Number.POSITIVE_INFINITY;
    const finalSample = sampledOutletFlowM3PerS[sampledOutletFlowM3PerS.length - 1];
    const sampleFlowConsistencyRelativeError = finalSample
      ? Math.abs(finalSample.flowM3PerS - volumetricFlowM3PerS) / Math.max(volumetricFlowM3PerS, 1e-30)
      : Number.POSITIVE_INFINITY;
    if (!(volumetricFlowM3PerS > 0) || !Number.isFinite(volumetricFlowM3PerS)) {
      throw new Error('Pressure-driven tetrahedral duct produced no finite positive outlet flow.');
    }
    // Evaluate the independent analytical resistance at unit flow, then invert
    // it using the imposed pressure difference. Do not feed the computed flow
    // back into the reference and compare two pressure drops derived from it:
    // that would make the pressure-drop agreement check circular.
    const unitFlowResistance = calculateRectangularDuctPressureDrop({
      lengthM, widthM, heightM, dynamicViscosityPaS: viscosityPaS, volumetricFlowM3PerS: 1,
    });
    const expectedVolumetricFlowM3PerS = imposedPressureDropPa / unitFlowResistance.pressureDropPa;
    const flowRateRelativeError = Math.abs(timeAveragedVolumetricFlowM3PerS - expectedVolumetricFlowM3PerS) /
      expectedVolumetricFlowM3PerS;
    const wallShearPa = result.boundaryWallShearPa?.wall?.areaWeightedMeanPa ?? Number.NaN;
    const referenceMeanWallShearPa = imposedPressureDropPa * widthM * heightM /
      (2 * (widthM + heightM) * lengthM);
    const pressureDropRelativeError = Math.abs(computedPressureDropPa - imposedPressureDropPa) / imposedPressureDropPa;
    const wallShearRelativeError = Math.abs(wallShearPa - referenceMeanWallShearPa) / referenceMeanWallShearPa;
    const massBalanceRelativeError = Math.abs(result.massBalanceErrorKg) / Math.max(result.initialMassKg, 1e-30);
    return {
      cellsPerAxis, tetrahedra: mesh.tetrahedra.length, timeS: result.timeS, steps: result.steps,
      connectedComponents: mesh.connectedComponents, minimumCellQuality: mesh.minimumCellQuality,
      computedPressureDropPa, referencePressureDropPa: imposedPressureDropPa, velocityProfileRelativeL2Error, viscousGradientRelativeL2Error, analyticalStencilGradientRelativeL2Error,
      volumetricFlowM3PerS, timeAveragedVolumetricFlowM3PerS, interiorBulkFlowM3PerS, interiorToFinalOutletFlowRatio, centroidSampledReferenceFlowM3PerS, interiorToSampledReferenceFlowRatio, expectedVolumetricFlowM3PerS, flowRateRelativeError,
      finalToMeanFlowRatio, sampledOutletFlowM3PerS, sampleFlowConsistencyRelativeError, wallShearPa, referenceMeanWallShearPa,
      pressureDropRelativeError, wallShearRelativeError, massBalanceRelativeError,
    };
  });
  const finest = meshRuns[meshRuns.length-1];
  // Hold the coarsest mesh and physical end time fixed while refining both
  // acoustic and viscous CFL controls. Compare independent solver outputs,
  // not merely the step counts, against the finest-step result.
  const timeStepCfls = [0.18, 0.09, 0.045, 0.0225];
  const timeStepMesh = makeDuctMesh(2);
  const timeStepTopology = buildGmshFiniteVolumeTopology(timeStepMesh);
  const timeStepInitial = timeStepMesh.tetrahedra.map((): EulerPrimitive3D => ({
    densityKgM3: (0.5 * (inletPressurePa + outletPressurePa)) / (gasConstant * temperatureK),
    pressurePa: 0.5 * (inletPressurePa + outletPressurePa), velocityMps: [0,0,0],
  }));
  const timeStepStateRuns: EulerPrimitive3D[][] = [];
  const timeStepRuns = timeStepCfls.map(cfl => {
    const result = solveTransientTetraEuler(timeStepMesh, timeStepTopology, timeStepInitial, {
      finalTimeS: simulationDurationS, cfl, viscousCfl: cfl, gamma, maximumSteps: 200000,
      onProgress: progress => onProgress?.({ ...progress, phase: `Time-step refinement · CFL ${cfl}` }),
      checkpointEverySteps: 1000,
      onCheckpoint: checkpoint => onSolverCheckpoint?.(`timestep-${cfl}`, checkpoint),
      resumeFrom: resume?.stageId === `timestep-${cfl}` ? resume.checkpoint : undefined,
      boundaryModes: { inlet: 'transmissive', outlet: 'transmissive', wall: 'slip-wall' },
      boundaryPressuresPa: { inlet: inletPressurePa, outlet: outletPressurePa },
      viscousTransport: { dynamicViscosityPaS: viscosityPaS, thermalConductivityWPerMK: 0 },
      viscousWallOptions: {
        neighborRings: 2,
        wallBoundaryNames: ['wall'], zeroGradientBoundaryNames: ['inlet','outlet'],
        thermalBoundary: { mode: 'adiabatic' },
      },
    });
    const pressureDropPa = fitPressureDropPa(timeStepMesh, result.cellStates, lengthM);
    const wallShearPa = result.boundaryWallShearPa?.wall?.areaWeightedMeanPa ?? Number.NaN;
    const finalVolumeFlow = timeStepTopology.faces.reduce((sum, face) => {
      if (face.neighborCell !== null || face.boundaryName !== 'outlet') return sum;
      const left = result.cellStates[face.ownerCell];
      const right = subsonicPressureBoundaryState3D(left, face.outwardNormal, outletPressurePa, gamma);
      const massFlow = physicalNormalFlux3D(right, face.outwardNormal, gamma)[0] * face.areaM2;
      return sum + massFlow / right.densityKgM3;
    }, 0);
    const initialDensity = timeStepInitial[0].densityKgM3;
    const initialPressure = timeStepInitial[0].pressurePa;
    const soundSpeed = Math.sqrt(gamma * initialPressure / initialDensity);
    const transientStateChange = Math.sqrt(result.cellStates.reduce((sum, state, cell) => {
      const initial = timeStepInitial[cell];
      const terms = [
        (state.densityKgM3 - initial.densityKgM3) / initialDensity,
        (state.pressurePa - initial.pressurePa) / initialPressure,
        ...state.velocityMps.map(value => value / soundSpeed),
      ];
      return sum + terms.reduce((total, value) => total + value * value, 0);
    }, 0) / (result.cellStates.length * 5));
    timeStepStateRuns.push(result.cellStates);
    return {
      cfl, steps: result.steps, pressureDropPa, wallShearPa,
      volumetricFlowM3PerS: Math.abs(finalVolumeFlow),
      combinedRelativeDifference: 0, stateRelativeDifference: 0, transientStateChange,
    };
  });
  const fineTimeStep = timeStepRuns[timeStepRuns.length - 1];
  const fineDensityScale = timeStepInitial[0].densityKgM3;
  const finePressureScale = timeStepInitial[0].pressurePa;
  const fineSoundSpeed = Math.sqrt(gamma * finePressureScale / fineDensityScale);
  const fineStates = timeStepStateRuns[timeStepStateRuns.length - 1];
  const stateDifference = (states: EulerPrimitive3D[]) => Math.sqrt(states.reduce((sum, state, cell) => {
    const reference = fineStates[cell];
    const terms = [
      (state.densityKgM3 - reference.densityKgM3) / fineDensityScale,
      (state.pressurePa - reference.pressurePa) / finePressureScale,
      ...state.velocityMps.map((value, axis) => (value - reference.velocityMps[axis]) / fineSoundSpeed),
    ];
    return sum + terms.reduce((total, value) => total + value * value, 0);
  }, 0) / (states.length * 5));
  for (let index = 0; index < timeStepRuns.length; index++) {
    const run = timeStepRuns[index];
    run.stateRelativeDifference = stateDifference(timeStepStateRuns[index]);
    run.combinedRelativeDifference = Math.max(
      Math.abs(run.pressureDropPa - fineTimeStep.pressureDropPa) / Math.max(Math.abs(fineTimeStep.pressureDropPa), 1e-30),
      Math.abs(run.wallShearPa - fineTimeStep.wallShearPa) / Math.max(Math.abs(fineTimeStep.wallShearPa), 1e-30),
      Math.abs(run.volumetricFlowM3PerS - fineTimeStep.volumetricFlowM3PerS) / Math.max(Math.abs(fineTimeStep.volumetricFlowM3PerS), 1e-30),
    );
  }
  const maximumTimeStepDifference = Math.max(...timeStepRuns.map(run => run.combinedRelativeDifference));
  const maximumStateDifference = Math.max(...timeStepRuns.map(run => run.stateRelativeDifference));
  const minimumTransientStateChange = Math.min(...timeStepRuns.map(run => run.transientStateChange));
  const timeStepCountsIncrease = timeStepRuns.slice(1).every((run, index) => run.steps > timeStepRuns[index].steps);
  const meshErrorsDecrease = meshRuns.slice(1).every((run, index) =>
    run.pressureDropRelativeError < meshRuns[index].pressureDropRelativeError
  );
  const meshShearErrorsDecrease = meshRuns.slice(1).every((run, index) =>
    run.wallShearRelativeError < meshRuns[index].wallShearRelativeError
  );
  const smoothViscousGradient = validateViscousGradientSmoothExtrema3D();
  const checks = [
    ...smoothViscousGradient.checks,
    { name: 'Pressure-driven 3D tetrahedral solver produces finite positive flow and pressure drop on every mesh', passed: meshRuns.every(run => run.volumetricFlowM3PerS > 0 && run.computedPressureDropPa > 0 && Number.isFinite(run.computedPressureDropPa)), value: meshRuns.reduce((sum,run)=>sum+run.volumetricFlowM3PerS,0), limit: 0 },
    { name: 'Every benchmark mesh is one connected region with finite non-degenerate tetrahedron quality', passed: meshRuns.every(run => run.connectedComponents === 1 && Number.isFinite(run.minimumCellQuality) && run.minimumCellQuality > 0.05 && run.minimumCellQuality <= 1), value: Math.min(...meshRuns.map(run => run.minimumCellQuality)), limit: 0.05 },
    { name: 'Computed axial pressure drop agrees with the independently imposed pressure difference', passed: finest.pressureDropRelativeError < 0.35, value: finest.pressureDropRelativeError, limit: 0.35 },
    { name: 'Time-averaged flow agrees with the independently inverted analytical rectangular-duct resistance', passed: finest.flowRateRelativeError < 0.35, value: finest.flowRateRelativeError, limit: 0.35 },
    { name: 'Area-averaged 3D wall shear agrees with pressure-force momentum balance', passed: finest.wallShearRelativeError < 0.35, value: finest.wallShearRelativeError, limit: 0.35 },
    { name: 'Global mass balance remains small during the transient', passed: meshRuns.every(run => run.massBalanceRelativeError < 0.02), value: Math.max(...meshRuns.map(run=>run.massBalanceRelativeError)), limit: 0.02 },
    { name: 'Pressure-drop error decreases at every mesh-refinement level', passed: meshErrorsDecrease, value: finest.pressureDropRelativeError, limit: meshRuns[0].pressureDropRelativeError },
    { name: 'Wall-shear error decreases at every mesh-refinement level', passed: meshShearErrorsDecrease, value: finest.wallShearRelativeError, limit: meshRuns[0].wallShearRelativeError },
    { name: 'Fixed-mesh time-step refinement remains within 0.5% of the finest-step result', passed: timeStepCountsIncrease && maximumTimeStepDifference <= 0.005, value: maximumTimeStepDifference, limit: 0.005 },
    { name: 'Full tetrahedral state converges within 0.5% of the finest time step', passed: maximumStateDifference <= 0.005, value: maximumStateDifference, limit: 0.005 },
    { name: 'Time-step study captures a non-trivial transient from the initial state', passed: minimumTransientStateChange > 1e-10, value: minimumTransientStateChange, limit: 1e-10 },
    { name: 'Outlet-flow history includes all four exact sample times and agrees with the final-state flux', passed: meshRuns.every(run => run.sampledOutletFlowM3PerS.length === 4 && run.sampleFlowConsistencyRelativeError <= 1e-8), value: Math.max(...meshRuns.map(run => run.sampleFlowConsistencyRelativeError)), limit: 1e-8 },
  ];
  return { passed: checks.every(check=>check.passed), meshRuns, timeStepRuns, checks };
}
