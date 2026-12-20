import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshFiniteVolumeTopology } from './gmshFluidMesh';
import { solveTetraImplicitMomentumDiffusion3D } from './tetraMomentumDiffusion3D';
import { projectTetraFaceFluxes3D } from './tetraPressureCorrection3D';
import { reconstructTetraCellScalarGradientsGreenGauss3D } from './tetraScalarGradient3D';
import { reconstructTetraCellVelocities3D } from './tetraVelocityReconstruction3D';
import type { PcgOptions3D } from './sparseLinearSolver3D';

export type TetraPressureVelocityCouplingOptions3D = {
  densityKgM3: number;
  dynamicViscosityPaS: number;
  timeStepS: number;
  initialVelocityMps: [number, number, number][];
  initialCellPressurePa: number[];
  /** Static pressure values on named pressure boundaries; other boundaries use zero normal gradient. */
  pressureBoundaryValuesPa: Record<string, number>;
  /** Pressure-correction Dirichlet boundaries, normally inlet/outlet. */
  fixedCorrectionNames: string[];
  /** Stationary or tangentially moving no-slip walls; normal wall velocity must be zero. */
  wallVelocityByBoundaryNameMps: Record<string, [number, number, number]>;
  /** Prescribed velocity on open boundary inflow faces. */
  inletVelocityByBoundaryNameMps: Record<string, [number, number, number]>;
  maximumIterations?: number;
  velocityRelativeTolerance?: number;
  continuityAbsoluteToleranceM3PerS?: number;
  maximumNonOrthogonality?: number;
};

export type TetraPressureVelocityCouplingResult3D = {
  converged: boolean;
  iterations: number;
  velocityMps: [number, number, number][];
  cellPressurePa: number[];
  faceVolumeFluxM3PerS: Float64Array;
  maximumRelativeVelocityChange: number;
  maximumAbsoluteContinuityResidualM3PerS: number;
  maximumPressureCorrectionPa: number;
  pressureCorrectionSolves: number;
};

/**
 * One transient incompressible fractional-step pressure/velocity solve on a
 * fixed tetrahedral mesh. Each pseudo/physical time step performs a momentum
 * predictor, constructs one shared predicted face flux, applies conservative
 * pressure correction, reconstructs cell velocity from corrected flux, and
 * updates cell pressure. This is not a converged steady SIMPLE solver: callers
 * must advance physical time or establish a separate steady convergence study.
 */
export function solveTetraPressureVelocityCoupling3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  options: TetraPressureVelocityCouplingOptions3D,
  pcgOptions: PcgOptions3D = {},
): TetraPressureVelocityCouplingResult3D {
  const count = mesh.tetrahedra.length;
  const maximumIterations = options.maximumIterations ?? 1;
  const velocityTolerance = options.velocityRelativeTolerance ?? 1e-7;
  const continuityTolerance = options.continuityAbsoluteToleranceM3PerS ?? 1e-12;
  const maximumNonOrthogonality = options.maximumNonOrthogonality ?? 0.15;
  if (!count || !Number.isFinite(options.densityKgM3) || options.densityKgM3 <= 0 ||
      !Number.isFinite(options.dynamicViscosityPaS) || options.dynamicViscosityPaS < 0 ||
      !Number.isFinite(options.timeStepS) || options.timeStepS <= 0 ||
      options.initialVelocityMps.length !== count ||
      options.initialVelocityMps.some(value => !Array.isArray(value) || value.length !== 3 || !value.every(Number.isFinite)) ||
      options.initialCellPressurePa.length !== count ||
      !options.initialCellPressurePa.every(Number.isFinite) ||
      !Array.isArray(options.fixedCorrectionNames) ||
      !Number.isInteger(maximumIterations) || maximumIterations < 1 || maximumIterations > 10000 ||
      !Number.isFinite(velocityTolerance) || velocityTolerance <= 0 ||
      !Number.isFinite(continuityTolerance) || continuityTolerance < 0 ||
      !Number.isFinite(maximumNonOrthogonality) || maximumNonOrthogonality < 0 || maximumNonOrthogonality >= 1) {
    throw new RangeError('Pressure/velocity coupling requires positive density and time step, non-negative viscosity, complete finite initial fields, and valid iteration tolerances.');
  }
  const boundaryNames = new Set(topology.faces
    .filter(face => face.neighborCell === null)
    .map(face => face.boundaryName ?? ''));
  if (boundaryNames.has('') || !options.pressureBoundaryValuesPa ||
      options.fixedCorrectionNames.some(name => typeof name !== 'string' || !name) ||
      new Set(options.fixedCorrectionNames).size !== options.fixedCorrectionNames.length ||
      Object.keys(options.pressureBoundaryValuesPa).some(name =>
        !options.fixedCorrectionNames.includes(name) || !Number.isFinite(options.pressureBoundaryValuesPa[name])) ||
      options.fixedCorrectionNames.some(name =>
        !Object.prototype.hasOwnProperty.call(options.pressureBoundaryValuesPa, name) ||
        !Number.isFinite(options.pressureBoundaryValuesPa[name]) || !boundaryNames.has(name))) {
    throw new RangeError('Fixed pressure-correction boundaries must be unique, present on the mesh, and have matching finite prescribed static pressures.');
  }
  const wall = options.wallVelocityByBoundaryNameMps;
  if (!wall || Object.keys(wall).some(name => !boundaryNames.has(name))) {
    throw new RangeError('Every prescribed wall velocity must refer to a named boundary present on the mesh.');
  }
  const inletVelocities = options.inletVelocityByBoundaryNameMps;
  if (!inletVelocities || Object.keys(inletVelocities).some(name =>
      !boundaryNames.has(name) || !Array.isArray(inletVelocities[name]) ||
      inletVelocities[name].length !== 3 || !inletVelocities[name].every(Number.isFinite))) {
    throw new RangeError('Every prescribed inlet velocity must be a finite 3-vector on a named mesh boundary.');
  }
  const pressureNames = new Set(options.fixedCorrectionNames);
  for (const [name, velocity] of Object.entries(wall)) {
    if (!name || !Array.isArray(velocity) || velocity.length !== 3 || !velocity.every(Number.isFinite)) {
      throw new RangeError('Pressure/velocity coupling wall velocities must be finite 3-vectors.');
    }
  }
  for (const face of topology.faces) {
    if (face.neighborCell !== null) continue;
    const name = face.boundaryName;
    if (!name) throw new Error('Pressure/velocity coupling found an unnamed boundary face.');
    if (wall[name]) {
      const normalSpeed = wall[name].reduce((sum, value, axis) => sum + value * face.outwardNormal[axis], 0);
      if (Math.abs(normalSpeed) > 1e-12) {
        throw new Error('Moving-wall normal flux is not supported by this fixed-wall pressure projection.');
      }
    } else if (!pressureNames.has(name)) {
      throw new Error('Every non-wall boundary must be a fixed pressure-correction boundary in this coupling stage.');
    }
  }

  let velocity = options.initialVelocityMps.map(value => [...value] as [number, number, number]);
  let pressure = [...options.initialCellPressurePa];
  const faceFlux = new Float64Array(topology.faces.length);
  const buildFaceFlux = (cellVelocity: [number, number, number][]) => {
    const flux = new Float64Array(topology.faces.length);
    for (let index = 0; index < topology.faces.length; index++) {
      const face = topology.faces[index];
      if (face.neighborCell === null && wall[face.boundaryName ?? '']) {
        // Impermeable wall flux is exactly zero; tangential wall motion is
        // represented in the no-slip momentum boundary, not by leakage.
        flux[index] = 0;
        continue;
      }
      const value = face.neighborCell === null
        ? cellVelocity[face.ownerCell]
        : cellVelocity[face.ownerCell].map((component, axis) =>
            0.5 * (component + cellVelocity[face.neighborCell!][axis])) as [number, number, number];
      flux[index] = face.areaM2 * value.reduce(
        (sum, component, axis) => sum + component * face.outwardNormal[axis], 0);
    }
    return flux;
  };
  faceFlux.set(buildFaceFlux(velocity));
  const zeroGradientPressureNames = Object.keys(wall);
  const initialProjection = projectTetraFaceFluxes3D(mesh, topology, faceFlux, {
    densityKgM3: options.densityKgM3, timeStepS: options.timeStepS,
    fixedCorrectionNames: options.fixedCorrectionNames,
    zeroGradientNames: zeroGradientPressureNames,
    maximumNonOrthogonality,
    continuityAbsoluteToleranceM3PerS: continuityTolerance,
  }, pcgOptions);
  faceFlux.set(initialProjection.correctedFaceVolumeFluxM3PerS);
  velocity = reconstructTetraCellVelocities3D(mesh, topology, faceFlux).velocityMps;
  // Freeze the projected state at the start of this physical time step. The
  // pressure/velocity corrector may iterate, but must not repeatedly advance
  // the transient term as though every corrector were another time step.
  const transientVelocity = velocity.map(value => [...value] as [number, number, number]);
  for (let cell = 0; cell < count; cell++) pressure[cell] += initialProjection.pressureCorrectionPa[cell];

  let maximumRelativeVelocityChange = Number.POSITIVE_INFINITY;
  let maximumAbsoluteContinuityResidualM3PerS = initialProjection.maximumAbsoluteDivergenceAfterM3PerS;
  let maximumPressureCorrectionPa = Math.max(0, ...Array.from(initialProjection.pressureCorrectionPa, Math.abs));
  let pressureCorrectionSolves = 1;
  let iterations = 0;
  let converged = false;
  for (let iteration = 0; iteration < maximumIterations; iteration++) {
    const pressureGradient = reconstructTetraCellScalarGradientsGreenGauss3D(
      mesh, topology, pressure, options.pressureBoundaryValuesPa);
    const massFlux = Array.from(faceFlux, value => options.densityKgM3 * value);
    const momentum = solveTetraImplicitMomentumDiffusion3D(mesh, topology, velocity, {
      densityKgM3: options.densityKgM3,
      dynamicViscosityPaS: options.dynamicViscosityPaS,
      timeStepS: options.timeStepS,
      transientVelocityMps: transientVelocity,
      wallVelocityByBoundaryNameMps: wall,
      zeroGradientBoundaryNames: Object.keys(options.pressureBoundaryValuesPa),
      pressureGradientPaPerM: pressureGradient,
      faceVolumeFluxM3PerS: Array.from(faceFlux),
      faceMassFlowKgPerS: massFlux,
      inletVelocityByBoundaryNameMps: options.inletVelocityByBoundaryNameMps,
      maximumNonOrthogonality,
    }, pcgOptions);
    const predictedFlux = buildFaceFlux(momentum.velocityMps);
    const projection = projectTetraFaceFluxes3D(mesh, topology, predictedFlux, {
      densityKgM3: options.densityKgM3, timeStepS: options.timeStepS,
      fixedCorrectionNames: options.fixedCorrectionNames,
      zeroGradientNames: zeroGradientPressureNames,
      maximumNonOrthogonality,
      continuityAbsoluteToleranceM3PerS: continuityTolerance,
    }, pcgOptions);
    const nextVelocity = reconstructTetraCellVelocities3D(
      mesh, topology, projection.correctedFaceVolumeFluxM3PerS).velocityMps;
    maximumRelativeVelocityChange = 0;
    let maximumSpeed = 0;
    for (let cell = 0; cell < count; cell++) {
      maximumSpeed = Math.max(maximumSpeed, Math.hypot(...nextVelocity[cell]));
      maximumRelativeVelocityChange = Math.max(maximumRelativeVelocityChange,
        Math.hypot(...nextVelocity[cell].map((value, axis) => value - velocity[cell][axis])));
    }
    maximumRelativeVelocityChange /= Math.max(maximumSpeed, 1e-12);
    maximumAbsoluteContinuityResidualM3PerS = projection.maximumAbsoluteDivergenceAfterM3PerS;
    maximumPressureCorrectionPa = Math.max(0, ...Array.from(projection.pressureCorrectionPa, Math.abs));
    for (let cell = 0; cell < count; cell++) pressure[cell] += projection.pressureCorrectionPa[cell];
    velocity = nextVelocity;
    faceFlux.set(projection.correctedFaceVolumeFluxM3PerS);
    iterations = iteration + 1;
    pressureCorrectionSolves++;
    if (maximumRelativeVelocityChange <= velocityTolerance &&
        maximumAbsoluteContinuityResidualM3PerS <= continuityTolerance) {
      converged = true;
      break;
    }
  }
  return {
    converged, iterations, velocityMps: velocity, cellPressurePa: pressure,
    faceVolumeFluxM3PerS: faceFlux, maximumRelativeVelocityChange,
    maximumAbsoluteContinuityResidualM3PerS, maximumPressureCorrectionPa,
    pressureCorrectionSolves,
  };
}

/** One-tetrahedron zero-flow regression for the composed transient coupling path. */
export function validateTetraPressureVelocityCoupling3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const mesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 },
    ],
    tetrahedra: [{ nodeIds: [1, 2, 3, 4], volumeM3: 1 / 6 }],
    boundaryFaces: [
      { nodeIds: [1, 2, 3], physicalTag: 1, physicalName: 'inlet' },
      { nodeIds: [1, 2, 4], physicalTag: 2, physicalName: 'outlet' },
      { nodeIds: [2, 3, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [3, 1, 4], physicalTag: 3, physicalName: 'wall' },
    ],
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: { inlet: 1, outlet: 1, wall: 2 },
    totalVolumeM3: 1 / 6, minimumCellVolumeM3: 1 / 6,
    maximumCellVolumeM3: 1 / 6, connectedComponents: 1,
    minimumCellQuality: 0.5, metersPerNativeUnit: 1,
  };
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const baseOptions: TetraPressureVelocityCouplingOptions3D = {
    densityKgM3: 1.2, dynamicViscosityPaS: 1.8e-5, timeStepS: 1e-3,
    initialVelocityMps: [[0, 0, 0]], initialCellPressurePa: [0],
    pressureBoundaryValuesPa: { inlet: 0, outlet: 0 },
    fixedCorrectionNames: ['inlet', 'outlet'],
    wallVelocityByBoundaryNameMps: { wall: [0, 0, 0] },
    inletVelocityByBoundaryNameMps: { inlet: [0, 0, 0], outlet: [0, 0, 0] },
    maximumIterations: 2, velocityRelativeTolerance: 1e-8,
    continuityAbsoluteToleranceM3PerS: 1e-12, maximumNonOrthogonality: 0.99,
  };
  const pcg = { relativeTolerance: 1e-12, absoluteTolerance: 1e-16, maximumIterations: 50 };
  const result = solveTetraPressureVelocityCoupling3D(mesh, topology, baseOptions, pcg);
  const drivenResult = solveTetraPressureVelocityCoupling3D(mesh, topology, {
    ...baseOptions, pressureBoundaryValuesPa: { inlet: 10, outlet: 0 },
  }, pcg);
  // Two tetrahedra sharing one internal face exercise the composed coupling
  // path beyond the single-cell fixture. The two pressure faces are opposed;
  // the remaining exterior faces are impermeable stationary walls.
  const multiCellMesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 0, y: 1, z: 0 },
      { id: 3, x: 0, y: 0, z: 1 }, { id: 4, x: -1, y: 0, z: 0 },
      { id: 5, x: 1, y: 0, z: 0 },
    ],
    tetrahedra: [
      { nodeIds: [1, 2, 3, 4], volumeM3: 1 / 6 },
      { nodeIds: [1, 3, 2, 5], volumeM3: 1 / 6 },
    ],
    boundaryFaces: [
      { nodeIds: [1, 2, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [2, 3, 4], physicalTag: 1, physicalName: 'inlet' },
      { nodeIds: [3, 1, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [1, 3, 5], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [3, 2, 5], physicalTag: 2, physicalName: 'outlet' },
      { nodeIds: [2, 1, 5], physicalTag: 3, physicalName: 'wall' },
    ],
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: { inlet: 1, outlet: 1, wall: 4 },
    totalVolumeM3: 1 / 3, minimumCellVolumeM3: 1 / 6,
    maximumCellVolumeM3: 1 / 6, connectedComponents: 1,
    minimumCellQuality: 0.5, metersPerNativeUnit: 1,
  };
  const multiCellTopology = buildGmshFiniteVolumeTopology(multiCellMesh);
  const multiCellOptions: TetraPressureVelocityCouplingOptions3D = {
    ...baseOptions,
    initialVelocityMps: [[0, 0, 0], [0, 0, 0]],
    initialCellPressurePa: [5, 5],
    pressureBoundaryValuesPa: { inlet: 10, outlet: 0 },
    // The coupled pressure correction is iterative; allow enough fixed-point
    // updates to satisfy the explicit velocity-change criterion rather than
    // treating a finite intermediate transient state as converged.
    maximumIterations: 64,
    timeStepS: 1e-2,
    maximumNonOrthogonality: 0.99,
  };
  const multiCellResult = solveTetraPressureVelocityCoupling3D(
    multiCellMesh, multiCellTopology, multiCellOptions, pcg);
  // An axially segmented triangular prism duct with a subdivided cross-section
  // exercises a connected 3D channel with multiple cells across its width
  // and height. It is still an algorithmic flow/conservation regression,
  // not an analytical accuracy benchmark or a mesh-convergence study.
  const ductSegments = 10;
  const ductCrossSectionDivisions = 2;
  const ductLengthM = 0.04;
  const ductHeightM = 0.01;
  const ductCrossSectionPoints: [number, number][] = [];
  const ductPointIndex = new Map<string, number>();
  for (let i = 0; i <= ductCrossSectionDivisions; i++) {
    for (let j = 0; j <= ductCrossSectionDivisions - i; j++) {
      ductPointIndex.set(i + ':' + j, ductCrossSectionPoints.length);
      ductCrossSectionPoints.push([
        ductHeightM * i / ductCrossSectionDivisions,
        ductHeightM * j / ductCrossSectionDivisions,
      ]);
    }
  }
  const ductCrossSectionTriangles: [number, number, number][] = [];
  for (let i = 0; i < ductCrossSectionDivisions; i++) {
    for (let j = 0; j < ductCrossSectionDivisions - i; j++) {
      const p00 = ductPointIndex.get(i + ':' + j)!;
      const p10 = ductPointIndex.get((i + 1) + ':' + j)!;
      const p01 = ductPointIndex.get(i + ':' + (j + 1))!;
      ductCrossSectionTriangles.push([p00, p10, p01]);
      if (i + j <= ductCrossSectionDivisions - 2) {
        const p11 = ductPointIndex.get((i + 1) + ':' + (j + 1))!;
        ductCrossSectionTriangles.push([p10, p01, p11]);
      }
    }
  }
  const pointsPerStation = ductCrossSectionPoints.length;
  const ductNodes = Array.from({ length: (ductSegments + 1) * pointsPerStation }, (_, index) => {
    const station = Math.floor(index / pointsPerStation);
    const point = ductCrossSectionPoints[index % pointsPerStation];
    return { id: index + 1, x: ductLengthM * station / ductSegments, y: point[0], z: point[1] };
  });
  const ductTetrahedra: MetricGmshFluidMesh['tetrahedra'] = [];
  const ductFaceOwners = new Map<string, number[]>();
  const ductTetFaces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]] as const;
  const ductDeterminant = (a: number[], b: number[], c: number[]) =>
    a[0] * (b[1] * c[2] - b[2] * c[1]) -
    a[1] * (b[0] * c[2] - b[2] * c[0]) +
    a[2] * (b[0] * c[1] - b[1] * c[0]);
  for (let segment = 0; segment < ductSegments; segment++) {
    const offset = segment * pointsPerStation;
    const nextOffset = offset + pointsPerStation;
    for (const triangle of ductCrossSectionTriangles) {
      // Sorting global cross-section node IDs makes every prism side choose
      // the same bottom-to-top diagonal, including on shared triangle edges.
      const [a, b, c] = triangle.map(index => offset + index + 1).sort((x, y) => x - y);
      const [A, B, C] = triangle.map(index => nextOffset + index + 1).sort((x, y) => x - y);
      const splits: [number, number, number, number][] = [
        [a, b, c, C], [a, b, B, C], [a, A, B, C],
      ];
      for (const ids of splits) {
        const points = ids.map(id => ductNodes[id - 1]);
        const volume = Math.abs(ductDeterminant(
          [points[1].x - points[0].x, points[1].y - points[0].y, points[1].z - points[0].z],
          [points[2].x - points[0].x, points[2].y - points[0].y, points[2].z - points[0].z],
          [points[3].x - points[0].x, points[3].y - points[0].y, points[3].z - points[0].z],
        )) / 6;
        ductTetrahedra.push({ nodeIds: ids, volumeM3: volume });
        const cell = ductTetrahedra.length - 1;
        for (const face of ductTetFaces) {
          const key = face.map(index => ids[index]).sort((x, y) => x - y).join(':');
          const owners = ductFaceOwners.get(key) ?? [];
          owners.push(cell);
          ductFaceOwners.set(key, owners);
        }
      }
    }
  }
  const ductAdjacency = Array.from({ length: ductTetrahedra.length }, () => [] as number[]);
  for (const owners of ductFaceOwners.values()) {
    if (owners.length === 2) {
      ductAdjacency[owners[0]].push(owners[1]);
      ductAdjacency[owners[1]].push(owners[0]);
    }
  }
  const ductVisited = new Set<number>();
  let ductConnectedComponents = 0;
  for (let start = 0; start < ductTetrahedra.length; start++) {
    if (ductVisited.has(start)) continue;
    ductConnectedComponents++;
    const stack = [start];
    ductVisited.add(start);
    while (stack.length) {
      const cell = stack.pop()!;
      for (const neighbor of ductAdjacency[cell]) {
        if (!ductVisited.has(neighbor)) {
          ductVisited.add(neighbor);
          stack.push(neighbor);
        }
      }
    }
  }
  const ductBoundaryFaces: MetricGmshFluidMesh['boundaryFaces'] = [];
  const ductBoundaryFaceCounts: Record<string, number> = {};
  for (const key of ductFaceOwners.keys()) {
    const owners = ductFaceOwners.get(key)!;
    if (owners.length !== 1) continue;
    const ids = key.split(':').map(Number) as [number, number, number];
    const meanX = ids.reduce((sum, id) => sum + ductNodes[id - 1].x, 0) / 3;
    const name = Math.abs(meanX) < 1e-12 ? 'inlet'
      : Math.abs(meanX - ductLengthM) < 1e-12 ? 'outlet' : 'wall';
    ductBoundaryFaces.push({ nodeIds: ids, physicalTag: name === 'inlet' ? 1 : name === 'outlet' ? 2 : 3, physicalName: name });
    ductBoundaryFaceCounts[name] = (ductBoundaryFaceCounts[name] ?? 0) + 1;
  }
  const ductVolumes = ductTetrahedra.map(cell => cell.volumeM3);
  const ductCellQualities = ductTetrahedra.map(cell => {
    const points = cell.nodeIds.map(id => ductNodes[id - 1]);
    let edgeSquareSum = 0;
    for (let left = 0; left < 4; left++) {
      for (let right = left + 1; right < 4; right++) {
        edgeSquareSum += (points[left].x - points[right].x) ** 2 +
          (points[left].y - points[right].y) ** 2 +
          (points[left].z - points[right].z) ** 2;
      }
    }
    return 12 * Math.pow(3 * cell.volumeM3, 2 / 3) / edgeSquareSum;
  });
  const ductBoundaryAreas = ductTopology.faces.reduce((areas, face) => {
    if (face.neighborCell === null && face.boundaryName) {
      areas[face.boundaryName] = (areas[face.boundaryName] ?? 0) + face.areaM2;
    }
    return areas;
  }, {} as Record<string, number>);
  const ductMesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII', nodes: ductNodes, tetrahedra: ductTetrahedra,
    boundaryFaces: ductBoundaryFaces,
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: ductBoundaryFaceCounts,
    totalVolumeM3: ductVolumes.reduce((sum, value) => sum + value, 0),
    minimumCellVolumeM3: Math.min(...ductVolumes), maximumCellVolumeM3: Math.max(...ductVolumes),
    connectedComponents: ductConnectedComponents, minimumCellQuality: Math.min(...ductCellQualities), metersPerNativeUnit: 1,
  };
  const ductTopology = buildGmshFiniteVolumeTopology(ductMesh);
  // Match the pressure-projection operator's exact cell-centre/face-normal
  // non-orthogonality metric so this fixture cannot silently drift outside
  // the configured TPFA acceptance limit.
  const ductNodeById = new Map(ductNodes.map(node => [node.id, node]));
  const ductCellCenters = ductTetrahedra.map(cell => {
    const points = cell.nodeIds.map(id => ductNodeById.get(id)!);
    return [0, 1, 2].map(axis => points.reduce((sum, point) =>
      sum + (axis === 0 ? point.x : axis === 1 ? point.y : point.z), 0) / 4);
  });
  const ductMaximumNonOrthogonality = ductTopology.faces.reduce((maximum, face) => {
    const owner = ductCellCenters[face.ownerCell];
    const other = face.neighborCell === null ? face.centerM : ductCellCenters[face.neighborCell];
    const delta = other.map((value, axis) => value - owner[axis]);
    const distance = Math.hypot(...delta);
    const normalDistance = delta.reduce((sum, value, axis) =>
      sum + value * face.outwardNormal[axis], 0);
    const metric = Math.sqrt(Math.max(0, distance * distance - normalDistance * normalDistance)) /
      normalDistance;
    return Math.max(maximum, metric);
  }, 0);
  const ductOptions: TetraPressureVelocityCouplingOptions3D = {
    ...baseOptions,
    densityKgM3: 1, dynamicViscosityPaS: 1e-3, timeStepS: 1e-4,
    initialVelocityMps: ductTetrahedra.map(() => [0, 0, 0]),
    initialCellPressurePa: ductTetrahedra.map(() => 101325.5),
    pressureBoundaryValuesPa: { inlet: 101326, outlet: 101325 },
    fixedCorrectionNames: ['inlet', 'outlet'],
    wallVelocityByBoundaryNameMps: { wall: [0, 0, 0] },
    inletVelocityByBoundaryNameMps: { inlet: [0, 0, 0], outlet: [0, 0, 0] },
    maximumIterations: 64, velocityRelativeTolerance: 1e-7,
    continuityAbsoluteToleranceM3PerS: 1e-12, maximumNonOrthogonality: 0.99,
  };
  const ductGeometryProjection = projectTetraFaceFluxes3D(
    ductMesh, ductTopology, new Float64Array(ductTopology.faces.length), {
      densityKgM3: ductOptions.densityKgM3,
      timeStepS: ductOptions.timeStepS,
      fixedCorrectionNames: ductOptions.fixedCorrectionNames,
      zeroGradientNames: ['wall'],
      maximumNonOrthogonality: ductOptions.maximumNonOrthogonality,
      continuityAbsoluteToleranceM3PerS: ductOptions.continuityAbsoluteToleranceM3PerS,
    }, pcg);
  const ductUniformVelocity: [number, number, number] = [0.25, 0, 0];
  const ductUniformFaceFlux = Float64Array.from(ductTopology.faces, face =>
    ductUniformVelocity.reduce((sum, component, axis) =>
      sum + component * face.outwardNormal[axis], 0) * face.areaM2);
  const ductUniformProjection = projectTetraFaceFluxes3D(
    ductMesh, ductTopology, ductUniformFaceFlux, {
      densityKgM3: ductOptions.densityKgM3,
      timeStepS: ductOptions.timeStepS,
      fixedCorrectionNames: ductOptions.fixedCorrectionNames,
      zeroGradientNames: ['wall'],
      maximumNonOrthogonality: ductOptions.maximumNonOrthogonality,
      continuityAbsoluteToleranceM3PerS: ductOptions.continuityAbsoluteToleranceM3PerS,
    }, pcg);
  const ductUniformReconstruction = reconstructTetraCellVelocities3D(
    ductMesh, ductTopology, ductUniformProjection.correctedFaceVolumeFluxM3PerS);
  const ductUniformVelocityError = Math.max(...ductUniformReconstruction.velocityMps.map(velocity =>
    Math.hypot(...velocity.map((component, axis) => component - ductUniformVelocity[axis]))));
  const ductUniformFluxChange = Math.max(...Array.from(ductUniformProjection.correctedFaceVolumeFluxM3PerS,
    (flux, index) => Math.abs(flux - ductUniformFaceFlux[index])));
  const ductShearRatePerS = 12;
  const ductShearFaceFlux = Float64Array.from(ductTopology.faces, face =>
    ductShearRatePerS * face.centerM[1] * face.outwardNormal[0] * face.areaM2);
  const ductShearProjection = projectTetraFaceFluxes3D(
    ductMesh, ductTopology, ductShearFaceFlux, {
      densityKgM3: ductOptions.densityKgM3,
      timeStepS: ductOptions.timeStepS,
      fixedCorrectionNames: ductOptions.fixedCorrectionNames,
      zeroGradientNames: ['wall'],
      maximumNonOrthogonality: ductOptions.maximumNonOrthogonality,
      continuityAbsoluteToleranceM3PerS: ductOptions.continuityAbsoluteToleranceM3PerS,
    }, pcg);
  const ductShearReconstruction = reconstructTetraCellVelocities3D(
    ductMesh, ductTopology, ductShearProjection.correctedFaceVolumeFluxM3PerS);
  const ductShearVelocityError = Math.max(...ductShearReconstruction.velocityMps.map((velocity, cell) => {
    const points = ductTetrahedra[cell].nodeIds.map(id => ductNodes[id - 1]);
    const centerY = points.reduce((sum, point) => sum + point.y / 4, 0);
    return Math.hypot(velocity[0] - ductShearRatePerS * centerY, velocity[1], velocity[2]);
  }));
  const ductShearFluxChange = Math.max(...Array.from(ductShearProjection.correctedFaceVolumeFluxM3PerS,
    (flux, index) => Math.abs(flux - ductShearFaceFlux[index])));
  const ductResult = solveTetraPressureVelocityCoupling3D(ductMesh, ductTopology, ductOptions, pcg);
  const ductBoundaryFlow = (result: TetraPressureVelocityCouplingResult3D, name: string) =>
    ductTopology.faces.reduce((sum, face, index) =>
      face.neighborCell === null && face.boundaryName === name
        ? sum + result.faceVolumeFluxM3PerS[index] : sum, 0);
  const ductAxialFlow = ductBoundaryFlow(ductResult, 'outlet');
  const ductInletFlow = -ductBoundaryFlow(ductResult, 'inlet');
  const doubledDropResult = solveTetraPressureVelocityCoupling3D(ductMesh, ductTopology, {
    ...ductOptions, pressureBoundaryValuesPa: { inlet: 101327, outlet: 101325 },
    initialCellPressurePa: ductTetrahedra.map(() => 101326),
  }, pcg);
  const doubledDropFlow = ductBoundaryFlow(doubledDropResult, 'outlet');
  const ductGlobalFlowImbalance = Math.abs(ductAxialFlow - ductInletFlow);
  const ductWallLeak = ductTopology.faces.reduce((maximum, face, index) =>
    face.neighborCell === null && face.boundaryName === 'wall'
      ? Math.max(maximum, Math.abs(ductResult.faceVolumeFluxM3PerS[index])) : maximum, 0);
  const ductFinite = ductResult.velocityMps.length === ductTetrahedra.length &&
    ductResult.velocityMps.every(value => value.every(Number.isFinite)) &&
    ductResult.cellPressurePa.every(Number.isFinite) &&
    Array.from(ductResult.faceVolumeFluxM3PerS).every(Number.isFinite);
  const internalFaceIndices = multiCellTopology.faces
    .map((face, index) => face.neighborCell === null ? -1 : index)
    .filter(index => index >= 0);
  const multiCellInternalFlux = internalFaceIndices.length === 1
    ? multiCellResult.faceVolumeFluxM3PerS[internalFaceIndices[0]] : Number.NaN;
  const multiCellBoundaryFlux = multiCellTopology.faces.reduce((sum, face, index) =>
    face.neighborCell === null && (face.boundaryName === 'inlet' || face.boundaryName === 'outlet')
      ? sum + Math.abs(multiCellResult.faceVolumeFluxM3PerS[index]) : sum, 0);
  const multiCellFinite = multiCellResult.velocityMps.length === 2 &&
    multiCellResult.velocityMps.every(value => value.every(Number.isFinite)) &&
    multiCellResult.cellPressurePa.length === 2 &&
    multiCellResult.cellPressurePa.every(Number.isFinite) &&
    Array.from(multiCellResult.faceVolumeFluxM3PerS).every(Number.isFinite);
  const rejectsInvalidOptions = (candidate: TetraPressureVelocityCouplingOptions3D): boolean => {
    try { solveTetraPressureVelocityCoupling3D(mesh, topology, candidate, pcg); return false; }
    catch { return true; }
  };
  const invalidDensityRejected = rejectsInvalidOptions({ ...baseOptions, densityKgM3: 0 });
  const invalidTimeStepRejected = rejectsInvalidOptions({ ...baseOptions, timeStepS: Number.NaN });
  const duplicatePressureBoundaryRejected = rejectsInvalidOptions({
    ...baseOptions, fixedCorrectionNames: ['inlet', 'outlet', 'inlet'],
  });
  const unknownWallBoundaryRejected = rejectsInvalidOptions({
    ...baseOptions, wallVelocityByBoundaryNameMps: { wall: [0, 0, 0], missing: [0, 0, 0] },
  });
  const drivenMaximumSpeed = Math.max(...drivenResult.velocityMps.map(value => Math.hypot(...value)));
  const finite = result.velocityMps.every(value => value.every(Number.isFinite)) &&
    result.cellPressurePa.every(Number.isFinite) &&
    Array.from(result.faceVolumeFluxM3PerS).every(Number.isFinite);
  const checks = [
    { name: 'Zero-flow pressure/velocity coupling converges', passed: result.converged, value: result.maximumRelativeVelocityChange, limit: 1e-8 },
    { name: 'Coupled velocity, pressure, and shared face fluxes remain finite', passed: finite, value: finite ? 0 : 1, limit: 0 },
    { name: 'A nonzero prescribed pressure difference drives a finite velocity response', passed: drivenMaximumSpeed > 1e-12 && Number.isFinite(drivenMaximumSpeed), value: drivenMaximumSpeed, limit: 1e-12 },
    { name: 'Driven pressure/velocity coupling preserves corrected cell continuity', passed: drivenResult.maximumAbsoluteContinuityResidualM3PerS <= 1e-12, value: drivenResult.maximumAbsoluteContinuityResidualM3PerS, limit: 1e-12 },
    { name: 'Coupled pressure correction preserves cell continuity', passed: result.maximumAbsoluteContinuityResidualM3PerS <= 1e-12, value: result.maximumAbsoluteContinuityResidualM3PerS, limit: 1e-12 },
    { name: 'Two-cell pressure-driven coupling produces finite multi-cell fields', passed: multiCellFinite, value: multiCellFinite ? 0 : 1, limit: 0 },
    { name: `Two-cell pressure-driven coupling meets its velocity and continuity convergence criteria (${multiCellResult.iterations} iterations; relative velocity change ${multiCellResult.maximumRelativeVelocityChange.toExponential(3)}; continuity residual ${multiCellResult.maximumAbsoluteContinuityResidualM3PerS.toExponential(3)} m³/s; maximum pressure correction ${multiCellResult.maximumPressureCorrectionPa.toExponential(3)} Pa)`, passed: multiCellResult.converged && multiCellResult.maximumRelativeVelocityChange <= multiCellOptions.velocityRelativeTolerance! && multiCellResult.maximumAbsoluteContinuityResidualM3PerS <= multiCellOptions.continuityAbsoluteToleranceM3PerS!, value: Math.max(multiCellResult.maximumRelativeVelocityChange / multiCellOptions.velocityRelativeTolerance!, multiCellResult.maximumAbsoluteContinuityResidualM3PerS / multiCellOptions.continuityAbsoluteToleranceM3PerS!), limit: 1 },
    { name: 'Two-cell pressure difference drives flow through the shared-face mesh', passed: multiCellBoundaryFlux > 1e-12, value: multiCellBoundaryFlux, limit: 1e-12 },
    { name: 'Two-cell coupling retains one finite shared internal-face flux', passed: internalFaceIndices.length === 1 && Number.isFinite(multiCellInternalFlux), value: internalFaceIndices.length, limit: 1 },
    { name: 'Two-cell pressure-driven projection preserves cell continuity', passed: multiCellResult.maximumAbsoluteContinuityResidualM3PerS <= 1e-12, value: multiCellResult.maximumAbsoluteContinuityResidualM3PerS, limit: 1e-12 },
    { name: 'One-hundred-twenty-cell refined 3D triangular duct fixture has the expected connected tetrahedral topology', passed: ductCrossSectionTriangles.length === 4 && ductTetrahedra.length === 120 && ductConnectedComponents === 1 && ductTopology.interiorFaceCount === 176 && ductBoundaryFaceCounts.inlet === 4 && ductBoundaryFaceCounts.outlet === 4 && ductBoundaryFaceCounts.wall === 120, value: ductConnectedComponents, limit: 1 },
    { name: 'Refined triangular duct face geometry satisfies the pressure-projection non-orthogonality limit', passed: Number.isFinite(ductMaximumNonOrthogonality) && ductMaximumNonOrthogonality <= ductOptions.maximumNonOrthogonality! && Math.abs(ductMaximumNonOrthogonality - ductGeometryProjection.maximumNonOrthogonality) <= 1e-12, value: ductGeometryProjection.maximumNonOrthogonality, limit: ductOptions.maximumNonOrthogonality! },
    { name: 'Refined triangular duct cells have finite non-degenerate mean-ratio shape quality', passed: ductCellQualities.length === 120 && ductCellQualities.every(quality => Number.isFinite(quality) && quality >= 0.05 && quality <= 1 + 1e-12) && Math.abs(ductMesh.minimumCellQuality - Math.min(...ductCellQualities)) <= 1e-12, value: ductMesh.minimumCellQuality, limit: 0.05 },
    { name: 'Triangular duct inlet and outlet boundary areas match the analytical cross-section', passed: Math.abs(ductBoundaryAreas.inlet - 0.5 * ductHeightM * ductHeightM) <= 1e-12 && Math.abs(ductBoundaryAreas.outlet - 0.5 * ductHeightM * ductHeightM) <= 1e-12, value: Math.max(Math.abs(ductBoundaryAreas.inlet - 0.5 * ductHeightM * ductHeightM), Math.abs(ductBoundaryAreas.outlet - 0.5 * ductHeightM * ductHeightM)), limit: 1e-12 },
    { name: 'Triangular duct wall boundary area matches the analytical prism perimeter', passed: Math.abs(ductBoundaryAreas.wall - (2 + Math.SQRT2) * ductHeightM * ductLengthM) <= 1e-12, value: ductBoundaryAreas.wall, limit: (2 + Math.SQRT2) * ductHeightM * ductLengthM },
    { name: 'Refined triangular duct tetrahedra have positive volumes and reproduce the analytical prism volume', passed: ductVolumes.every(volume => Number.isFinite(volume) && volume > 0) && Math.abs(ductMesh.totalVolumeM3 - 0.5 * ductHeightM * ductHeightM * ductLengthM) <= 1e-15, value: ductMesh.totalVolumeM3, limit: 0.5 * ductHeightM * ductHeightM * ductLengthM },
    { name: '120-cell duct projection preserves a divergence-free manufactured uniform axial flux', passed: ductUniformProjection.maximumAbsoluteDivergenceAfterM3PerS <= 1e-12 && ductUniformFluxChange <= 1e-12, value: Math.max(ductUniformProjection.maximumAbsoluteDivergenceAfterM3PerS, ductUniformFluxChange), limit: 1e-12 },
    { name: '120-cell duct velocity reconstruction recovers the exact manufactured uniform axial field', passed: ductUniformVelocityError <= 1e-9 && ductUniformReconstruction.maximumFaceNormalVelocityResidualMps <= 1e-9, value: Math.max(ductUniformVelocityError, ductUniformReconstruction.maximumFaceNormalVelocityResidualMps), limit: 1e-9 },
    { name: '120-cell duct projection preserves a divergence-free manufactured linear shear flux', passed: ductShearProjection.maximumAbsoluteDivergenceAfterM3PerS <= 1e-12 && ductShearFluxChange <= 1e-12, value: Math.max(ductShearProjection.maximumAbsoluteDivergenceAfterM3PerS, ductShearFluxChange), limit: 1e-12 },
    { name: '120-cell duct velocity reconstruction recovers the manufactured linear shear field at cell centroids', passed: ductShearVelocityError <= 1e-9 && ductShearReconstruction.maximumFaceNormalVelocityResidualMps <= 1e-9, value: Math.max(ductShearVelocityError, ductShearReconstruction.maximumFaceNormalVelocityResidualMps), limit: 1e-9 },
    { name: 'One-hundred-twenty-cell pressure-driven duct coupling produces a finite state', passed: ductFinite, value: ductFinite ? 0 : 1, limit: 0 },
    { name: 'One-hundred-twenty-cell pressure difference drives positive outlet flow', passed: ductAxialFlow > 1e-12, value: ductAxialFlow, limit: 1e-12 },
    { name: 'One-hundred-twenty-cell duct inlet and outlet flow rates balance globally', passed: ductGlobalFlowImbalance <= 1e-12 * Math.max(ductAxialFlow, ductInletFlow, 1e-12), value: ductGlobalFlowImbalance, limit: 1e-12 * Math.max(ductAxialFlow, ductInletFlow, 1e-12) },
    { name: 'Doubling the duct pressure drop increases the driven outlet flow', passed: doubledDropResult.converged && doubledDropFlow > ductAxialFlow && Number.isFinite(doubledDropFlow), value: doubledDropFlow - ductAxialFlow, limit: 0 },
    { name: 'One-hundred-twenty-cell pressure-driven duct coupling converges and conserves continuity', passed: ductResult.converged && ductResult.maximumAbsoluteContinuityResidualM3PerS <= ductOptions.continuityAbsoluteToleranceM3PerS!, value: Math.max(ductResult.maximumRelativeVelocityChange / ductOptions.velocityRelativeTolerance!, ductResult.maximumAbsoluteContinuityResidualM3PerS / ductOptions.continuityAbsoluteToleranceM3PerS!), limit: 1 },
    { name: 'One-hundred-twenty-cell duct stationary walls remain impermeable', passed: ductWallLeak <= 1e-14, value: ductWallLeak, limit: 1e-14 },
    { name: 'Non-positive density and non-finite time step are rejected', passed: invalidDensityRejected && invalidTimeStepRejected, value: invalidDensityRejected && invalidTimeStepRejected ? 0 : 1, limit: 0 },
    { name: 'Duplicate pressure boundaries are rejected', passed: duplicatePressureBoundaryRejected, value: duplicatePressureBoundaryRejected ? 0 : 1, limit: 0 },
    { name: 'Unknown wall boundary names are rejected', passed: unknownWallBoundaryRejected, value: unknownWallBoundaryRejected ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
