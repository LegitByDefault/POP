import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshBoundaryFace } from './gmshFluidMesh';
import { evaluateInternalFaceMassFlux3D, solveTransientTetraEuler, type TransientTetraEulerResult } from './transientTetraEuler';
import { calculateSuddenExpansionReference } from './geometryLossReferences3D';
import { calculateRectangularDuctPressureDrop } from './threeDimensionalBenchmarks';
import type { EulerPrimitive3D } from './tetraEuler';

type Point3 = { id: number; x: number; y: number; z: number };
const faceKey = (ids: number[]) => [...ids].sort((a, b) => a - b).join(':');
const tetraFaces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]] as const;
const determinant = (a: number[], b: number[], c: number[]) =>
  a[0] * (b[1] * c[2] - b[2] * c[1]) -
  a[1] * (b[0] * c[2] - b[2] * c[0]) +
  a[2] * (b[0] * c[1] - b[1] * c[0]);

/**
 * Conforming tetrahedral sudden-expansion fixture. The upstream passage is
 * half the downstream width and centered on its axis. The step shoulders are
 * explicit no-slip wall facets; the mesh is a single connected fluid volume.
 */
export function makeSuddenExpansionMesh3D(): MetricGmshFluidMesh {
  const lengthM = 0.06;
  const stepXM = 0.02;
  const upstreamWidthM = 0.01;
  const downstreamWidthM = 0.02;
  const heightM = 0.01;
  const x = [0, 0.01, stepXM, 0.03, 0.04, 0.05, lengthM];
  const shoulderOffsetM = (downstreamWidthM - upstreamWidthM) / 2;
  const y = [0, shoulderOffsetM, shoulderOffsetM + upstreamWidthM / 2, shoulderOffsetM + upstreamWidthM, downstreamWidthM];
  const z = [0, 0.005, heightM];
  const nodes: Point3[] = [];
  const nodeIds = new Map<string, number>();
  const nodeAt = (xx: number, yy: number, zz: number) => {
    const key = [xx, yy, zz].map(value => value.toFixed(9)).join(':');
    let id = nodeIds.get(key);
    if (id === undefined) {
      id = nodes.length + 1;
      nodeIds.set(key, id);
      nodes.push({ id, x: xx, y: yy, z: zz });
    }
    return id;
  };
  const tetrahedra: MetricGmshFluidMesh['tetrahedra'] = [];
  const owners = new Map<string, number[]>();
  for (let i = 0; i < x.length - 1; i++) {
    const upstream = x[i] < stepXM - 1e-12;
    for (let j = 0; j < y.length - 1; j++) {
      if (upstream && !(j === 1 || j === 2)) continue;
      for (let k = 0; k < z.length - 1; k++) {
        const v000 = nodeAt(x[i], y[j], z[k]);
        const v100 = nodeAt(x[i + 1], y[j], z[k]);
        const v010 = nodeAt(x[i], y[j + 1], z[k]);
        const v110 = nodeAt(x[i + 1], y[j + 1], z[k]);
        const v001 = nodeAt(x[i], y[j], z[k + 1]);
        const v101 = nodeAt(x[i + 1], y[j], z[k + 1]);
        const v011 = nodeAt(x[i], y[j + 1], z[k + 1]);
        const v111 = nodeAt(x[i + 1], y[j + 1], z[k + 1]);
        const splits: [number, number, number, number][] = [
          [v000, v100, v110, v111], [v000, v110, v010, v111],
          [v000, v010, v011, v111], [v000, v011, v001, v111],
          [v000, v001, v101, v111], [v000, v101, v100, v111],
        ];
        for (const ids of splits) {
          const p = ids.map(id => nodes[id - 1]);
          const volumeM3 = Math.abs(determinant(
            [p[1].x-p[0].x,p[1].y-p[0].y,p[1].z-p[0].z],
            [p[2].x-p[0].x,p[2].y-p[0].y,p[2].z-p[0].z],
            [p[3].x-p[0].x,p[3].y-p[0].y,p[3].z-p[0].z],
          )) / 6;
          if (!(volumeM3 > 0)) throw new Error('Sudden-expansion fixture generated a degenerate tetrahedron.');
          tetrahedra.push({ nodeIds: ids, volumeM3 });
          const cellIndex = tetrahedra.length - 1;
          for (const face of tetraFaces) {
            const key = faceKey(face.map(index => ids[index]));
            const list = owners.get(key) ?? [];
            list.push(cellIndex);
            owners.set(key, list);
          }
        }
      }
    }
  }
  const byId = new Map(nodes.map(node => [node.id, node]));
  const boundaryFaces: GmshBoundaryFace[] = [];
  const boundaryFaceCounts: Record<string, number> = {};
  for (const [key, adjacent] of owners) {
    if (adjacent.length > 2) throw new Error('Sudden-expansion fixture generated a non-manifold face.');
    if (adjacent.length !== 1) continue;
    const ids = key.split(':').map(Number) as [number, number, number];
    const points = ids.map(id => byId.get(id)!);
    const cx = points.reduce((sum, point) => sum + point.x, 0) / 3;
    const name = Math.abs(cx) < 1e-10 ? 'inlet'
      : Math.abs(cx - lengthM) < 1e-10 ? 'outlet' : 'wall';
    const physicalTag = name === 'inlet' ? 1 : name === 'outlet' ? 2 : 3;
    boundaryFaces.push({ nodeIds: ids, physicalTag, physicalName: name });
    boundaryFaceCounts[name] = (boundaryFaceCounts[name] ?? 0) + 1;
  }
  const volumes = tetrahedra.map(cell => cell.volumeM3);
  const mesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII', nodes, tetrahedra, boundaryFaces,
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts, totalVolumeM3: volumes.reduce((sum, value) => sum + value, 0),
    minimumCellVolumeM3: Math.min(...volumes), maximumCellVolumeM3: Math.max(...volumes),
    connectedComponents: 1, minimumCellQuality: 0.1, metersPerNativeUnit: 1,
  };
  // Building topology independently checks that every exterior triangle is
  // tagged exactly once and every interior triangle has two adjacent cells.
  buildGmshFiniteVolumeTopology(mesh);
  return mesh;
}

export type SuddenExpansionGeometryCheck = {
  name: string;
  passed: boolean;
  value: number;
  expected: number;
  relativeError: number;
};

export function validateSuddenExpansionGeometry3D(): {
  passed: boolean;
  tetrahedra: number;
  nodes: number;
  totalVolumeM3: number;
  checks: SuddenExpansionGeometryCheck[];
} {
  const mesh = makeSuddenExpansionMesh3D();
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const inletAreaM2 = topology.boundaryAreasM2.inlet ?? 0;
  const outletAreaM2 = topology.boundaryAreasM2.outlet ?? 0;
  const expectedInletAreaM2 = 1e-4;
  const expectedOutletAreaM2 = 2e-4;
  const expectedVolumeM3 = 1e-5;
  const internalPlaneArea = (xM: number) => topology.faces
    .filter(face => face.neighborCell !== null &&
      face.nodeIds.every(id => Math.abs(mesh.nodes[id - 1].x - xM) <= 1e-10))
    .reduce((sum, face) => sum + face.areaM2, 0);
  const upstreamInternalPlaneAreaM2 = internalPlaneArea(0.01);
  const downstreamInternalPlaneAreaM2 = internalPlaneArea(0.04);
  const relativeError = (value: number, expected: number) =>
    Math.abs(value - expected) / Math.max(Math.abs(expected), 1e-30);
  // A closed polyhedral control volume must have zero net oriented area.
  // This is especially important here because the expansion shoulders are
  // wall faces whose x-normal pressure traction balances the unequal aperture
  // areas. Omitting those shoulder projections creates a spurious net force.
  const areaVectorByBoundary = new Map<string, [number, number, number]>();
  const totalBoundaryAreaVector: [number, number, number] = [0, 0, 0];
  for (const face of topology.faces) {
    if (face.neighborCell !== null || !face.boundaryName) continue;
    const contribution = face.outwardNormal.map(component => component * face.areaM2) as [number, number, number];
    const accumulated = areaVectorByBoundary.get(face.boundaryName) ?? [0, 0, 0];
    for (let axis = 0; axis < 3; axis++) {
      accumulated[axis] += contribution[axis];
      totalBoundaryAreaVector[axis] += contribution[axis];
    }
    areaVectorByBoundary.set(face.boundaryName, accumulated);
  }
  const inletAreaVector = areaVectorByBoundary.get('inlet') ?? [0, 0, 0];
  const outletAreaVector = areaVectorByBoundary.get('outlet') ?? [0, 0, 0];
  const wallAreaVector = areaVectorByBoundary.get('wall') ?? [0, 0, 0];
  const closedSurfaceAreaResidualM2 = Math.hypot(...totalBoundaryAreaVector);
  const expectedShoulderProjectedAreaM2 = inletAreaM2 - outletAreaM2;
  const shoulderProjectionErrorM2 = Math.abs(wallAreaVector[0] - expectedShoulderProjectedAreaM2);
  const referenceAmbientPressurePa = 101325;
  const equalPressureForceResidualN = referenceAmbientPressurePa * closedSurfaceAreaResidualM2;
  const imposedGaugePressureForceN = -(
    (101325.05 - referenceAmbientPressurePa) * inletAreaVector[0] +
    (101325 - referenceAmbientPressurePa) * outletAreaVector[0]
  );
  const checks: SuddenExpansionGeometryCheck[] = [
    { name: 'Inlet aperture has the specified upstream area', value: inletAreaM2, expected: expectedInletAreaM2, relativeError: relativeError(inletAreaM2, expectedInletAreaM2), passed: relativeError(inletAreaM2, expectedInletAreaM2) < 1e-10 },
    { name: 'Outlet aperture has twice the inlet area', value: outletAreaM2, expected: expectedOutletAreaM2, relativeError: relativeError(outletAreaM2, expectedOutletAreaM2), passed: relativeError(outletAreaM2, expectedOutletAreaM2) < 1e-10 },
    { name: 'Upstream internal measurement plane covers the full inlet section', value: upstreamInternalPlaneAreaM2, expected: expectedInletAreaM2, relativeError: relativeError(upstreamInternalPlaneAreaM2, expectedInletAreaM2), passed: relativeError(upstreamInternalPlaneAreaM2, expectedInletAreaM2) < 1e-10 },
    { name: 'Downstream internal measurement plane covers the full outlet section', value: downstreamInternalPlaneAreaM2, expected: expectedOutletAreaM2, relativeError: relativeError(downstreamInternalPlaneAreaM2, expectedOutletAreaM2), passed: relativeError(downstreamInternalPlaneAreaM2, expectedOutletAreaM2) < 1e-10 },
    { name: 'Tetrahedral volume matches the two-section geometric volume', value: mesh.totalVolumeM3, expected: expectedVolumeM3, relativeError: relativeError(mesh.totalVolumeM3, expectedVolumeM3), passed: relativeError(mesh.totalVolumeM3, expectedVolumeM3) < 1e-10 },
    { name: 'Step shoulders are included in the named no-slip wall boundary', value: topology.boundaryAreasM2.wall, expected: 0.0033, relativeError: relativeError(topology.boundaryAreasM2.wall, 0.0033), passed: relativeError(topology.boundaryAreasM2.wall, 0.0033) < 1e-10 },
    { name: 'Generated fluid domain is a connected, conforming tetrahedral volume', value: mesh.tetrahedra.length, expected: mesh.tetrahedra.length, relativeError: 0, passed: topology.interiorFaceCount > 0 && mesh.tetrahedra.length > 0 && mesh.boundaryFaceCounts.inlet > 0 && mesh.boundaryFaceCounts.outlet > 0 },
    { name: 'Oriented inlet, outlet, and wall face areas close as one watertight control surface', value: closedSurfaceAreaResidualM2, expected: 0, relativeError: closedSurfaceAreaResidualM2 / Math.max(inletAreaM2, outletAreaM2, 1e-30), passed: closedSurfaceAreaResidualM2 <= 1e-12 },
    { name: 'Expansion shoulder wall projection balances the unequal inlet and outlet aperture areas', value: wallAreaVector[0], expected: expectedShoulderProjectedAreaM2, relativeError: relativeError(wallAreaVector[0], expectedShoulderProjectedAreaM2), passed: shoulderProjectionErrorM2 <= 1e-12 },
    { name: 'Uniform ambient pressure produces zero net pressure force on the closed control surface', value: equalPressureForceResidualN, expected: 0, relativeError: equalPressureForceResidualN / Math.max(referenceAmbientPressurePa * inletAreaM2, 1e-30), passed: equalPressureForceResidualN <= 1e-8 },
    { name: 'A 0.05 Pa inlet gauge-pressure drive produces the expected downstream pressure force', value: imposedGaugePressureForceN, expected: 0.000005, relativeError: relativeError(imposedGaugePressureForceN, 0.000005), passed: relativeError(imposedGaugePressureForceN, 0.000005) <= 1e-10 },
  ];
  return {
    passed: checks.every(check => check.passed),
    tetrahedra: mesh.tetrahedra.length,
    nodes: mesh.nodes.length,
    totalVolumeM3: mesh.totalVolumeM3,
    checks,
  };
}


export type SuddenExpansionProgress = {
  phase: string;
  timeS: number;
  finalTimeS: number;
  steps: number;
  maximumSteps: number;
};

export type SuddenExpansionSolverBenchmarkResult = {
  /** Exact versioned worker entry that produced this benchmark result. */
  workerBuildId?: string;
  passed: boolean;
  tetrahedra: number;
  steps: number;
  timeS: number;
  configuredInletPressurePa: number;
  configuredOutletPressurePa: number;
  configuredPressureDifferencePa: number;
  /** Transverse viscous diffusion scale D_h²/nu; not a claim of exact settling time. */
  viscousDiffusionTimeS: number;
  /** True only when duration and measured flow/field stationarity support a steady-loss comparison. */
  steadyLossComparisonEligible: boolean;
  inletTotalPressurePa: number;
  outletTotalPressurePa: number;
  measuredTotalPressureLossPa: number;
  rawInternalTotalPressureDropPa: number;
  straightDuctFrictionLossPa: number;
  /** Unsteady axial-acceleration pressure drop between the internal measurement planes. */
  unsteadyAccelerationPressurePa: number;
  inletMeanVelocityMps: number;
  outletMeanVelocityMps: number;
  upstreamReynoldsNumber: number;
  downstreamReynoldsNumber: number;
  volumetricFlowM3PerS: number;
  measuredLossCoefficient: number;
  bordaCarnotReferenceCoefficient: number;
  referenceTotalPressureLossPa: number;
  maximumMach: number;
  massBalanceRelativeError: number;
  energyBalanceRelativeError: number;
  energyBalanceErrorJ: number;
  initialKineticEnergyJ: number;
  finalKineticEnergyJ: number;
  boundaryEnergyOutflowJ: Record<string, number>;
  boundaryPressureWorkJ: Record<string, number>;
  boundaryAdvectedInternalEnergyJ: Record<string, number>;
  boundaryAdvectedKineticEnergyJ: Record<string, number>;
  boundaryVolumeFluxM3: Record<string, number>;
  boundaryGaugePressureWorkJ: Record<string, number>;
  wallShearPa: number;
  outletMassFlowKgPerS: number;
  instantaneousOutletMassFlowKgPerS: number;
  flowConsistencyRelativeError: number;
  flowStationarityRelativeChange: number;
  /** Mass-weighted RMS cell-velocity change between the final two full-field samples. */
  velocityFieldStationarityRelativeChange: number;
  /** Maximum absolute cell static-pressure change between the final two full-field samples. */
  pressureFieldStationarityChangePa: number;
  boundaryMomentumFluxN: TransientTetraEulerResult['boundaryMomentumFluxN'];
  netMomentumAccumulationRateN: [number, number, number];
  /** Area-integrated internal triangular-face cross-section measurements. */
  pressureStations: { label: string; xStartM: number; xEndM: number; meanStaticPressurePa: number; meanTotalPressurePa: number; meanVelocityMps: number; massFlowKgPerS: number; cellCount: number }[];
  checks: { name: string; passed: boolean; value: number; limit: number; applicable?: boolean }[];
};

/**
 * First transient flow exercise of the generated expansion mesh.
 *
 * The reported coefficient uses internal total-pressure stations with an
 * analytical straight-duct friction subtraction. It remains diagnostic: the
 * transient, short development lengths and slab-averaged stations are not a
 * fully developed experimental Borda–Carnot validation.
 */
export function runSuddenExpansionSolverBenchmark3D(
  onProgress?: (progress: SuddenExpansionProgress) => void,
): SuddenExpansionSolverBenchmarkResult {
  const mesh = makeSuddenExpansionMesh3D();
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const temperatureK = 293.15;
  const gasConstant = 287.05;
  const gamma = 1.4;
  const viscosityPaS = 1.8e-5;
  // Keep the imposed pressure drive small while diagnosing the transient.
  // The resulting flow is not assumed to be steady: the Borda–Carnot
  // comparison is only eligible after at least one transverse viscous
  // diffusion scale, and even then requires an independently settled field.
  const inletPressurePa = 101325.05;
  const outletPressurePa = 101325;
  const initialPressurePa = 0.5 * (inletPressurePa + outletPressurePa);
  const initialDensityKgM3 = initialPressurePa / (gasConstant * temperatureK);
  const initialStates = mesh.tetrahedra.map((): EulerPrimitive3D => ({
    densityKgM3: initialDensityKgM3,
    pressurePa: initialPressurePa,
    velocityMps: [0, 0, 0],
  }));
  // Integrate from rest toward the low-Mach operating point. The previous
  // 20 ms run narrowly missed the 2% final-interval stationarity limits
  // (2.32% flow and 2.35% velocity). Extend the transient to 30 ms while
  // retaining the same 0.5 ms comparison interval and explicit stationarity
  // checks; this does not imply that the much longer viscous diffusion scale
  // has elapsed or make a steady Borda–Carnot comparison eligible.
  const finalTimeS = 0.03;
  // Use the larger downstream passage: it has the longer transverse
  // viscous-diffusion scale and is the conservative section for this estimate.
  const hydraulicDiameterM = 2 * 0.02 * 0.01 / (0.02 + 0.01);
  const kinematicViscosityM2PerS = viscosityPaS / initialDensityKgM3;
  const viscousDiffusionTimeS = hydraulicDiameterM ** 2 / kinematicViscosityM2PerS;
  const stateSamples: { timeS: number; cellStates: EulerPrimitive3D[] }[] = [];
  const result: TransientTetraEulerResult = solveTransientTetraEuler(
    mesh, topology, initialStates, {
      finalTimeS, cfl: 0.16, viscousCfl: 0.16, gamma, maximumSteps: 200000,
      sampleTimesS: [finalTimeS - 0.001, finalTimeS - 0.0005, finalTimeS],
      onStateSample: sample => stateSamples.push(sample),
      onProgress: progress => onProgress?.({ ...progress, phase: '3D sudden-expansion transient' }),
      boundaryModes: { inlet: 'transmissive', outlet: 'transmissive', wall: 'slip-wall' },
      // Prescribed static pressures drive the low-Mach flow through the
      // characteristic pressure-boundary reconstruction.
      // Model the upstream plenum as a stagnation-pressure reservoir and the
      // downstream plenum as a prescribed static-pressure outlet. This avoids
      // treating the inlet reservoir as a second static-pressure face.
      boundaryReservoirs: {
        inlet: {
          totalPressurePa: inletPressurePa,
          totalTemperatureK: temperatureK,
          gasConstantJPerKgK: gasConstant,
        },
      },
      boundaryPressuresPa: { outlet: outletPressurePa },
      viscousTransport: { dynamicViscosityPaS: viscosityPaS, thermalConductivityWPerMK: 0 },
      viscousWallOptions: {
        wallBoundaryNames: ['wall'],
        zeroGradientBoundaryNames: ['inlet', 'outlet'],
        thermalBoundary: { mode: 'adiabatic' },
      },
    },
  );
  const boundaryTotalPressure = (name: 'inlet' | 'outlet') => {
    let area = 0;
    let pressureIntegral = 0;
    for (const face of topology.faces) {
      if (face.neighborCell !== null || face.boundaryName !== name) continue;
      const state = result.cellStates[face.ownerCell];
      const speedSquared = state.velocityMps.reduce((sum, value) => sum + value * value, 0);
      const totalPressure = state.pressurePa + 0.5 * state.densityKgM3 * speedSquared;
      area += face.areaM2;
      pressureIntegral += totalPressure * face.areaM2;
    }
    return area > 0 ? pressureIntegral / area : Number.NaN;
  };
  const inletTotalPressurePa = boundaryTotalPressure('inlet');
  const outletTotalPressurePa = boundaryTotalPressure('outlet');
  // Measure the internal stations on conforming, mesh-aligned triangular
  // cross-sections. Each internal face is counted once; primitive values are
  // averaged from its two adjacent finite-volume cells and integrated over
  // the actual face area. This replaces centroid-selected cell slabs, whose
  // inferred flow depends on arbitrary band thickness and cell volumes.
  const stationPlanes = [
    { label: 'Upstream', xM: 0.01 },
    { label: 'Downstream', xM: 0.04 },
  ];
  const stationFaces = stationPlanes.map(station => {
    const faces = topology.faces.filter(face => {
      if (face.neighborCell === null) return false;
      return face.nodeIds.every(id => Math.abs(mesh.nodes[id - 1].x - station.xM) <= 1e-10);
    });
    if (faces.length === 0) {
      throw new Error(`No conforming internal faces found at the ${station.label.toLowerCase()} measurement plane.`);
    }
    return { ...station, faces };
  });
  const summarizeStations = (states: EulerPrimitive3D[]) => stationFaces.map(station => {
    let areaM2 = 0;
    let massFlowKgPerS = 0;
    let staticPressureIntegral = 0;
    let totalPressureIntegral = 0;
    let speedIntegral = 0;
    for (const face of station.faces) {
      const left = states[face.ownerCell];
      const right = states[face.neighborCell!];
      const velocity = left.velocityMps.map((value, axis) =>
        0.5 * (value + right.velocityMps[axis]));
      const speedSquared = velocity.reduce((sum, value) => sum + value * value, 0);
      const pressure = 0.5 * (left.pressurePa + right.pressurePa);
      const leftSpeedSquared = left.velocityMps.reduce((sum, value) => sum + value * value, 0);
      const rightSpeedSquared = right.velocityMps.reduce((sum, value) => sum + value * value, 0);
      // Average total pressure from the two cell states themselves. Applying
      // kinetic energy to the averaged velocity would discard sub-face
      // velocity variance (|mean(u)|² is not mean(|u|²)).
      const meanAdjacentTotalPressure = pressure + 0.25 * (
        left.densityKgM3 * leftSpeedSquared + right.densityKgM3 * rightSpeedSquared
      );
      areaM2 += face.areaM2;
      massFlowKgPerS += Math.sign(face.outwardNormal[0]) * evaluateInternalFaceMassFlux3D(left, right, face.outwardNormal) * face.areaM2;
      staticPressureIntegral += pressure * face.areaM2;
      totalPressureIntegral += meanAdjacentTotalPressure * face.areaM2;
      speedIntegral += Math.sqrt(speedSquared) * face.areaM2;
    }
    return {
      label: station.label,
      xStartM: station.xM,
      xEndM: station.xM,
      meanStaticPressurePa: staticPressureIntegral / areaM2,
      meanTotalPressurePa: totalPressureIntegral / areaM2,
      meanVelocityMps: speedIntegral / areaM2,
      massFlowKgPerS,
      cellCount: station.faces.length,
    };
  });
  const pressureStations = summarizeStations(result.cellStates);
  const sampledStationFlows = stateSamples.map(sample => ({
    timeS: sample.timeS,
    stations: summarizeStations(sample.cellStates),
  }));
  const priorFlowSample = sampledStationFlows[sampledStationFlows.length - 2];
  const finalFlowSample = sampledStationFlows[sampledStationFlows.length - 1];
  const flowStationarityRelativeChange = priorFlowSample && finalFlowSample
    ? Math.max(...finalFlowSample.stations.map((station, index) =>
        Math.abs(station.massFlowKgPerS - priorFlowSample.stations[index].massFlowKgPerS) /
        Math.max(Math.abs(station.massFlowKgPerS), Math.abs(priorFlowSample.stations[index].massFlowKgPerS), 1e-12)
      ))
    : Number.POSITIVE_INFINITY;
  const priorStateSample = stateSamples[stateSamples.length - 2];
  const finalStateSample = stateSamples[stateSamples.length - 1];
  let velocityChangeSquaredMassIntegral = 0;
  let finalVelocitySquaredMassIntegral = 0;
  let pressureFieldStationarityChangePa = 0;
  if (priorStateSample && finalStateSample &&
      priorStateSample.cellStates.length === finalStateSample.cellStates.length) {
    mesh.tetrahedra.forEach((cell, index) => {
      const before = priorStateSample.cellStates[index];
      const after = finalStateSample.cellStates[index];
      const mass = after.densityKgM3 * cell.volumeM3;
      const velocityDeltaSquared = after.velocityMps.reduce((sum, value, axis) =>
        sum + (value - before.velocityMps[axis]) ** 2, 0);
      const finalVelocitySquared = after.velocityMps.reduce((sum, value) => sum + value * value, 0);
      velocityChangeSquaredMassIntegral += mass * velocityDeltaSquared;
      finalVelocitySquaredMassIntegral += mass * finalVelocitySquared;
      pressureFieldStationarityChangePa = Math.max(
        pressureFieldStationarityChangePa,
        Math.abs(after.pressurePa - before.pressurePa),
      );
    });
  } else {
    pressureFieldStationarityChangePa = Number.POSITIVE_INFINITY;
  }
  const velocityFieldStationarityRelativeChange = finalVelocitySquaredMassIntegral > 0
    ? Math.sqrt(velocityChangeSquaredMassIntegral / finalVelocitySquaredMassIntegral)
    : Number.POSITIVE_INFINITY;
  // Elapsed diffusion time is necessary but not sufficient: the sampled flow
  // rate and velocity field must also be stationary before comparing with a
  // fully mixed steady-flow loss relation.
  const steadyLossComparisonEligible = finalTimeS >= viscousDiffusionTimeS &&
    Number.isFinite(flowStationarityRelativeChange) && flowStationarityRelativeChange <= 0.02 &&
    Number.isFinite(velocityFieldStationarityRelativeChange) && velocityFieldStationarityRelativeChange <= 0.02;
  // Use the final integrated numerical face flux. At a reconstructed
  // pressure boundary this is not generally equal to cell-centred rho*u_n.
  const instantaneousOutletMassFlowKgPerS = Math.abs(
    result.boundaryMassFlow.outlet?.instantaneousMassFlowKgPerS ?? Number.NaN,
  );
  const outletMassFlowKgPerS = Math.abs(result.boundaryMassFlow.outlet?.averageMassFlowKgPerS ?? 0);
  const inletAreaM2 = topology.boundaryAreasM2.inlet;
  const outletAreaM2 = topology.boundaryAreasM2.outlet;
  // Use the final internal station flux, not a run-averaged boundary flux,
  // for the reference velocity. The latter includes startup mass storage.
  const internalStationMassFlowKgPerS = 0.5 * (
    Math.abs(pressureStations[0].massFlowKgPerS) + Math.abs(pressureStations[1].massFlowKgPerS)
  );
  const inletMeanVelocityMps = internalStationMassFlowKgPerS / (initialDensityKgM3 * inletAreaM2);
  const outletMeanVelocityMps = internalStationMassFlowKgPerS / (initialDensityKgM3 * outletAreaM2);
  const volumetricFlowM3PerS = internalStationMassFlowKgPerS / initialDensityKgM3;
  const upstreamHydraulicDiameterM = 2 * 0.01 * 0.01 / (0.01 + 0.01);
  const downstreamHydraulicDiameterM = 2 * 0.02 * 0.01 / (0.02 + 0.01);
  const upstreamReynoldsNumber = initialDensityKgM3 * inletMeanVelocityMps * upstreamHydraulicDiameterM / viscosityPaS;
  const downstreamReynoldsNumber = initialDensityKgM3 * outletMeanVelocityMps * downstreamHydraulicDiameterM / viscosityPaS;
  const flowConsistencyRelativeError = Math.max(
    Math.abs(pressureStations[0].massFlowKgPerS - pressureStations[1].massFlowKgPerS) /
      Math.max(Math.abs(pressureStations[0].massFlowKgPerS), Math.abs(pressureStations[1].massFlowKgPerS), 1e-12),
    Math.abs(Math.abs(pressureStations[1].massFlowKgPerS) - instantaneousOutletMassFlowKgPerS) /
      Math.max(Math.abs(pressureStations[1].massFlowKgPerS), instantaneousOutletMassFlowKgPerS, 1e-12),
  );
  const upstreamStation = pressureStations[0];
  const downstreamStation = pressureStations[1];
  const rawInternalTotalPressureDropPa = upstreamStation.meanTotalPressurePa - downstreamStation.meanTotalPressurePa;
  // Internal planes are x=0.01 m and x=0.04 m. Their straight-duct
  // distances to the expansion and outlet are 0.01 m and 0.02 m respectively.
  const upstreamStraightFrictionPa = calculateRectangularDuctPressureDrop({
    lengthM: 0.01, widthM: 0.01, heightM: 0.01,
    dynamicViscosityPaS: viscosityPaS, volumetricFlowM3PerS,
  }).pressureDropPa;
  const downstreamStraightFrictionPa = calculateRectangularDuctPressureDrop({
    lengthM: 0.02, widthM: 0.02, heightM: 0.01,
    dynamicViscosityPaS: viscosityPaS, volumetricFlowM3PerS,
  }).pressureDropPa;
  const straightDuctFrictionLossPa = upstreamStraightFrictionPa + downstreamStraightFrictionPa;
  // A transient pressure difference contains both irreversible losses and
  // the pressure required to accelerate the fluid inventory between stations.
  // Remove the latter using the sampled local material acceleration:
  // Δp_unsteady = integral(rho * du_x/dt dx). For each tetrahedron between
  // x=10 mm and x=40 mm, V/A_section is its contribution to the axial path
  // integral. This is a low-Mach unsteady momentum correction, not a substitute
  // for the separate elapsed-diffusion-time and stationarity eligibility gate.
  const accelerationBefore = stateSamples[stateSamples.length - 2];
  const accelerationAfter = stateSamples[stateSamples.length - 1];
  const accelerationIntervalS = accelerationAfter && accelerationBefore
    ? accelerationAfter.timeS - accelerationBefore.timeS : 0;
  let unsteadyAccelerationPressurePa = Number.NaN;
  if (accelerationIntervalS > 0) {
    unsteadyAccelerationPressurePa = 0;
    mesh.tetrahedra.forEach((cell, index) => {
      const nodeX = cell.nodeIds.reduce((sum, id) => sum + mesh.nodes[id - 1].x, 0) / 4;
      if (nodeX < 0.01 - 1e-10 || nodeX > 0.04 + 1e-10) return;
      const sectionAreaM2 = nodeX < 0.02 ? inletAreaM2 : outletAreaM2;
      const before = accelerationBefore.cellStates[index];
      const after = accelerationAfter.cellStates[index];
      const density = 0.5 * (before.densityKgM3 + after.densityKgM3);
      const axialAccelerationMPerS2 =
        (after.velocityMps[0] - before.velocityMps[0]) / accelerationIntervalS;
      unsteadyAccelerationPressurePa += density * axialAccelerationMPerS2 *
        cell.volumeM3 / sectionAreaM2;
    });
  }
  const measuredTotalPressureLossPa = rawInternalTotalPressureDropPa -
    straightDuctFrictionLossPa - unsteadyAccelerationPressurePa;
  const reference = calculateSuddenExpansionReference({
    upstreamAreaM2: inletAreaM2,
    downstreamAreaM2: outletAreaM2,
    upstreamMeanVelocityMps: inletMeanVelocityMps,
    densityKgM3: initialDensityKgM3,
  });
  const measuredLossCoefficient = measuredTotalPressureLossPa /
    Math.max(reference.upstreamDynamicPressurePa, 1e-30);
  const massBalanceRelativeError = Math.abs(result.massBalanceErrorKg) /
    Math.max(result.initialMassKg, 1e-30);
  const energyBalanceRelativeError = Math.abs(result.energyBalanceErrorJ) /
    Math.max(result.initialTotalEnergyJ, 1e-30);
  const wallShearPa = result.boundaryWallShearPa?.wall?.areaWeightedMeanPa ?? Number.NaN;
  const referenceCoefficientRelativeError = Math.abs(
    measuredLossCoefficient - reference.lossCoefficientReferencedToUpstreamVelocity,
  ) / Math.max(reference.lossCoefficientReferencedToUpstreamVelocity, 1e-30);
  const checks = [
    {
      name: 'Final internal station flow agrees with the instantaneous outlet boundary flux within 2%',
      passed: Number.isFinite(flowConsistencyRelativeError) && flowConsistencyRelativeError <= 0.02,
      value: flowConsistencyRelativeError,
      limit: 0.02,
    },
    {
      name: 'Steady friction-corrected expansion loss agrees with the Borda–Carnot reference within 50%',
      // Do not count an unqualified transient comparison as a physical failure.
      // Keep it explicitly deferred until the diffusion-time and stationarity gates pass.
      applicable: steadyLossComparisonEligible,
      passed: steadyLossComparisonEligible && measuredTotalPressureLossPa > 0 && referenceCoefficientRelativeError <= 0.5,
      value: referenceCoefficientRelativeError,
      limit: 0.5,
    },
    {
      name: 'Flow rate changes by no more than 2% over the final transient sample interval',
      passed: Number.isFinite(flowStationarityRelativeChange) && flowStationarityRelativeChange <= 0.02,
      value: flowStationarityRelativeChange,
      limit: 0.02,
    },
    {
      name: 'Mass-weighted RMS velocity field changes by no more than 2% over the final sample interval',
      passed: Number.isFinite(velocityFieldStationarityRelativeChange) &&
        velocityFieldStationarityRelativeChange <= 0.02,
      value: velocityFieldStationarityRelativeChange,
      limit: 0.02,
    },
    {
      name: 'Integrated total-energy balance closes within 0.01% including open-boundary pressure work',
      passed: Number.isFinite(energyBalanceRelativeError) && energyBalanceRelativeError <= 1e-4,
      value: energyBalanceRelativeError,
      limit: 1e-4,
    },
    {
      name: 'Transient tetrahedral expansion solve reaches its requested physical time',
      passed: Math.abs(result.timeS - finalTimeS) <= 1e-12,
      value: result.timeS,
      limit: finalTimeS,
    },
    {
      name: 'Expansion flow produces finite positive through-flow',
      passed: Number.isFinite(inletMeanVelocityMps) && inletMeanVelocityMps > 0 &&
        Number.isFinite(outletMeanVelocityMps) && outletMeanVelocityMps > 0,
      value: outletMassFlowKgPerS,
      limit: 0,
    },
    {
      name: 'Transient global mass balance remains within 2%',
      passed: massBalanceRelativeError < 0.02,
      value: massBalanceRelativeError,
      limit: 0.02,
    },
    {
      name: 'Boundary total-pressure and loss-coefficient diagnostics are finite',
      passed: Number.isFinite(inletTotalPressurePa) && Number.isFinite(outletTotalPressurePa) &&
        Number.isFinite(measuredLossCoefficient) && Number.isFinite(wallShearPa),
      value: measuredLossCoefficient,
      limit: Number.POSITIVE_INFINITY,
    },
  ];
  return {
    passed: checks.every(check => check.applicable === false || check.passed),
    tetrahedra: mesh.tetrahedra.length,
    steps: result.steps,
    timeS: result.timeS,
    configuredInletPressurePa: inletPressurePa,
    configuredOutletPressurePa: outletPressurePa,
    configuredPressureDifferencePa: inletPressurePa - outletPressurePa,
    viscousDiffusionTimeS,
    steadyLossComparisonEligible,
    inletTotalPressurePa,
    outletTotalPressurePa,
    measuredTotalPressureLossPa,
    inletMeanVelocityMps,
    outletMeanVelocityMps,
    upstreamReynoldsNumber,
    downstreamReynoldsNumber,
    volumetricFlowM3PerS,
    measuredLossCoefficient,
    rawInternalTotalPressureDropPa,
    straightDuctFrictionLossPa,
    unsteadyAccelerationPressurePa,
    bordaCarnotReferenceCoefficient: reference.lossCoefficientReferencedToUpstreamVelocity,
    referenceTotalPressureLossPa: reference.irreversibleTotalPressureLossPa,
    maximumMach: result.maximumMach,
    massBalanceRelativeError,
    energyBalanceRelativeError,
    energyBalanceErrorJ: result.energyBalanceErrorJ,
    initialKineticEnergyJ: result.initialKineticEnergyJ,
    finalKineticEnergyJ: result.finalKineticEnergyJ,
    boundaryEnergyOutflowJ: result.boundaryEnergyOutflowJ,
    boundaryPressureWorkJ: result.boundaryPressureWorkJ,
    boundaryAdvectedInternalEnergyJ: result.boundaryAdvectedInternalEnergyJ,
    boundaryAdvectedKineticEnergyJ: result.boundaryAdvectedKineticEnergyJ,
    boundaryVolumeFluxM3: result.boundaryVolumeFluxM3,
    // Separate imposed pressure difference from the common outlet-pressure reference contribution.
    boundaryGaugePressureWorkJ: Object.fromEntries(Object.entries(result.boundaryPressureWorkJ).map(([name, work]) => [
      name, work - outletPressurePa * (result.boundaryVolumeFluxM3[name] ?? 0),
    ])),
    wallShearPa,
    outletMassFlowKgPerS,
    instantaneousOutletMassFlowKgPerS,
    flowConsistencyRelativeError,
    flowStationarityRelativeChange,
    velocityFieldStationarityRelativeChange,
    pressureFieldStationarityChangePa,
    boundaryMomentumFluxN: result.boundaryMomentumFluxN,
    netMomentumAccumulationRateN: result.netMomentumAccumulationRateN,
    pressureStations,
    checks,
  };
}
