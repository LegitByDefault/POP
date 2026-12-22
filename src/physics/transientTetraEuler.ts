import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshFiniteVolumeTopology } from './gmshFluidMesh';
import {
  buildTetraWallGradientStencils3D,
  reconstructPrimitiveGradients3D,
  assembleTetraViscousFaceFluxes3D,
  computeViscousTimeStepLimit3D,
  type LaminarTransportProperties,
  type TetraWallGradientOptions3D,
} from './tetraNavierStokes';
import {
  primitiveToConserved3D,
  rusanovEulerFlux3D,
  slau2EulerFlux3D,
  physicalNormalFlux3D,
  validateSlau2EulerFlux3D,
  type EulerConserved3D,
  type EulerPrimitive3D,
} from './tetraEuler';

export type TetraBoundaryMode = 'transmissive' | 'slip-wall';
export type TransientTetraEulerOptions = {
  finalTimeS: number;
  cfl?: number;
  gamma?: number;
  boundaryModes?: Record<string, TetraBoundaryMode>;
  boundaryStates?: Record<string, EulerPrimitive3D>;
  /** Pressure-only open boundary: extrapolate interior density/velocity and impose static pressure. */
  boundaryPressuresPa?: Record<string, number>;
  /** Subsonic reservoir boundary: prescribe stagnation pressure and temperature; retain the outgoing interior acoustic characteristic. */
  boundaryReservoirs?: Record<string, { totalPressurePa: number; totalTemperatureK: number; gasConstantJPerKgK?: number }>;
  maximumSteps?: number;
  /** Opt-in constant-property laminar Navier–Stokes transport. Omit to retain inviscid Euler. */
  viscousTransport?: LaminarTransportProperties;
  viscousWallOptions?: TetraWallGradientOptions3D;
  viscousCfl?: number;
  /** Optional progress callback; invoked periodically during long integrations. */
  onProgress?: (progress: { timeS: number; finalTimeS: number; steps: number; maximumSteps: number }) => void;
  /** Exact physical times at which immutable cell-state snapshots are emitted. */
  sampleTimesS?: number[];
  /** Receives cell-centred states at each requested sample time. */
  onStateSample?: (sample: { timeS: number; cellStates: EulerPrimitive3D[] }) => void;
  /** Resume from a validated step-boundary checkpoint. Initial states still define the run's original mass/energy reference. */
  resumeFrom?: TransientTetraEulerCheckpoint;
  /** Emits a complete solver checkpoint at the configured checkpoint interval before final time. */
  onCheckpoint?: (checkpoint: TransientTetraEulerCheckpoint) => void;
  /** Step interval for checkpoint snapshots; defaults to 1000 to limit clone/storage overhead. */
  checkpointEverySteps?: number;
};
export type TransientTetraEulerCheckpoint = {
  /** Fingerprint of mesh topology, initial state, and physical/numerical run settings. */
  runSignature: string;
  /** Current physical state at a completed SSP-RK2 step boundary. */
  timeS: number;
  steps: number;
  cellStates: EulerPrimitive3D[];
  nextSampleIndex: number;
  /** Previously emitted samples, retained so a resumed caller can rebuild its diagnostics. */
  completedSamples: { timeS: number; cellStates: EulerPrimitive3D[] }[];
  netBoundaryMassOutflowKg: number;
  netBoundaryEnergyOutflowJ: number;
  integratedBoundaryEnergyOutflowJ: Record<string, number>;
  integratedBoundaryPressureWorkJ: Record<string, number>;
  integratedBoundaryAdvectedInternalEnergyJ: Record<string, number>;
  integratedBoundaryAdvectedKineticEnergyJ: Record<string, number>;
  integratedBoundaryVolumeFluxM3: Record<string, number>;
  integratedBoundaryMassOutflowKg: Record<string, number>;
  maximumWaveSpeedMps: number;
  maximumViscousMomentumFluxMagnitude: number;
  minimumViscousTimeStepS: number;
};
export type TransientTetraEulerResult = {
  cellStates: EulerPrimitive3D[];
  timeS: number;
  steps: number;
  minimumDensityKgM3: number;
  minimumPressurePa: number;
  maximumMach: number;
  initialMassKg: number;
  finalMassKg: number;
  massChangeKg: number;
  netBoundaryMassOutflowKg: number;
  /** Final minus initial mass plus integrated outward boundary mass; zero is conservative. */
  massBalanceErrorKg: number;
  initialTotalEnergyJ: number;
  finalTotalEnergyJ: number;
  initialKineticEnergyJ: number;
  finalKineticEnergyJ: number;
  netBoundaryEnergyOutflowJ: number;
  boundaryEnergyOutflowJ: Record<string, number>;
  /** Time-integrated prescribed static-pressure work at pressure boundaries, positive outward (J). */
  boundaryPressureWorkJ: Record<string, number>;
  /** Time-integrated advected internal and kinetic energy fluxes, positive outward (J). */
  boundaryAdvectedInternalEnergyJ: Record<string, number>;
  boundaryAdvectedKineticEnergyJ: Record<string, number>;
  /** Time-integrated outward volumetric boundary flux, positive outward (m³). */
  boundaryVolumeFluxM3: Record<string, number>;
  /** Final minus initial total energy plus time-integrated outward Euler and viscous energy flux. */
  energyBalanceErrorJ: number;
  maximumWaveSpeedMps: number;
  /** Final adjacent-cell static-pressure summaries by named exterior boundary. */
  boundaryPressurePa: Record<string, { areaM2: number; areaWeightedMeanPa: number; minimumPa: number; maximumPa: number; faceCount: number }>;
  /** Time-integrated outward mass flow and its simulation-time average, grouped by exterior boundary. */
  boundaryMassFlow: Record<string, { areaM2: number; netMassOutflowKg: number; averageMassFlowKgPerS: number; instantaneousMassFlowKgPerS: number; faceCount: number }>;
  /** Area-weighted and peak tangential viscous traction on each named solid wall, in Pa. */
  boundaryWallShearPa?: Record<string, { areaM2: number; areaWeightedMeanPa: number; maximumPa: number; faceCount: number }>;
  /** Present only when constant-property laminar transport is enabled. */
  viscousTimeStepLimitS?: number;
  maximumViscousMomentumFluxMagnitude?: number;
  /** Final outward Euler and viscous momentum-flux budgets, grouped by exterior boundary (N). */
  boundaryMomentumFluxN: { euler: Record<string, [number, number, number]>; viscous: Record<string, [number, number, number]> };
  /** Net fluid momentum accumulation rate, -sum(cell conservative momentum residuals), in N. */
  netMomentumAccumulationRateN: [number, number, number];
};

const DEFAULT_GAMMA = 1.4;
/**
 * Returns the mass component of the solver's SLAU2 numerical flux through an
 * oriented internal face. Positive values flow outward from the left state.
 * This keeps internal diagnostic planes consistent with the actual convective
 * flux used by the finite-volume residual assembly.
 */
export function evaluateInternalFaceMassFlux3D(
  left: EulerPrimitive3D,
  right: EulerPrimitive3D,
  outwardNormal: [number, number, number],
  gamma = DEFAULT_GAMMA,
): number {
  return slau2EulerFlux3D(left, right, outwardNormal, gamma).flux[0];
}
const cloneState = (state: EulerPrimitive3D): EulerPrimitive3D => ({
  densityKgM3: state.densityKgM3,
  velocityMps: [...state.velocityMps] as [number, number, number],
  pressurePa: state.pressurePa,
});

function transientRunSignature(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  initialStates: EulerPrimitive3D[],
  input: TransientTetraEulerOptions,
  gamma: number,
  cfl: number,
  maximumSteps: number,
): string {
  const stableRecord = (value: Record<string, unknown> | undefined) =>
    Object.fromEntries(Object.entries(value ?? {}).sort(([a], [b]) => a.localeCompare(b)));
  const payload = JSON.stringify({
    nodes: mesh.nodes,
    tetrahedra: mesh.tetrahedra,
    faces: topology.faces,
    cellFaceIndices: topology.cellFaceIndices,
    cellFaceOrientations: topology.cellFaceOrientations,
    initialStates,
    finalTimeS: input.finalTimeS,
    gamma,
    cfl,
    maximumSteps,
    boundaryModes: stableRecord(input.boundaryModes),
    boundaryStates: stableRecord(input.boundaryStates),
    boundaryPressuresPa: stableRecord(input.boundaryPressuresPa),
    boundaryReservoirs: stableRecord(input.boundaryReservoirs),
    viscousTransport: input.viscousTransport ?? null,
    viscousWallOptions: input.viscousWallOptions ?? null,
    viscousCfl: input.viscousCfl ?? null,
    sampleTimesS: input.sampleTimesS ?? [],
  });
  let hash = 2166136261;
  for (let index = 0; index < payload.length; index++) {
    hash ^= payload.charCodeAt(index);
    hash = Math.imul(hash, 16777619);
  }
  return (hash >>> 0).toString(16).padStart(8, '0') + ':' + payload.length.toString(16);
}

function conservedToPrimitive(u: EulerConserved3D, gamma: number): EulerPrimitive3D {
  const [rho, mx, my, mz, energy] = u;
  if (![rho, mx, my, mz, energy].every(Number.isFinite) || rho <= 0) {
    throw new Error('Transient 3D Euler update produced a non-finite or non-positive density.');
  }
  const velocity: [number, number, number] = [mx / rho, my / rho, mz / rho];
  const kinetic = 0.5 * rho * velocity.reduce((sum, value) => sum + value * value, 0);
  const pressure = (gamma - 1) * (energy - kinetic);
  if (!Number.isFinite(pressure) || pressure <= 0) {
    throw new Error('Transient 3D Euler update produced non-positive pressure; reduce the time step or improve the mesh.');
  }
  return { densityKgM3: rho, velocityMps: velocity, pressurePa: pressure };
}

/**
 * Exact inviscid impermeable-wall flux. A reflected-state Rusanov flux adds
 * an acoustic penalty proportional to rho*c*u_normal at low Mach numbers;
 * that is not a physical wall traction and can overwhelm the dynamic pressure.
 */
function slipWallEulerFlux3D(
  state: EulerPrimitive3D,
  normal: [number, number, number],
): EulerConserved3D {
  return [
    0,
    state.pressurePa * normal[0],
    state.pressurePa * normal[1],
    state.pressurePa * normal[2],
    0,
  ];
}

/**
 * Isentropic subsonic static-pressure boundary reconstruction. The prescribed
 * pressure sets the incoming acoustic characteristic while the outgoing
 * Riemann invariant is taken from the interior. Density follows the interior
 * entropy and tangential velocity is extrapolated. This creates the physically
 * required normal mass flux; merely replacing pressure traction while copying
 * interior velocity cannot drive a quiescent pressure-boundary flow.
 */
export function subsonicPressureBoundaryState3D(
  interior: EulerPrimitive3D,
  outwardNormal: [number, number, number],
  pressurePa: number,
  gamma = DEFAULT_GAMMA,
): EulerPrimitive3D {
  const norm = Math.hypot(...outwardNormal);
  if (![interior.densityKgM3, interior.pressurePa, pressurePa, gamma, norm,
    ...interior.velocityMps, ...outwardNormal].every(Number.isFinite) ||
    interior.densityKgM3 <= 0 || interior.pressurePa <= 0 || pressurePa <= 0 ||
    gamma <= 1 || Math.abs(norm - 1) > 1e-8) {
    throw new RangeError('Subsonic pressure boundary requires positive finite states and a unit outward normal.');
  }
  const pressureRatio = pressurePa / interior.pressurePa;
  const density = interior.densityKgM3 * pressureRatio ** (1 / gamma);
  const soundInterior = Math.sqrt(gamma * interior.pressurePa / interior.densityKgM3);
  const soundBoundary = soundInterior * pressureRatio ** ((gamma - 1) / (2 * gamma));
  const normalInterior = interior.velocityMps.reduce(
    (sum, value, axis) => sum + value * outwardNormal[axis], 0,
  );
  const normalBoundary = normalInterior +
    2 * (soundInterior - soundBoundary) / (gamma - 1);
  const velocity: [number, number, number] = [
    interior.velocityMps[0] + (normalBoundary - normalInterior) * outwardNormal[0],
    interior.velocityMps[1] + (normalBoundary - normalInterior) * outwardNormal[1],
    interior.velocityMps[2] + (normalBoundary - normalInterior) * outwardNormal[2],
  ];
  return { densityKgM3: density, pressurePa, velocityMps: velocity };
}

/**
 * Reconstruct a subsonic inflow state from a quiescent gas reservoir.
 * Reservoir entropy and stagnation enthalpy set incoming characteristics;
 * the outgoing acoustic Riemann invariant is extrapolated from the interior.
 * The returned state preserves the interior tangential velocity.
 */
export function subsonicReservoirBoundaryState3D(
  interior: EulerPrimitive3D,
  outwardNormal: [number, number, number],
  totalPressurePa: number,
  totalTemperatureK: number,
  gamma = DEFAULT_GAMMA,
  gasConstantJPerKgK = 287.05,
): EulerPrimitive3D {
  const norm = Math.hypot(...outwardNormal);
  if (![interior.densityKgM3, interior.pressurePa, totalPressurePa, totalTemperatureK,
    gasConstantJPerKgK, gamma, norm, ...interior.velocityMps, ...outwardNormal].every(Number.isFinite) ||
    interior.densityKgM3 <= 0 || interior.pressurePa <= 0 || totalPressurePa <= 0 ||
    totalTemperatureK <= 0 || gasConstantJPerKgK <= 0 || gamma <= 1 ||
    Math.abs(norm - 1) > 1e-8) {
    throw new RangeError('Subsonic reservoir boundary requires positive finite thermodynamic properties and a unit normal.');
  }
  const un = interior.velocityMps.reduce((sum, value, axis) => sum + value * outwardNormal[axis], 0);
  const soundInterior = Math.sqrt(gamma * interior.pressurePa / interior.densityKgM3);
  const outgoingInvariant = un + 2 * soundInterior / (gamma - 1);
  const a = 0.5 * (gamma - 1);
  const soundAtMach = (mach: number) =>
    Math.sqrt(gamma * gasConstantJPerKgK * totalTemperatureK / (1 + a * mach * mach));
  const invariantResidual = (mach: number) =>
    -mach * soundAtMach(mach) + 2 * soundAtMach(mach) / (gamma - 1) - outgoingInvariant;
  let low = 0;
  let high = 1;
  const residualAtRest = invariantResidual(low);
  const residualAtSonic = invariantResidual(high);
  // Equal interior/reservoir temperatures make the zero-Mach residual
  // mathematically zero. Permit floating-point roundoff at that endpoint.
  const invariantTolerance = 1e-10 * Math.max(1, Math.abs(outgoingInvariant));
  if (residualAtRest < -invariantTolerance || residualAtSonic > invariantTolerance) {
    throw new RangeError('Interior state is incompatible with a subsonic reservoir inflow; characteristic solution is not subsonic.');
  }
  let mach = 0;
  if (residualAtRest > invariantTolerance) {
    for (let iteration = 0; iteration < 64; iteration++) {
      const middle = 0.5 * (low + high);
      if (invariantResidual(middle) > 0) low = middle;
      else high = middle;
    }
    mach = 0.5 * (low + high);
  }
  const temperature = totalTemperatureK / (1 + a * mach * mach);
  const pressure = totalPressurePa / (1 + a * mach * mach) ** (gamma / (gamma - 1));
  const density = pressure / (gasConstantJPerKgK * temperature);
  const normalVelocity = -mach * soundAtMach(mach);
  const velocity: [number, number, number] = [
    interior.velocityMps[0] + (normalVelocity - un) * outwardNormal[0],
    interior.velocityMps[1] + (normalVelocity - un) * outwardNormal[1],
    interior.velocityMps[2] + (normalVelocity - un) * outwardNormal[2],
  ];
  return { densityKgM3: density, pressurePa: pressure, velocityMps: velocity };
}

/** Deterministic characteristic-reservoir boundary checks. */
export function validateSubsonicReservoirBoundary3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const gamma = 1.4;
  const gasConstant = 287.05;
  const temperatureK = 293.15;
  const pressurePa = 101325;
  const density = pressurePa / (gasConstant * temperatureK);
  const rest: EulerPrimitive3D = { densityKgM3: density, pressurePa, velocityMps: [0, 0, 0] };
  const equilibrium = subsonicReservoirBoundaryState3D(
    rest, [-1, 0, 0], pressurePa, temperatureK, gamma, gasConstant,
  );
  const equilibriumError = Math.max(
    Math.abs(equilibrium.pressurePa - pressurePa) / pressurePa,
    Math.abs(equilibrium.densityKgM3 - density) / density,
    Math.hypot(...equilibrium.velocityMps),
  );
  const driven = subsonicReservoirBoundaryState3D(
    rest, [-1, 0, 0], pressurePa + 100, temperatureK, gamma, gasConstant,
  );
  const drivenOutwardNormal: [number, number, number] = [-1, 0, 0];
  const sound = Math.sqrt(gamma * driven.pressurePa / driven.densityKgM3);
  const mach = Math.hypot(...driven.velocityMps) / sound;
  // A pressure increase at equal reservoir/interior temperature changes the
  // incoming entropy (density) but need not make the reconstructed boundary
  // velocity nonzero. Verify the actual numerical face flux: negative outward
  // mass flux is the physically relevant indication of reservoir-driven inflow.
  const drivenFaceFlux = slau2EulerFlux3D(rest, driven, drivenOutwardNormal, gamma).flux;
  const tangentialError = Math.hypot(driven.velocityMps[1], driven.velocityMps[2]);
  const checks = [
    { name: 'Matched reservoir and interior state produce zero boundary velocity', passed: equilibriumError <= 1e-10, value: equilibriumError, limit: 1e-10 },
    { name: 'Higher reservoir pressure produces subsonic inflow', passed: drivenFaceFlux[0] < 0 && mach < 1, value: drivenFaceFlux[0], limit: 0 },
    { name: 'Reservoir reconstruction preserves tangential velocity', passed: tangentialError <= 1e-12, value: tangentialError, limit: 1e-12 },
    { name: 'Reservoir state remains finite and thermodynamically positive', passed: [driven.densityKgM3, driven.pressurePa, ...driven.velocityMps].every(Number.isFinite) && driven.densityKgM3 > 0 && driven.pressurePa > 0, value: driven.pressurePa, limit: Number.MAX_VALUE },
  ];
  return { passed: checks.every(check => check.passed), checks };
}

function residuals(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  states: EulerPrimitive3D[],
  options: Required<Pick<TransientTetraEulerOptions, 'gamma'>> & Pick<TransientTetraEulerOptions, 'boundaryModes' | 'boundaryStates' | 'boundaryPressuresPa' | 'boundaryReservoirs' | 'viscousTransport' | 'viscousWallOptions'>,
 ): { residual: EulerConserved3D[]; boundaryMassOutflow: number; boundaryMassOutflowByName: Map<string, number>; boundaryEnergyOutflowByName: Map<string, number>; boundaryPressureWorkRateByName: Map<string, number>; boundaryAdvectedInternalEnergyRateByName: Map<string, number>; boundaryAdvectedKineticEnergyRateByName: Map<string, number>; boundaryVolumeFluxRateByName: Map<string, number>; maxWave: number; maxViscousMomentumFlux: number; viscousIntegratedFaceFluxes?: EulerConserved3D[]; boundaryEulerMomentumFluxByName: Map<string, [number, number, number]>; boundaryViscousMomentumFluxByName: Map<string, [number, number, number]> } {
  const residual = states.map(() => [0, 0, 0, 0, 0] as EulerConserved3D);
  let boundaryMassOutflow = 0;
  const boundaryMassOutflowByName = new Map<string, number>();
  const boundaryEnergyOutflowByName = new Map<string, number>();
  const boundaryPressureWorkRateByName = new Map<string, number>();
  const boundaryAdvectedInternalEnergyRateByName = new Map<string, number>();
  const boundaryAdvectedKineticEnergyRateByName = new Map<string, number>();
  const boundaryVolumeFluxRateByName = new Map<string, number>();
  const boundaryEulerMomentumFluxByName = new Map<string, [number, number, number]>();
  const boundaryViscousMomentumFluxByName = new Map<string, [number, number, number]>();
  let maxWave = 0;
  for (const face of topology.faces) {
    const left = states[face.ownerCell];
    let right: EulerPrimitive3D | undefined;
    let isSlipWall = false;
    let pressureBoundaryPa: number | undefined;
    let pressureBoundaryState: EulerPrimitive3D | undefined;
    if (face.neighborCell !== null) {
      right = states[face.neighborCell];
    } else {
      const name = face.boundaryName ?? 'wall';
      const mode = options.boundaryModes?.[name] ?? (name === 'wall' || name === 'piston' ? 'slip-wall' : 'transmissive');
      if (mode === 'slip-wall') {
        isSlipWall = true;
      } else if (options.boundaryReservoirs?.[name] !== undefined) {
        const reservoir = options.boundaryReservoirs[name]!;
        right = subsonicReservoirBoundaryState3D(
          left, face.outwardNormal, reservoir.totalPressurePa, reservoir.totalTemperatureK,
          options.gamma, reservoir.gasConstantJPerKgK,
        );
      } else if (options.boundaryPressuresPa?.[name] !== undefined) {
        pressureBoundaryPa = options.boundaryPressuresPa[name];
        pressureBoundaryState = subsonicPressureBoundaryState3D(
          left, face.outwardNormal, pressureBoundaryPa, options.gamma,
        );
      } else {
        right = options.boundaryStates?.[name] ? options.boundaryStates[name]! : left;
      }
    }
    const evaluated = face.neighborCell !== null
      ? slau2EulerFlux3D(left, right!, face.outwardNormal, options.gamma)
      : isSlipWall
      ? {
          flux: slipWallEulerFlux3D(left, face.outwardNormal),
          maximumWaveSpeedMps: Math.abs(left.velocityMps.reduce(
            (sum, value, axis) => sum + value * face.outwardNormal[axis], 0,
          )) + Math.sqrt(options.gamma * left.pressurePa / left.densityKgM3),
        }
      : pressureBoundaryPa !== undefined
        ? {
            // The characteristic reconstruction already defines the boundary
            // face state. Evaluate its physical Euler flux directly instead of
            // applying a two-state Riemann flux to the reconstructed state.
            flux: physicalNormalFlux3D(pressureBoundaryState!, face.outwardNormal, options.gamma),
            maximumWaveSpeedMps: Math.max(
              Math.abs(left.velocityMps.reduce((sum, value, axis) => sum + value * face.outwardNormal[axis], 0)) +
                Math.sqrt(options.gamma * left.pressurePa / left.densityKgM3),
              Math.abs(pressureBoundaryState!.velocityMps.reduce(
                (sum, value, axis) => sum + value * face.outwardNormal[axis], 0,
              )) + Math.sqrt(options.gamma * pressureBoundaryState!.pressurePa / pressureBoundaryState!.densityKgM3),
            ),
          }
        : rusanovEulerFlux3D(left, right!, face.outwardNormal, options.gamma);
    maxWave = Math.max(maxWave, evaluated.maximumWaveSpeedMps);
    const integrated = evaluated.flux.map(value => value * face.areaM2) as EulerConserved3D;
    if (face.neighborCell === null) {
      const name = face.boundaryName ?? 'wall';
      const sum = boundaryEulerMomentumFluxByName.get(name) ?? [0, 0, 0];
      for (let axis = 0; axis < 3; axis++) sum[axis] += integrated[axis + 1];
      boundaryEulerMomentumFluxByName.set(name, sum);
    }
    for (let component = 0; component < 5; component++) {
      residual[face.ownerCell][component] += integrated[component];
      if (face.neighborCell !== null) residual[face.neighborCell][component] -= integrated[component];
    }
    if (face.neighborCell === null) {
      boundaryMassOutflow += integrated[0];
      const name = face.boundaryName ?? 'wall';
      boundaryMassOutflowByName.set(name, (boundaryMassOutflowByName.get(name) ?? 0) + integrated[0]);
      boundaryEnergyOutflowByName.set(name, (boundaryEnergyOutflowByName.get(name) ?? 0) + integrated[4]);
      // Slip-wall flux is exactly impermeable: its mass, advected energy, and
      // volume flux are zero even when the cell-centred velocity has a
      // nonzero component normal to the geometric face.
      if (!isSlipWall) {
        const normalVelocity = left.velocityMps.reduce((sum, value, axis) => sum + value * face.outwardNormal[axis], 0);
        const speedSquared = left.velocityMps.reduce((sum, value) => sum + value * value, 0);
        if (pressureBoundaryPa !== undefined && pressureBoundaryState) {
          // Keep all advected diagnostics tied to the reconstructed
          // characteristic face state, for either flow direction.
          const massFlow = integrated[0];
          const faceState = pressureBoundaryState;
          const volumeFlow = massFlow / faceState.densityKgM3;
          const faceSpeedSquared = faceState.velocityMps.reduce((sum, value) => sum + value * value, 0);
          boundaryAdvectedInternalEnergyRateByName.set(name,
            (boundaryAdvectedInternalEnergyRateByName.get(name) ?? 0) +
            faceState.pressurePa / ((options.gamma - 1) * faceState.densityKgM3) * massFlow);
          boundaryAdvectedKineticEnergyRateByName.set(name,
            (boundaryAdvectedKineticEnergyRateByName.get(name) ?? 0) +
            0.5 * faceSpeedSquared * massFlow);
          boundaryVolumeFluxRateByName.set(name,
            (boundaryVolumeFluxRateByName.get(name) ?? 0) + volumeFlow);
          boundaryPressureWorkRateByName.set(name,
            (boundaryPressureWorkRateByName.get(name) ?? 0) + pressureBoundaryPa * volumeFlow);
        } else {
          boundaryAdvectedInternalEnergyRateByName.set(name, (boundaryAdvectedInternalEnergyRateByName.get(name) ?? 0) + left.pressurePa / (options.gamma - 1) * normalVelocity * face.areaM2);
          boundaryAdvectedKineticEnergyRateByName.set(name, (boundaryAdvectedKineticEnergyRateByName.get(name) ?? 0) + 0.5 * left.densityKgM3 * speedSquared * normalVelocity * face.areaM2);
          boundaryVolumeFluxRateByName.set(name, (boundaryVolumeFluxRateByName.get(name) ?? 0) + normalVelocity * face.areaM2);
        }
      }
    }
  }
  let maxViscousMomentumFlux = 0;
  let viscousIntegratedFaceFluxes: EulerConserved3D[] | undefined;
  if (options.viscousTransport) {
    const stencils = buildTetraWallGradientStencils3D(
      mesh, topology, states, options.viscousWallOptions,
    );
    const gradients = stencils.map((stencil, cellIndex) => {
      const origin = states[cellIndex];
      const reconstructed = reconstructPrimitiveGradients3D(stencil.centerM, origin, stencil.samples);
      // Viscous stresses require the physical velocity/temperature derivatives,
      // including smooth extrema in a developed duct profile. A monotonicity
      // limiter is appropriate for inviscid face-state reconstruction, but
      // clipping these derivatives suppresses curvature and changes the
      // effective viscous operator (often flattening the centreline profile).
      // Use the full least-squares gradients with explicit wall/open-boundary
      // ghost samples assembled above.
      return reconstructed;
    });
    const viscous = assembleTetraViscousFaceFluxes3D(
      topology, states, gradients, options.viscousTransport, {
        ...options.viscousWallOptions,
        // The face-flux kernel needs the actual owner-cell centroids to enforce
        // the no-slip normal derivative at each individual wall face. The
        // reflected ghost samples above still supply the tangential gradient.
        cellCentersM: stencils.map(stencil => stencil.centerM),
      },
    );
    viscous.cellResiduals.forEach((cellResidual, cell) => {
      for (let component = 0; component < 5; component++) residual[cell][component] += cellResidual[component];
    });
    maxViscousMomentumFlux = viscous.maximumViscousMomentumFluxMagnitude;
    viscousIntegratedFaceFluxes = viscous.integratedFaceFluxes;
    topology.faces.forEach((face, index) => {
      if (face.neighborCell !== null) return;
      const flux = viscous.integratedFaceFluxes[index];
      if (!flux) return;
      const name = face.boundaryName ?? 'wall';
      const sum = boundaryViscousMomentumFluxByName.get(name) ?? [0, 0, 0];
      for (let axis = 0; axis < 3; axis++) sum[axis] += flux[axis + 1];
      boundaryViscousMomentumFluxByName.set(name, sum);
      boundaryEnergyOutflowByName.set(name, (boundaryEnergyOutflowByName.get(name) ?? 0) + flux[4]);
    });
  }
  if (mesh.tetrahedra.length !== states.length) throw new Error('Mesh and flow-state cell counts differ.');
  return { residual, boundaryMassOutflow, boundaryMassOutflowByName, boundaryEnergyOutflowByName, boundaryPressureWorkRateByName, boundaryAdvectedInternalEnergyRateByName, boundaryAdvectedKineticEnergyRateByName, boundaryVolumeFluxRateByName, maxWave, maxViscousMomentumFlux, viscousIntegratedFaceFluxes, boundaryEulerMomentumFluxByName, boundaryViscousMomentumFluxByName };
}

function advance(
  states: EulerPrimitive3D[],
  volumes: number[],
  residual: EulerConserved3D[],
  dt: number,
  gamma: number,
): EulerPrimitive3D[] {
  return states.map((state, cell) => {
    const u = primitiveToConserved3D(state, gamma);
    const updated = u.map((value, component) => value - dt * residual[cell][component] / volumes[cell]) as EulerConserved3D;
    return conservedToPrimitive(updated, gamma);
  });
}

/**
 * First-order spatial Rusanov flux with SSP-RK2 time integration on a fixed
 * tetrahedral control-volume mesh. Walls and piston-tagged faces default to
 * inviscid slip walls; inlet/outlet default to transmissive boundaries.
 * This is inviscid Euler: no viscous wall shear, heat transfer, moving mesh,
 * or piston motion is represented.
 */
export function solveTransientTetraEuler(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  initialStates: EulerPrimitive3D[],
  input: TransientTetraEulerOptions,
): TransientTetraEulerResult {
  const reservoirValidation = validateSubsonicReservoirBoundary3D();
  if (!reservoirValidation.passed) {
    const failed = reservoirValidation.checks.filter(check => !check.passed).map(check => check.name).join('; ');
    throw new Error(`Subsonic reservoir boundary self-check failed: ${failed}`);
  }
  const fluxValidation = validateSlau2EulerFlux3D();
  if (!fluxValidation.passed) {
    const failed = fluxValidation.checks.filter(check => !check.passed).map(check => check.name).join('; ');
    throw new Error(`SLAU2 Euler flux self-check failed: ${failed}`);
  }
  const gamma = input.gamma ?? DEFAULT_GAMMA;
  const cfl = input.cfl ?? 0.2;
  const maximumSteps = input.maximumSteps ?? 200000;
  const checkpointEverySteps = input.checkpointEverySteps ?? Math.min(1000, maximumSteps);
  const runSignature = transientRunSignature(mesh, topology, initialStates, input, gamma, cfl, maximumSteps);
  if (!Number.isFinite(input.finalTimeS) || input.finalTimeS <= 0 ||
      !Number.isFinite(gamma) || gamma <= 1 || gamma > 2 ||
      !Number.isFinite(cfl) || cfl <= 0 || cfl > 0.25 ||
      !Number.isInteger(maximumSteps) || maximumSteps < 1 || maximumSteps > 200000 ||
      !Number.isInteger(checkpointEverySteps) || checkpointEverySteps < 1 ||
      (input.checkpointEverySteps !== undefined && checkpointEverySteps > maximumSteps) ||
      (input.viscousCfl !== undefined && (!Number.isFinite(input.viscousCfl) || input.viscousCfl <= 0 || input.viscousCfl > 0.5))) {
    throw new RangeError('Use positive final time, 1 < gamma <= 2, 0 < CFL <= 0.25, and a step limit from 1 to 200000.');
  }
  if (!mesh.tetrahedra.length || mesh.tetrahedra.length !== initialStates.length ||
      topology.cellFaceIndices.length !== mesh.tetrahedra.length ||
      topology.cellFaceOrientations.length !== mesh.tetrahedra.length ||
      mesh.tetrahedra.some(cell => !Number.isFinite(cell.volumeM3) || cell.volumeM3 <= 0)) {
    throw new Error('A valid SI tetrahedral mesh, topology, and one initial state per cell are required.');
  }
  // Independently reconstruct tetrahedron volumes from SI node coordinates.
  // This prevents inconsistent volume metadata from corrupting CFL and mass updates.
  if (!Number.isFinite(mesh.metersPerNativeUnit) || mesh.metersPerNativeUnit <= 0 ||
      !Number.isFinite(mesh.totalVolumeM3) || mesh.totalVolumeM3 <= 0) {
    throw new Error('SI mesh unit scale and total volume must be finite and positive.');
  }
  const nodeById = new Map<number, (typeof mesh.nodes)[number]>();
  for (const node of mesh.nodes) {
    if (!Number.isInteger(node.id) || node.id <= 0 ||
        ![node.x, node.y, node.z].every(Number.isFinite) || nodeById.has(node.id)) {
      throw new Error('SI mesh contains invalid, non-finite, or duplicate node records.');
    }
    nodeById.set(node.id, node);
  }
  const determinant3 = (a: number[], b: number[], c: number[]) =>
    a[0] * (b[1] * c[2] - b[2] * c[1]) -
    a[1] * (b[0] * c[2] - b[2] * c[0]) +
    a[2] * (b[0] * c[1] - b[1] * c[0]);
  let reconstructedTotalVolumeM3 = 0;
  for (const cell of mesh.tetrahedra) {
    if (new Set(cell.nodeIds).size !== 4) throw new Error('A tetrahedron contains repeated node IDs.');
    const points = cell.nodeIds.map(id => nodeById.get(id));
    if (points.some(point => !point)) throw new Error('A tetrahedron references a missing mesh node.');
    const [a, b, c, d] = points as NonNullable<(typeof points)[number]>[];
    const ab = [b.x-a.x, b.y-a.y, b.z-a.z];
    const ac = [c.x-a.x, c.y-a.y, c.z-a.z];
    const ad = [d.x-a.x, d.y-a.y, d.z-a.z];
    const geometricVolume = Math.abs(determinant3(ab, ac, ad)) / 6;
    if (!Number.isFinite(geometricVolume) || geometricVolume <= 0 ||
        Math.abs(cell.volumeM3 - geometricVolume) > 1e-8 * Math.max(cell.volumeM3, geometricVolume)) {
      throw new Error('Tetrahedron volume metadata does not match its SI node coordinates.');
    }
    reconstructedTotalVolumeM3 += geometricVolume;
  }
  if (Math.abs(mesh.totalVolumeM3 - reconstructedTotalVolumeM3) >
      1e-8 * Math.max(mesh.totalVolumeM3, reconstructedTotalVolumeM3)) {
    throw new Error('Mesh total volume does not match the sum of its geometric tetrahedron volumes.');
  }
  // Reject stale or malformed topology before flux assembly. Each face must
  // appear exactly once for its owner and once for its neighbor, if present.
  const faceMembership = topology.faces.map(() => ({ owner: 0, neighbor: 0 }));
  topology.cellFaceIndices.forEach((indices, cell) => {
    const signs = topology.cellFaceOrientations[cell];
    if (signs.length !== indices.length) throw new Error('Cell face-orientation signs do not match its face-index list.');
    indices.forEach((faceIndex, localIndex) => {
      const face = topology.faces[faceIndex];
      if (!face || (signs[localIndex] !== 1 && signs[localIndex] !== -1)) {
        throw new Error('Finite-volume topology contains an invalid face index or orientation sign.');
      }
      const expectedSign = face.ownerCell === cell ? 1 : face.neighborCell === cell ? -1 : 0;
      if (expectedSign === 0 || signs[localIndex] !== expectedSign) {
        throw new Error('Finite-volume cell-face ownership or reciprocal orientation is inconsistent.');
      }
      if (face.ownerCell === cell) faceMembership[faceIndex].owner++;
      else faceMembership[faceIndex].neighbor++;
    });
  });
  topology.faces.forEach((face, index) => {
    if (!Number.isInteger(face.ownerCell) || face.ownerCell < 0 || face.ownerCell >= mesh.tetrahedra.length ||
        (face.neighborCell !== null && (!Number.isInteger(face.neighborCell) || face.neighborCell < 0 || face.neighborCell >= mesh.tetrahedra.length || face.neighborCell === face.ownerCell)) ||
        !Number.isFinite(face.areaM2) || face.areaM2 <= 0 ||
        !face.outwardNormal.every(Number.isFinite) || Math.abs(Math.hypot(...face.outwardNormal) - 1) > 1e-8 ||
        faceMembership[index].owner !== 1 ||
        faceMembership[index].neighbor !== (face.neighborCell === null ? 0 : 1)) {
      throw new Error('Finite-volume face geometry or cell adjacency is invalid.');
    }
  });
  const boundaryNames = new Set(topology.faces
    .filter(face => face.neighborCell === null)
    .map(face => face.boundaryName ?? 'wall'));
  for (const [name, mode] of Object.entries(input.boundaryModes ?? {})) {
    if (!boundaryNames.has(name)) throw new Error(`Boundary mode references unknown boundary group "${name}".`);
    if (mode !== 'transmissive' && mode !== 'slip-wall') {
      throw new Error(`Unsupported boundary mode for "${name}".`);
    }
  }
  for (const [name, pressure] of Object.entries(input.boundaryPressuresPa ?? {})) {
    if (!boundaryNames.has(name)) throw new Error(`Boundary pressure references unknown boundary group \"${name}\".`);
    if ((input.boundaryModes?.[name] ?? (name === 'wall' || name === 'piston' ? 'slip-wall' : 'transmissive')) !== 'transmissive') {
      throw new Error(`A prescribed pressure cannot be combined with slip-wall mode for \"${name}\".`);
    }
    if (!Number.isFinite(pressure) || pressure <= 0) throw new Error(`Boundary pressure for \"${name}\" must be finite and positive.`);
    if (input.boundaryStates?.[name]) throw new Error(`Use either a full boundary state or pressure-only condition for \"${name}\", not both.`);
  }
  for (const [name, reservoir] of Object.entries(input.boundaryReservoirs ?? {})) {
    if (!boundaryNames.has(name)) throw new Error(`Boundary reservoir references unknown boundary group "${name}".`);
    if ((input.boundaryModes?.[name] ?? (name === 'wall' || name === 'piston' ? 'slip-wall' : 'transmissive')) !== 'transmissive') {
      throw new Error(`A prescribed reservoir cannot be combined with slip-wall mode for "${name}".`);
    }
    if (input.boundaryPressuresPa?.[name] !== undefined || input.boundaryStates?.[name] !== undefined) {
      throw new Error(`Use only one boundary condition type for "${name}"; reservoir, static pressure, and full state are mutually exclusive.`);
    }
    const gasConstant = reservoir.gasConstantJPerKgK ?? 287.05;
    if (![reservoir.totalPressurePa, reservoir.totalTemperatureK, gasConstant].every(Number.isFinite) ||
        reservoir.totalPressurePa <= 0 || reservoir.totalTemperatureK <= 0 || gasConstant <= 0) {
      throw new Error(`Boundary reservoir for "${name}" must have positive finite total pressure, temperature, and gas constant.`);
    }
  }
  for (const [name, state] of Object.entries(input.boundaryStates ?? {})) {
    if (!boundaryNames.has(name)) throw new Error(`Boundary state references unknown boundary group "${name}".`);
    if ((input.boundaryModes?.[name] ?? (name === 'wall' || name === 'piston' ? 'slip-wall' : 'transmissive')) !== 'transmissive') {
      throw new Error(`A prescribed flow state cannot be combined with slip-wall mode for "${name}".`);
    }
    primitiveToConserved3D(state, gamma);
  }
  // Verify that the supplied face geometry and connectivity are the ones
  // generated from this exact SI mesh, not merely a self-consistent stale copy.
  const expectedTopology = buildGmshFiniteVolumeTopology(mesh);
  const close = (a: number, b: number): boolean =>
    Math.abs(a - b) <= 1e-10 * Math.max(1, Math.abs(a), Math.abs(b));
  if (topology.faces.length !== expectedTopology.faces.length ||
      topology.cellFaceIndices.some((indices, cell) =>
        indices.length !== expectedTopology.cellFaceIndices[cell].length ||
        indices.some((value, index) => value !== expectedTopology.cellFaceIndices[cell][index]) ||
        topology.cellFaceOrientations[cell].some((value, index) => value !== expectedTopology.cellFaceOrientations[cell][index]))) {
    throw new Error('Finite-volume topology does not match the supplied tetrahedral mesh.');
  }
  topology.faces.forEach((face, index) => {
    const expected = expectedTopology.faces[index];
    if (face.ownerCell !== expected.ownerCell || face.neighborCell !== expected.neighborCell ||
        face.boundaryName !== expected.boundaryName ||
        face.nodeIds.some((id, axis) => id !== expected.nodeIds[axis]) ||
        !close(face.areaM2, expected.areaM2) ||
        face.centerM.some((value, axis) => !close(value, expected.centerM[axis])) ||
        face.outwardNormal.some((value, axis) => !close(value, expected.outwardNormal[axis]))) {
      throw new Error('Finite-volume face geometry does not match the supplied tetrahedral mesh.');
    }
  });
  let states = initialStates.map(state => {
    primitiveToConserved3D(state, gamma);
    return cloneState(state);
  });
  const volumes = mesh.tetrahedra.map(cell => cell.volumeM3);
  const cellCentersM = mesh.tetrahedra.map(cell => {
    const points = cell.nodeIds.map(id => nodeById.get(id)!);
    return [
      points.reduce((sum, point) => sum + point.x, 0) / 4,
      points.reduce((sum, point) => sum + point.y, 0) / 4,
      points.reduce((sum, point) => sum + point.z, 0) / 4,
    ] as [number, number, number];
  });
  const initialMassKg = states.reduce((sum, state, i) => sum + state.densityKgM3 * volumes[i], 0);
  const initialTotalEnergyJ = states.reduce((sum, state, i) => sum + primitiveToConserved3D(state, gamma)[4] * volumes[i], 0);
  const initialKineticEnergyJ = states.reduce((sum, state, i) => sum + 0.5 * state.densityKgM3 * state.velocityMps.reduce((v, component) => v + component * component, 0) * volumes[i], 0);
  const sampleTimes = input.sampleTimesS ?? [];
  if (sampleTimes.some((sample, index) =>
    !Number.isFinite(sample) || sample <= 0 || sample > input.finalTimeS ||
    (index > 0 && sample <= sampleTimes[index - 1])
  ) || (sampleTimes.length > 0 && !input.onStateSample)) {
    throw new RangeError('State sample times must be strictly increasing, positive, within final time, and paired with an onStateSample callback.');
  }
  let nextSampleIndex = 0;
  const completedSamples: { timeS: number; cellStates: EulerPrimitive3D[] }[] = [];
  let time = 0;
  let steps = 0;
  let netBoundaryMassOutflow = 0;
  let netBoundaryEnergyOutflow = 0;
  const integratedBoundaryEnergyOutflow = new Map<string, number>();
  const integratedBoundaryPressureWork = new Map<string, number>();
  const integratedBoundaryAdvectedInternalEnergy = new Map<string, number>();
  const integratedBoundaryAdvectedKineticEnergy = new Map<string, number>();
  const integratedBoundaryVolumeFlux = new Map<string, number>();
  const integratedBoundaryMassOutflow = new Map<string, number>();
  if (input.resumeFrom) {
    const checkpoint = input.resumeFrom;
    const finiteRecord = (record: Record<string, number>) =>
      record !== null && typeof record === 'object' &&
      Object.values(record).every(Number.isFinite);
    if (checkpoint.runSignature !== runSignature ||
        !Number.isFinite(checkpoint.timeS) || checkpoint.timeS < 0 ||
        checkpoint.timeS >= input.finalTimeS ||
        !Number.isInteger(checkpoint.steps) || checkpoint.steps < 0 ||
        checkpoint.steps >= maximumSteps ||
        typeof checkpoint.runSignature !== 'string' || checkpoint.runSignature.length < 3 ||
        !Array.isArray(checkpoint.completedSamples) ||
        !Number.isInteger(checkpoint.nextSampleIndex) || checkpoint.nextSampleIndex < 0 ||
        checkpoint.nextSampleIndex > sampleTimes.length ||
        checkpoint.completedSamples.length !== checkpoint.nextSampleIndex ||
        checkpoint.completedSamples.some((sample, index) =>
          !sample || !Number.isFinite(sample.timeS) ||
          Math.abs(sample.timeS - sampleTimes[index]) > 1e-12 * Math.max(1, input.finalTimeS) ||
          !Array.isArray(sample.cellStates) || sample.cellStates.length !== states.length ||
          sample.cellStates.some(state => { try { primitiveToConserved3D(state, gamma); return false; } catch { return true; } })
        ) ||
        !Array.isArray(checkpoint.cellStates) || checkpoint.cellStates.length !== states.length ||
        !Number.isFinite(checkpoint.netBoundaryMassOutflowKg) ||
        !Number.isFinite(checkpoint.netBoundaryEnergyOutflowJ) ||
        !finiteRecord(checkpoint.integratedBoundaryEnergyOutflowJ) ||
        !finiteRecord(checkpoint.integratedBoundaryPressureWorkJ) ||
        !finiteRecord(checkpoint.integratedBoundaryAdvectedInternalEnergyJ) ||
        !finiteRecord(checkpoint.integratedBoundaryAdvectedKineticEnergyJ) ||
        !finiteRecord(checkpoint.integratedBoundaryVolumeFluxM3) ||
        !finiteRecord(checkpoint.integratedBoundaryMassOutflowKg) ||
        !Number.isFinite(checkpoint.maximumWaveSpeedMps) || checkpoint.maximumWaveSpeedMps < 0 ||
        !Number.isFinite(checkpoint.maximumViscousMomentumFluxMagnitude) || checkpoint.maximumViscousMomentumFluxMagnitude < 0 ||
        !(Number.isFinite(checkpoint.minimumViscousTimeStepS) && checkpoint.minimumViscousTimeStepS > 0 ||
          checkpoint.minimumViscousTimeStepS === Number.POSITIVE_INFINITY) ||
        checkpoint.cellStates.some(state => {
          try { primitiveToConserved3D(state, gamma); return false; } catch { return true; }
        })) {
      throw new Error('Transient tetrahedral checkpoint is malformed or incompatible with this run.');
    }
    const sampleTimeTolerance = 1e-12 * Math.max(1, input.finalTimeS);
    if ((checkpoint.nextSampleIndex > 0 &&
         sampleTimes[checkpoint.nextSampleIndex - 1] > checkpoint.timeS + sampleTimeTolerance) ||
        (checkpoint.nextSampleIndex < sampleTimes.length &&
         sampleTimes[checkpoint.nextSampleIndex] <= checkpoint.timeS + sampleTimeTolerance)) {
      throw new Error('Transient tetrahedral checkpoint sample index does not match its saved simulation time.');
    }
    states = checkpoint.cellStates.map(cloneState);
    time = checkpoint.timeS;
    steps = checkpoint.steps;
    nextSampleIndex = checkpoint.nextSampleIndex;
    for (const sample of checkpoint.completedSamples) {
      const restoredSample = { timeS: sample.timeS, cellStates: sample.cellStates.map(cloneState) };
      completedSamples.push(restoredSample);
      input.onStateSample?.({ timeS: restoredSample.timeS, cellStates: restoredSample.cellStates.map(cloneState) });
    }
    netBoundaryMassOutflow = checkpoint.netBoundaryMassOutflowKg;
    netBoundaryEnergyOutflow = checkpoint.netBoundaryEnergyOutflowJ;
    const restoreMap = (target: Map<string, number>, source: Record<string, number>) =>
      Object.entries(source).forEach(([name, value]) => target.set(name, value));
    restoreMap(integratedBoundaryEnergyOutflow, checkpoint.integratedBoundaryEnergyOutflowJ);
    restoreMap(integratedBoundaryPressureWork, checkpoint.integratedBoundaryPressureWorkJ);
    restoreMap(integratedBoundaryAdvectedInternalEnergy, checkpoint.integratedBoundaryAdvectedInternalEnergyJ);
    restoreMap(integratedBoundaryAdvectedKineticEnergy, checkpoint.integratedBoundaryAdvectedKineticEnergyJ);
    restoreMap(integratedBoundaryVolumeFlux, checkpoint.integratedBoundaryVolumeFluxM3);
    restoreMap(integratedBoundaryMassOutflow, checkpoint.integratedBoundaryMassOutflowKg);
  }
  const boundaryGeometry = new Map<string, { areaM2: number; faceCount: number }>();
  for (const face of topology.faces) {
    if (face.neighborCell !== null) continue;
    const name = face.boundaryName ?? 'wall';
    const geometry = boundaryGeometry.get(name) ?? { areaM2: 0, faceCount: 0 };
    geometry.areaM2 += face.areaM2;
    geometry.faceCount++;
    boundaryGeometry.set(name, geometry);
  }
  let maximumWaveSpeedMps = input.resumeFrom?.maximumWaveSpeedMps ?? 0;
  let maximumViscousMomentumFluxMagnitude = input.resumeFrom?.maximumViscousMomentumFluxMagnitude ?? 0;
  let minimumViscousTimeStepS = input.resumeFrom?.minimumViscousTimeStepS ?? Number.POSITIVE_INFINITY;
  const residualOptions = {
    gamma, boundaryModes: input.boundaryModes, boundaryStates: input.boundaryStates,
    boundaryPressuresPa: input.boundaryPressuresPa, boundaryReservoirs: input.boundaryReservoirs,
    viscousTransport: input.viscousTransport,
    viscousWallOptions: { ...input.viscousWallOptions, cellCentersM },
  };

  while (time < input.finalTimeS) {
    const current = residuals(mesh, topology, states, residualOptions);
    maximumWaveSpeedMps = Math.max(maximumWaveSpeedMps, current.maxWave);
    maximumViscousMomentumFluxMagnitude = Math.max(maximumViscousMomentumFluxMagnitude, current.maxViscousMomentumFlux);
    const spectralRates = topology.cellFaceIndices.map((faceIndices, cell) =>
      faceIndices.reduce((sum, faceIndex) => {
        const face = topology.faces[faceIndex];
        const normalVelocity = Math.abs(states[cell].velocityMps.reduce((v, component, axis) => v + component * face.outwardNormal[axis], 0));
        const sound = Math.sqrt(gamma * states[cell].pressurePa / states[cell].densityKgM3);
        return sum + face.areaM2 * (normalVelocity + sound);
      }, 0) / volumes[cell]
    );
    const maximumRate = spectralRates.reduce((maximum, rate) => Math.max(maximum, rate), 0);
    if (!Number.isFinite(maximumRate) || maximumRate <= 0) throw new Error('Invalid tetrahedral CFL spectral rate.');
    let dt = Math.min(cfl / maximumRate, input.finalTimeS - time);
    if (nextSampleIndex < sampleTimes.length) {
      dt = Math.min(dt, sampleTimes[nextSampleIndex] - time);
    }
    if (input.viscousTransport) {
      const viscousLimit = computeViscousTimeStepLimit3D(
        mesh, topology, states, input.viscousTransport, { cfl: input.viscousCfl ?? 0.2 },
      ).maximumTimeStepS;
      minimumViscousTimeStepS = Math.min(minimumViscousTimeStepS, viscousLimit);
      dt = Math.min(dt, viscousLimit);
    }
    const stage = advance(states, volumes, current.residual, dt, gamma);
    const second = residuals(mesh, topology, stage, residualOptions);
    maximumWaveSpeedMps = Math.max(maximumWaveSpeedMps, second.maxWave);
    maximumViscousMomentumFluxMagnitude = Math.max(maximumViscousMomentumFluxMagnitude, second.maxViscousMomentumFlux);
    const corrected = states.map((state, cell) => {
      const original = primitiveToConserved3D(state, gamma);
      const stageConserved = primitiveToConserved3D(stage[cell], gamma);
      const next = original.map((value, component) =>
        0.5 * (value + stageConserved[component] - dt * second.residual[cell][component] / volumes[cell])
      ) as EulerConserved3D;
      return conservedToPrimitive(next, gamma);
    });
    const integratedStepOutflow = 0.5 * dt * (current.boundaryMassOutflow + second.boundaryMassOutflow);
    netBoundaryMassOutflow += integratedStepOutflow;
    const integratedStepEnergyOutflow = 0.5 * dt * (
      [...current.boundaryEnergyOutflowByName.values()].reduce((sum, value) => sum + value, 0) +
      [...second.boundaryEnergyOutflowByName.values()].reduce((sum, value) => sum + value, 0)
    );
    netBoundaryEnergyOutflow += integratedStepEnergyOutflow;
    const energyBoundaryNamesThisStep = new Set([...current.boundaryEnergyOutflowByName.keys(), ...second.boundaryEnergyOutflowByName.keys()]);
    for (const name of energyBoundaryNamesThisStep) {
      const stepOutflow = 0.5 * dt * ((current.boundaryEnergyOutflowByName.get(name) ?? 0) + (second.boundaryEnergyOutflowByName.get(name) ?? 0));
      integratedBoundaryEnergyOutflow.set(name, (integratedBoundaryEnergyOutflow.get(name) ?? 0) + stepOutflow);
    }
    const pressureWorkNamesThisStep = new Set([...current.boundaryPressureWorkRateByName.keys(), ...second.boundaryPressureWorkRateByName.keys()]);
    for (const name of pressureWorkNamesThisStep) {
      const stepWork = 0.5 * dt * ((current.boundaryPressureWorkRateByName.get(name) ?? 0) + (second.boundaryPressureWorkRateByName.get(name) ?? 0));
      integratedBoundaryPressureWork.set(name, (integratedBoundaryPressureWork.get(name) ?? 0) + stepWork);
    }
    const internalEnergyNamesThisStep = new Set([...current.boundaryAdvectedInternalEnergyRateByName.keys(), ...second.boundaryAdvectedInternalEnergyRateByName.keys()]);
    for (const name of internalEnergyNamesThisStep) {
      const stepEnergy = 0.5 * dt * ((current.boundaryAdvectedInternalEnergyRateByName.get(name) ?? 0) + (second.boundaryAdvectedInternalEnergyRateByName.get(name) ?? 0));
      integratedBoundaryAdvectedInternalEnergy.set(name, (integratedBoundaryAdvectedInternalEnergy.get(name) ?? 0) + stepEnergy);
    }
    const volumeFluxNamesThisStep = new Set([...current.boundaryVolumeFluxRateByName.keys(), ...second.boundaryVolumeFluxRateByName.keys()]);
    for (const name of volumeFluxNamesThisStep) {
      const stepVolume = 0.5 * dt * ((current.boundaryVolumeFluxRateByName.get(name) ?? 0) + (second.boundaryVolumeFluxRateByName.get(name) ?? 0));
      integratedBoundaryVolumeFlux.set(name, (integratedBoundaryVolumeFlux.get(name) ?? 0) + stepVolume);
    }
    const kineticEnergyNamesThisStep = new Set([...current.boundaryAdvectedKineticEnergyRateByName.keys(), ...second.boundaryAdvectedKineticEnergyRateByName.keys()]);
    for (const name of kineticEnergyNamesThisStep) {
      const stepEnergy = 0.5 * dt * ((current.boundaryAdvectedKineticEnergyRateByName.get(name) ?? 0) + (second.boundaryAdvectedKineticEnergyRateByName.get(name) ?? 0));
      integratedBoundaryAdvectedKineticEnergy.set(name, (integratedBoundaryAdvectedKineticEnergy.get(name) ?? 0) + stepEnergy);
    }
    const boundaryNamesThisStep = new Set([...current.boundaryMassOutflowByName.keys(), ...second.boundaryMassOutflowByName.keys()]);
    for (const name of boundaryNamesThisStep) {
      const stepOutflow = 0.5 * dt * ((current.boundaryMassOutflowByName.get(name) ?? 0) + (second.boundaryMassOutflowByName.get(name) ?? 0));
      integratedBoundaryMassOutflow.set(name, (integratedBoundaryMassOutflow.get(name) ?? 0) + stepOutflow);
    }
    states = corrected;
    time += dt;
    steps++;
    while (nextSampleIndex < sampleTimes.length &&
      time >= sampleTimes[nextSampleIndex] - 1e-14 * Math.max(1, input.finalTimeS)) {
      const sampleTimeS = sampleTimes[nextSampleIndex++];
      const sample = { timeS: sampleTimeS, cellStates: states.map(cloneState) };
      completedSamples.push(sample);
      input.onStateSample?.({ timeS: sample.timeS, cellStates: sample.cellStates.map(cloneState) });
    }
    if (steps > maximumSteps) throw new Error('Transient 3D Euler solver exceeded its configured step limit.');
    if (steps % 100 === 0 || time >= input.finalTimeS) {
      input.onProgress?.({ timeS: time, finalTimeS: input.finalTimeS, steps, maximumSteps });
    }
    if (steps % checkpointEverySteps === 0 && time < input.finalTimeS) {
      input.onCheckpoint?.({
        runSignature, timeS: time, steps, cellStates: states.map(cloneState), nextSampleIndex,
        completedSamples: completedSamples.map(sample => ({ timeS: sample.timeS, cellStates: sample.cellStates.map(cloneState) })),
        netBoundaryMassOutflowKg: netBoundaryMassOutflow,
        netBoundaryEnergyOutflowJ: netBoundaryEnergyOutflow,
        integratedBoundaryEnergyOutflowJ: Object.fromEntries(integratedBoundaryEnergyOutflow),
        integratedBoundaryPressureWorkJ: Object.fromEntries(integratedBoundaryPressureWork),
        integratedBoundaryAdvectedInternalEnergyJ: Object.fromEntries(integratedBoundaryAdvectedInternalEnergy),
        integratedBoundaryAdvectedKineticEnergyJ: Object.fromEntries(integratedBoundaryAdvectedKineticEnergy),
        integratedBoundaryVolumeFluxM3: Object.fromEntries(integratedBoundaryVolumeFlux),
        integratedBoundaryMassOutflowKg: Object.fromEntries(integratedBoundaryMassOutflow),
        maximumWaveSpeedMps, maximumViscousMomentumFluxMagnitude, minimumViscousTimeStepS,
      });
    }
  }

  const finalResidual = residuals(mesh, topology, states, residualOptions);
  const netMomentumAccumulationRateN = [0, 1, 2].map(axis =>
    -states.reduce((sum, _state, cell) => sum + finalResidual.residual[cell][axis + 1], 0)
  ) as [number, number, number];
  const boundaryMomentumFluxN = {
    euler: Object.fromEntries([...finalResidual.boundaryEulerMomentumFluxByName].map(([name, value]) => [name, value])) as Record<string, [number, number, number]>,
    viscous: Object.fromEntries([...finalResidual.boundaryViscousMomentumFluxByName].map(([name, value]) => [name, value])) as Record<string, [number, number, number]>,
  };
  const finalMassKg = states.reduce((sum, state, i) => sum + state.densityKgM3 * volumes[i], 0);
  const finalTotalEnergyJ = states.reduce((sum, state, i) => sum + primitiveToConserved3D(state, gamma)[4] * volumes[i], 0);
  const finalKineticEnergyJ = states.reduce((sum, state, i) => sum + 0.5 * state.densityKgM3 * state.velocityMps.reduce((v, component) => v + component * component, 0) * volumes[i], 0);
  const energyBalanceErrorJ = finalTotalEnergyJ - initialTotalEnergyJ + netBoundaryEnergyOutflow;
  const maximumMach = Math.max(...states.map(state =>
    Math.hypot(...state.velocityMps) / Math.sqrt(gamma * state.pressurePa / state.densityKgM3)
  ));
  const boundaryPressureAccumulators = new Map<string, {
    areaM2: number; areaWeightedPressurePa: number; minimumPa: number; maximumPa: number; faceCount: number;
  }>();
  topology.faces.forEach(face => {
    if (face.neighborCell !== null) return;
    const name = face.boundaryName ?? 'wall';
    const pressure = states[face.ownerCell].pressurePa;
    const summary = boundaryPressureAccumulators.get(name) ?? {
      areaM2: 0, areaWeightedPressurePa: 0, minimumPa: Number.POSITIVE_INFINITY,
      maximumPa: Number.NEGATIVE_INFINITY, faceCount: 0,
    };
    summary.areaM2 += face.areaM2;
    summary.areaWeightedPressurePa += pressure * face.areaM2;
    summary.minimumPa = Math.min(summary.minimumPa, pressure);
    summary.maximumPa = Math.max(summary.maximumPa, pressure);
    summary.faceCount++;
    boundaryPressureAccumulators.set(name, summary);
  });
  const boundaryPressurePa: TransientTetraEulerResult['boundaryPressurePa'] = {};
  const boundaryMassFlow: TransientTetraEulerResult['boundaryMassFlow'] = {};
  const boundaryWallShearPa: NonNullable<TransientTetraEulerResult['boundaryWallShearPa']> = {};
  if (input.viscousTransport) {
    const finalViscous = finalResidual.viscousIntegratedFaceFluxes ?? [];
    const wallNames = new Set(input.viscousWallOptions?.wallBoundaryNames ?? ['wall', 'piston']);
    const shearSums = new Map<string, { areaM2: number; areaWeightedShearPa: number; maximumPa: number; faceCount: number }>();
    topology.faces.forEach((face, index) => {
      if (face.neighborCell !== null || !wallNames.has(face.boundaryName ?? '')) return;
      const flux = finalViscous[index];
      if (!flux) return;
      const traction = [flux[1], flux[2], flux[3]].map(value => value / face.areaM2);
      const normalTraction = traction.reduce((sum, value, axis) => sum + value * face.outwardNormal[axis], 0);
      const shearPa = Math.hypot(...traction.map((value, axis) => value - normalTraction * face.outwardNormal[axis]));
      const name = face.boundaryName ?? 'wall';
      const entry = shearSums.get(name) ?? { areaM2: 0, areaWeightedShearPa: 0, maximumPa: 0, faceCount: 0 };
      entry.areaM2 += face.areaM2;
      entry.areaWeightedShearPa += shearPa * face.areaM2;
      entry.maximumPa = Math.max(entry.maximumPa, shearPa);
      entry.faceCount++;
      shearSums.set(name, entry);
    });
    for (const [name, entry] of shearSums) {
      boundaryWallShearPa[name] = {
        areaM2: entry.areaM2,
        areaWeightedMeanPa: entry.areaWeightedShearPa / entry.areaM2,
        maximumPa: entry.maximumPa,
        faceCount: entry.faceCount,
      };
    }
  }
  for (const [name, geometry] of boundaryGeometry) {
    const netMassOutflowKg = integratedBoundaryMassOutflow.get(name) ?? 0;
    boundaryMassFlow[name] = {
      areaM2: geometry.areaM2,
      netMassOutflowKg,
      averageMassFlowKgPerS: netMassOutflowKg / time,
      // Final-step numerical face flux, signed positive outward. This differs
      // from the run average during startup and from rho*u_n at pressure boundaries.
      instantaneousMassFlowKgPerS: finalResidual.boundaryMassOutflowByName.get(name) ?? 0,
      faceCount: geometry.faceCount,
    };
  }
  for (const [name, summary] of boundaryPressureAccumulators) {
    boundaryPressurePa[name] = {
      areaM2: summary.areaM2,
      areaWeightedMeanPa: summary.areaWeightedPressurePa / summary.areaM2,
      minimumPa: summary.minimumPa,
      maximumPa: summary.maximumPa,
      faceCount: summary.faceCount,
    };
  }
  return {
    cellStates: states, timeS: time, steps,
    minimumDensityKgM3: Math.min(...states.map(state => state.densityKgM3)),
    minimumPressurePa: Math.min(...states.map(state => state.pressurePa)),
    maximumMach, initialMassKg, finalMassKg,
    massChangeKg: finalMassKg - initialMassKg,
    netBoundaryMassOutflowKg: netBoundaryMassOutflow,
    massBalanceErrorKg: finalMassKg - initialMassKg + netBoundaryMassOutflow,
    initialTotalEnergyJ, finalTotalEnergyJ, initialKineticEnergyJ, finalKineticEnergyJ,
    netBoundaryEnergyOutflowJ: netBoundaryEnergyOutflow,
    boundaryEnergyOutflowJ: Object.fromEntries(integratedBoundaryEnergyOutflow),
    boundaryPressureWorkJ: Object.fromEntries(integratedBoundaryPressureWork),
    boundaryAdvectedInternalEnergyJ: Object.fromEntries(integratedBoundaryAdvectedInternalEnergy),
    boundaryAdvectedKineticEnergyJ: Object.fromEntries(integratedBoundaryAdvectedKineticEnergy),
    boundaryVolumeFluxM3: Object.fromEntries(integratedBoundaryVolumeFlux),
    energyBalanceErrorJ,
    maximumWaveSpeedMps,
    boundaryPressurePa,
    boundaryMassFlow,
    ...(input.viscousTransport ? { boundaryWallShearPa, viscousTimeStepLimitS: minimumViscousTimeStepS, maximumViscousMomentumFluxMagnitude } : {}),
    boundaryMomentumFluxN,
    netMomentumAccumulationRateN,
  };
}

/** Small equilibrium and uniform-state regression tests for the transient integrator. */
export function validateTransientTetraEuler(): { passed: boolean; checks: { name: string; passed: boolean; value: number; limit: number }[] } {
  const nodes = [
    { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
    { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 },
  ];
  const mesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII', nodes,
    tetrahedra: [{ nodeIds: [1, 2, 3, 4], volumeM3: 1 / 6 }],
    boundaryFaces: [
      { nodeIds: [1, 3, 2], physicalTag: 1, physicalName: 'inlet' },
      { nodeIds: [1, 2, 4], physicalTag: 2, physicalName: 'outlet' },
      { nodeIds: [2, 3, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [3, 1, 4], physicalTag: 3, physicalName: 'wall' },
    ],
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: { inlet: 1, outlet: 1, wall: 2 },
    totalVolumeM3: 1 / 6, minimumCellVolumeM3: 1 / 6, maximumCellVolumeM3: 1 / 6,
    connectedComponents: 1, minimumCellQuality: 1, metersPerNativeUnit: 1,
  };
    // The single-cell tetrahedron's four outward faces are constructed directly
  // to keep this solver check independent of parser fixtures.
  const faceSpecs = [[1, 3, 2], [1, 2, 4], [2, 3, 4], [3, 1, 4]] as const;
  const faces = faceSpecs.map((ids, index) => {
    const p = ids.map(id => nodes.find(node => node.id === id)!);
    const u = [p[1].x-p[0].x, p[1].y-p[0].y, p[1].z-p[0].z];
    const v = [p[2].x-p[0].x, p[2].y-p[0].y, p[2].z-p[0].z];
    const cross: [number, number, number] = [
      u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0],
    ];
    const norm = Math.hypot(...cross);
    const center: [number, number, number] = [
      (p[0].x+p[1].x+p[2].x)/3, (p[0].y+p[1].y+p[2].y)/3, (p[0].z+p[1].z+p[2].z)/3,
    ];
    const cellCenter = [0.25, 0.25, 0.25];
    const outward = (center[0]-cellCenter[0])*cross[0] + (center[1]-cellCenter[1])*cross[1] + (center[2]-cellCenter[2])*cross[2];
    const normal = cross.map(value => value * (outward >= 0 ? 1 : -1) / norm) as [number, number, number];
    return { nodeIds: [...ids] as [number, number, number], ownerCell: 0, neighborCell: null, boundaryName: index === 0 ? 'inlet' : index === 1 ? 'outlet' : 'wall', centerM: center, outwardNormal: normal, areaM2: norm / 2 };
  });
  const topology: GmshFiniteVolumeTopology = {
    faces, cellFaceIndices: [[0, 1, 2, 3]], cellFaceOrientations: [[1, 1, 1, 1]],
    interiorFaceCount: 0, boundaryFaceCount: 4,
    boundaryAreasM2: { inlet: faces[0].areaM2, outlet: faces[1].areaM2, wall: faces[2].areaM2 + faces[3].areaM2 },
  };
  const initial: EulerPrimitive3D = { densityKgM3: 1.2, velocityMps: [0, 0, 0], pressurePa: 101325 };
  const closed = solveTransientTetraEuler(mesh, topology, [initial], { finalTimeS: 1e-4 });
  const uniform = solveTransientTetraEuler(mesh, topology, [{
    densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
  }], { finalTimeS: 1e-4, boundaryModes: { inlet: 'transmissive', outlet: 'transmissive', wall: 'transmissive' } });
  const equilibriumDrift = Math.max(
    Math.abs(closed.cellStates[0].densityKgM3 - initial.densityKgM3),
    Math.abs(closed.cellStates[0].pressurePa - initial.pressurePa),
    ...closed.cellStates[0].velocityMps.map(Math.abs),
  );
  const uniformDrift = Math.max(
    Math.abs(uniform.cellStates[0].densityKgM3 - 1.2),
    Math.abs(uniform.cellStates[0].pressurePa - 101325),
    ...uniform.cellStates[0].velocityMps.map((value, axis) => Math.abs(value - [3, -2, 1][axis])),
  );
  const checkpointOptions = {
    finalTimeS: 1e-4, cfl: 1e-4, maximumSteps: 10000,
    sampleTimesS: [1e-6, 2e-6, 3e-6, 1e-4],
    boundaryModes: { inlet: 'transmissive' as const, outlet: 'transmissive' as const, wall: 'transmissive' as const },
  };
  const uninterruptedSamples: { timeS: number; cellStates: EulerPrimitive3D[] }[] = [];
  const uninterruptedCheckpointRun = solveTransientTetraEuler(mesh, topology, [{
    densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
  }], { ...checkpointOptions, onStateSample: sample => uninterruptedSamples.push(sample) });
  const checkpointCapture: { value: TransientTetraEulerCheckpoint | null } = { value: null };
  try {
    solveTransientTetraEuler(mesh, topology, [{
      densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
    }], {
      ...checkpointOptions,
      onStateSample: () => {},
      onCheckpoint: checkpoint => {
        checkpointCapture.value = checkpoint;
        throw new Error('Intentional checkpoint regression interruption.');
      },
    });
  } catch (error) {
    if (!(error instanceof Error) || error.message !== 'Intentional checkpoint regression interruption.') throw error;
  }
  const resumedSamples: { timeS: number; cellStates: EulerPrimitive3D[] }[] = [];
  const resumedCheckpointRun = checkpointCapture.value
    ? solveTransientTetraEuler(mesh, topology, [{
        densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
      }], { ...checkpointOptions, onStateSample: sample => resumedSamples.push(sample), resumeFrom: checkpointCapture.value })
    : null;
  const checkpointSampleResumeError = resumedCheckpointRun && resumedSamples.length === uninterruptedSamples.length
    ? Math.max(0, ...resumedSamples.flatMap((sample, index) => [
        Math.abs(sample.timeS - uninterruptedSamples[index].timeS),
        Math.abs(sample.cellStates[0].densityKgM3 - uninterruptedSamples[index].cellStates[0].densityKgM3),
        Math.abs(sample.cellStates[0].pressurePa - uninterruptedSamples[index].cellStates[0].pressurePa),
        ...sample.cellStates[0].velocityMps.map((value, axis) => Math.abs(value - uninterruptedSamples[index].cellStates[0].velocityMps[axis])),
      ]))
    : Number.POSITIVE_INFINITY;
  const checkpointResumeError = resumedCheckpointRun
    ? Math.max(
        Math.abs(resumedCheckpointRun.timeS - uninterruptedCheckpointRun.timeS),
        Math.abs(resumedCheckpointRun.steps - uninterruptedCheckpointRun.steps),
        Math.abs(resumedCheckpointRun.cellStates[0].densityKgM3 - uninterruptedCheckpointRun.cellStates[0].densityKgM3),
        Math.abs(resumedCheckpointRun.cellStates[0].pressurePa - uninterruptedCheckpointRun.cellStates[0].pressurePa),
        ...resumedCheckpointRun.cellStates[0].velocityMps.map((value, axis) =>
          Math.abs(value - uninterruptedCheckpointRun.cellStates[0].velocityMps[axis])),
        Math.abs(resumedCheckpointRun.netBoundaryMassOutflowKg - uninterruptedCheckpointRun.netBoundaryMassOutflowKg),
        Math.abs(resumedCheckpointRun.netBoundaryEnergyOutflowJ - uninterruptedCheckpointRun.netBoundaryEnergyOutflowJ),
        Math.abs(resumedCheckpointRun.energyBalanceErrorJ - uninterruptedCheckpointRun.energyBalanceErrorJ),
      )
    : Number.POSITIVE_INFINITY;
  const boundaryRecordDifference = (left: Record<string, number>, right: Record<string, number>) => {
    const keys = new Set([...Object.keys(left), ...Object.keys(right)]);
    return Math.max(0, ...[...keys].map(key => Math.abs((left[key] ?? 0) - (right[key] ?? 0))));
  };
  const checkpointBoundaryBudgetError = resumedCheckpointRun
    ? Math.max(
        boundaryRecordDifference(resumedCheckpointRun.boundaryEnergyOutflowJ, uninterruptedCheckpointRun.boundaryEnergyOutflowJ),
        boundaryRecordDifference(resumedCheckpointRun.boundaryPressureWorkJ, uninterruptedCheckpointRun.boundaryPressureWorkJ),
        boundaryRecordDifference(resumedCheckpointRun.boundaryAdvectedInternalEnergyJ, uninterruptedCheckpointRun.boundaryAdvectedInternalEnergyJ),
        boundaryRecordDifference(resumedCheckpointRun.boundaryAdvectedKineticEnergyJ, uninterruptedCheckpointRun.boundaryAdvectedKineticEnergyJ),
        boundaryRecordDifference(resumedCheckpointRun.boundaryVolumeFluxM3, uninterruptedCheckpointRun.boundaryVolumeFluxM3),
        boundaryRecordDifference(
          Object.fromEntries(Object.entries(resumedCheckpointRun.boundaryMassFlow).map(([name, flow]) => [name, flow.netMassOutflowKg])),
          Object.fromEntries(Object.entries(uninterruptedCheckpointRun.boundaryMassFlow).map(([name, flow]) => [name, flow.netMassOutflowKg])),
        ),
      )
    : Number.POSITIVE_INFINITY;
  const checkpointSignatureMismatchRejected = (() => {
    if (!checkpointCapture.value) return false;
    try {
      solveTransientTetraEuler(mesh, topology, [{
        densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
      }], {
        ...checkpointOptions,
        resumeFrom: { ...checkpointCapture.value, runSignature: 'deliberately-mismatched-run-signature' },
      });
      return false;
    } catch {
      return true;
    }
  })();
  const checkpointSampleCorruptionRejected = (() => {
    if (!checkpointCapture.value) return false;
    try {
      solveTransientTetraEuler(mesh, topology, [{
        densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
      }], {
        ...checkpointOptions,
        resumeFrom: { ...checkpointCapture.value, nextSampleIndex: checkpointCapture.value.nextSampleIndex + 1 },
      });
      return false;
    } catch {
      return true;
    }
  })();
  const checkpointNegativeWaveSpeedRejected = (() => {
    if (!checkpointCapture.value) return false;
    try {
      solveTransientTetraEuler(mesh, topology, [{
        densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
      }], {
        ...checkpointOptions,
        resumeFrom: { ...checkpointCapture.value, maximumWaveSpeedMps: -1 },
      });
      return false;
    } catch {
      return true;
    }
  })();
  const checkpointInvalidCellStateRejected = (() => {
    if (!checkpointCapture.value) return false;
    const cellStates = checkpointCapture.value.cellStates.map((state, index) =>
      index === 0 ? { ...state, densityKgM3: -1 } : state
    );
    try {
      solveTransientTetraEuler(mesh, topology, [{
        densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
      }], {
        ...checkpointOptions,
        resumeFrom: { ...checkpointCapture.value, cellStates },
      });
      return false;
    } catch {
      return true;
    }
  })();
  const viscousEquilibrium = solveTransientTetraEuler(mesh, topology, [initial], {
    finalTimeS: 1e-5,
    // Explicit zero-gradient samples on the open faces complete this
    // one-cell fixture's 3D least-squares stencil alongside the wall ghosts.
    viscousWallOptions: { zeroGradientBoundaryNames: ['inlet', 'outlet'] },
    viscousTransport: { dynamicViscosityPaS: 1.8e-5, thermalConductivityWPerMK: 0.026 },
  });
  const equilibriumWallShear = viscousEquilibrium.boundaryWallShearPa?.wall;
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
      { nodeIds: [2, 3, 4], physicalTag: 2, physicalName: 'outlet' },
      { nodeIds: [3, 1, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [1, 3, 5], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [3, 2, 5], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [2, 1, 5], physicalTag: 3, physicalName: 'wall' },
    ],
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: { inlet: 1, outlet: 1, wall: 4 },
    totalVolumeM3: 1 / 3, minimumCellVolumeM3: 1 / 6, maximumCellVolumeM3: 1 / 6,
    connectedComponents: 1, minimumCellQuality: 1, metersPerNativeUnit: 1,
  };
  const twoCellTopology = buildGmshFiniteVolumeTopology(twoCellMesh);
  const twoCellInitial: EulerPrimitive3D[] = [
    { densityKgM3: 1.2, velocityMps: [0, 0, 0], pressurePa: 120000 },
    { densityKgM3: 1.0, velocityMps: [0, 0, 0], pressurePa: 100000 },
  ];
  const coupled = solveTransientTetraEuler(twoCellMesh, twoCellTopology, twoCellInitial, {
    finalTimeS: 1e-5,
    boundaryModes: { inlet: 'slip-wall', outlet: 'slip-wall', wall: 'slip-wall' },
  });
  const coupledPressureChange = Math.max(
    Math.abs(coupled.cellStates[0].pressurePa - twoCellInitial[0].pressurePa),
    Math.abs(coupled.cellStates[1].pressurePa - twoCellInitial[1].pressurePa),
  );
  const coupledVelocity = Math.max(...coupled.cellStates.map(state => Math.hypot(...state.velocityMps)));
  const viscousCoupled = solveTransientTetraEuler(twoCellMesh, twoCellTopology, twoCellInitial, {
    finalTimeS: 1e-5,
    boundaryModes: { inlet: 'slip-wall', outlet: 'slip-wall', wall: 'slip-wall' },
    // Open faces receive explicit zero-gradient samples; wall faces retain
    // their no-slip ghosts. Together these complete each cell's stencil.
    viscousWallOptions: { zeroGradientBoundaryNames: ['inlet', 'outlet'] },
    viscousTransport: { dynamicViscosityPaS: 1.8e-5, thermalConductivityWPerMK: 0.026 },
  });
  const viscousPressureChange = Math.max(...viscousCoupled.cellStates.map((state, cell) =>
    Math.abs(state.pressurePa - twoCellInitial[cell].pressurePa)
  ));
  const wallFluxState: EulerPrimitive3D = {
    densityKgM3: 1.2, velocityMps: [3, -2, 1], pressurePa: 101325,
  };
  const wallFluxNormal: [number, number, number] = [1, 0, 0];
  const wallFlux = slipWallEulerFlux3D(wallFluxState, wallFluxNormal);
  const fasterWallFlux = slipWallEulerFlux3D({
    ...wallFluxState, velocityMps: [30, -20, 10],
  }, wallFluxNormal);
  const exactSlipWallFluxError = Math.max(
    Math.abs(wallFlux[0]), Math.abs(wallFlux[4]),
    Math.abs(wallFlux[1] - wallFluxState.pressurePa),
    Math.abs(wallFlux[2]), Math.abs(wallFlux[3]),
    ...wallFlux.map((value, index) => Math.abs(value - fasterWallFlux[index])),
  );
  const pressureBoundaryInterior: EulerPrimitive3D = {
    densityKgM3: 1.2, velocityMps: [0, 0, 0], pressurePa: 100000,
  };
  const equalPressureBoundary = subsonicPressureBoundaryState3D(
    pressureBoundaryInterior, [1, 0, 0], pressureBoundaryInterior.pressurePa,
  );
  const equalPressureBoundaryError = Math.max(
    Math.abs(equalPressureBoundary.densityKgM3 - pressureBoundaryInterior.densityKgM3),
    Math.abs(equalPressureBoundary.pressurePa - pressureBoundaryInterior.pressurePa),
    ...equalPressureBoundary.velocityMps.map(Math.abs),
  );
  const drivenInletState = subsonicPressureBoundaryState3D(
    pressureBoundaryInterior, [-1, 0, 0], 100100,
  );
  const drivenOutletState = subsonicPressureBoundaryState3D(
    pressureBoundaryInterior, [1, 0, 0], 99900,
  );
  const drivenInletFlux = physicalNormalFlux3D(drivenInletState, [-1, 0, 0], DEFAULT_GAMMA)[0];
  const drivenOutletFlux = physicalNormalFlux3D(drivenOutletState, [1, 0, 0], DEFAULT_GAMMA)[0];
  const characteristicBoundaryFluxError = Math.max(
    Math.abs(drivenInletFlux - drivenInletState.densityKgM3 * drivenInletState.velocityMps[0] * -1),
    Math.abs(drivenOutletFlux - drivenOutletState.densityKgM3 * drivenOutletState.velocityMps[0]),
  );
  const drivenBoundaryMach = Math.max(
    Math.hypot(...drivenInletState.velocityMps) /
      Math.sqrt(DEFAULT_GAMMA * drivenInletState.pressurePa / drivenInletState.densityKgM3),
    Math.hypot(...drivenOutletState.velocityMps) /
      Math.sqrt(DEFAULT_GAMMA * drivenOutletState.pressurePa / drivenOutletState.densityKgM3),
  );
  const momentumBudgetClosureErrorN = Math.max(...[0, 1, 2].map(axis => {
    const euler = Object.values(coupled.boundaryMomentumFluxN.euler).reduce((sum, value) => sum + value[axis], 0);
    const viscous = Object.values(coupled.boundaryMomentumFluxN.viscous).reduce((sum, value) => sum + value[axis], 0);
    return Math.abs(coupled.netMomentumAccumulationRateN[axis] + euler - viscous);
  }));
  const checks = [
    { name: 'Equal interior and boundary pressure preserve the exact stationary state', passed: equalPressureBoundaryError < 1e-10, value: equalPressureBoundaryError, limit: 1e-10 },
    { name: 'Higher inlet pressure drives subsonic inward mass flux', passed: drivenInletFlux < 0 && drivenBoundaryMach < 1, value: drivenInletFlux, limit: 0 },
    { name: 'Lower outlet pressure drives subsonic outward mass flux', passed: drivenOutletFlux > 0 && drivenBoundaryMach < 1, value: drivenOutletFlux, limit: 0 },
    { name: 'Characteristic pressure-boundary flux equals the physical flux of its reconstructed face state', passed: characteristicBoundaryFluxError < 1e-12, value: characteristicBoundaryFluxError, limit: 1e-12 },
    { name: 'Pressure-boundary reconstruction preserves tangential velocity', passed: Math.hypot(drivenInletState.velocityMps[1], drivenInletState.velocityMps[2]) < 1e-12, value: Math.hypot(drivenInletState.velocityMps[1], drivenInletState.velocityMps[2]), limit: 1e-12 },
    { name: 'Slip-wall flux is impermeable and applies pressure-only traction without a velocity-dependent acoustic penalty', passed: exactSlipWallFluxError < 1e-10, value: exactSlipWallFluxError, limit: 1e-10 },
    { name: 'Time integration reaches the requested physical time', passed: Math.abs(closed.timeS - 1e-4) < 1e-15 && closed.steps > 0, value: closed.timeS, limit: 1e-4 },
    { name: 'Quiescent slip-wall gas remains in equilibrium', passed: equilibriumDrift < 1e-8, value: equilibriumDrift, limit: 1e-8 },
    { name: 'Uniform transmissive flow is preserved', passed: uniformDrift < 1e-8, value: uniformDrift, limit: 1e-8 },
    { name: 'Transient solver resumes from a complete step-boundary checkpoint with uninterrupted-run equivalence', passed: checkpointCapture.value !== null && resumedCheckpointRun !== null && checkpointResumeError < 1e-12, value: checkpointResumeError, limit: 1e-12 },
    { name: 'Transient solver restores all previously emitted sample states after checkpoint resume', passed: checkpointSampleResumeError < 1e-12, value: checkpointSampleResumeError, limit: 1e-12 },
    { name: 'Transient solver restores every integrated boundary budget after checkpoint resume', passed: checkpointBoundaryBudgetError < 1e-12, value: checkpointBoundaryBudgetError, limit: 1e-12 },
    { name: 'Transient solver rejects checkpoints from a different mesh or run configuration', passed: checkpointSignatureMismatchRejected, value: checkpointSignatureMismatchRejected ? 1 : 0, limit: 1 },
    { name: 'Transient solver rejects inconsistent checkpoint sample progress', passed: checkpointSampleCorruptionRejected, value: checkpointSampleCorruptionRejected ? 1 : 0, limit: 1 },
    { name: 'Transient solver rejects negative checkpoint wave-speed diagnostics', passed: checkpointNegativeWaveSpeedRejected, value: checkpointNegativeWaveSpeedRejected ? 1 : 0, limit: 1 },
    { name: 'Transient solver rejects nonphysical checkpoint cell states', passed: checkpointInvalidCellStateRejected, value: checkpointInvalidCellStateRejected ? 1 : 0, limit: 1 },
    { name: 'Closed-wall mass is conserved', passed: Math.abs(closed.massChangeKg) < 1e-12, value: Math.abs(closed.massChangeKg), limit: 1e-12 },
    { name: 'Closed-wall total energy is conserved', passed: Math.abs(closed.energyBalanceErrorJ) < 1e-10 && Math.abs(closed.finalTotalEnergyJ - closed.initialTotalEnergyJ) < 1e-10, value: Math.abs(closed.energyBalanceErrorJ), limit: 1e-10 },
    { name: 'Integrated boundary mass balance closes', passed: Math.abs(closed.massBalanceErrorKg) < 1e-12, value: Math.abs(closed.massBalanceErrorKg), limit: 1e-12 },
    { name: 'Inconsistent reciprocal face signs are rejected', passed: (() => { try { solveTransientTetraEuler(mesh, { ...topology, cellFaceOrientations: [[1, -1, 1, 1]] }, [initial], { finalTimeS: 1e-5 }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Duplicate cell-face membership is rejected', passed: (() => { try { solveTransientTetraEuler(mesh, { ...topology, cellFaceIndices: [[0, 0, 1, 2, 3]], cellFaceOrientations: [[1, 1, 1, 1, 1]] }, [initial], { finalTimeS: 1e-5 }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Stale face geometry is rejected', passed: (() => { try { const altered = { ...topology, faces: topology.faces.map((face, index) => index === 0 ? { ...face, areaM2: face.areaM2 * 1.01 } : face) }; solveTransientTetraEuler(mesh, altered, [initial], { finalTimeS: 1e-5 }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Tetrahedron volume metadata must match node geometry', passed: (() => { try { solveTransientTetraEuler({ ...mesh, tetrahedra: [{ ...mesh.tetrahedra[0], volumeM3: 0.2 }], totalVolumeM3: 0.2 }, topology, [initial], { finalTimeS: 1e-5 }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Repeated tetrahedron node IDs are rejected', passed: (() => { try { solveTransientTetraEuler({ ...mesh, tetrahedra: [{ ...mesh.tetrahedra[0], nodeIds: [1, 2, 2, 4] }] }, topology, [initial], { finalTimeS: 1e-5 }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Missing tetrahedron node references are rejected', passed: (() => { try { solveTransientTetraEuler({ ...mesh, tetrahedra: [{ ...mesh.tetrahedra[0], nodeIds: [1, 2, 3, 99] }] }, topology, [initial], { finalTimeS: 1e-5 }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Unknown boundary groups are rejected', passed: (() => { try { solveTransientTetraEuler(mesh, topology, [initial], { finalTimeS: 1e-5, boundaryModes: { inelt: 'transmissive' } as Record<string, TetraBoundaryMode> }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Invalid boundary mode values are rejected', passed: (() => { try { solveTransientTetraEuler(mesh, topology, [initial], { finalTimeS: 1e-5, boundaryModes: { inlet: 'no-slip' as TetraBoundaryMode } }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Nonphysical prescribed boundary states are rejected', passed: (() => { try { solveTransientTetraEuler(mesh, topology, [initial], { finalTimeS: 1e-5, boundaryStates: { inlet: { densityKgM3: -1, velocityMps: [0, 0, 0], pressurePa: 101325 } } }); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Named boundary pressure reports area-weighted static pressure and extrema', passed: Boolean(closed.boundaryPressurePa.inlet && Math.abs(closed.boundaryPressurePa.inlet.areaWeightedMeanPa - initial.pressurePa) < 1e-8 && Math.abs(closed.boundaryPressurePa.inlet.minimumPa - initial.pressurePa) < 1e-8 && Math.abs(closed.boundaryPressurePa.inlet.maximumPa - initial.pressurePa) < 1e-8 && closed.boundaryPressurePa.inlet.areaM2 > 0 && closed.boundaryPressurePa.inlet.faceCount > 0), value: closed.boundaryPressurePa.inlet?.areaWeightedMeanPa ?? 0, limit: initial.pressurePa },
    { name: 'Named boundary mass-flow diagnostics include area, integrated flow, average rate, and face count', passed: Boolean(uniform.boundaryMassFlow.inlet && uniform.boundaryMassFlow.outlet && uniform.boundaryMassFlow.wall && uniform.boundaryMassFlow.inlet.areaM2 > 0 && uniform.boundaryMassFlow.inlet.faceCount === 1 && Number.isFinite(uniform.boundaryMassFlow.inlet.netMassOutflowKg) && Number.isFinite(uniform.boundaryMassFlow.inlet.averageMassFlowKgPerS)), value: uniform.boundaryMassFlow.inlet?.averageMassFlowKgPerS ?? 0, limit: Number.POSITIVE_INFINITY },
    { name: 'Uniform quiescent laminar state reports zero wall shear by boundary', passed: Boolean(equilibriumWallShear && equilibriumWallShear.areaM2 > 0 && equilibriumWallShear.faceCount === 2 && equilibriumWallShear.areaWeightedMeanPa < 1e-10 && equilibriumWallShear.maximumPa < 1e-10), value: equilibriumWallShear?.maximumPa ?? Number.POSITIVE_INFINITY, limit: 1e-10 },
    { name: 'Sum of named-boundary integrated mass flows matches global boundary outflow', passed: Math.abs(Object.values(uniform.boundaryMassFlow).reduce((sum, item) => sum + item.netMassOutflowKg, 0) - uniform.netBoundaryMassOutflowKg) < 1e-12, value: Math.abs(Object.values(uniform.boundaryMassFlow).reduce((sum, item) => sum + item.netMassOutflowKg, 0) - uniform.netBoundaryMassOutflowKg), limit: 1e-12 },
    { name: 'Density and pressure remain positive', passed: closed.minimumDensityKgM3 > 0 && closed.minimumPressurePa > 0 && uniform.minimumDensityKgM3 > 0 && uniform.minimumPressurePa > 0, value: Math.min(closed.minimumDensityKgM3, uniform.minimumPressurePa), limit: 0 },
    { name: 'Pressure disturbance propagates across a shared tetrahedral face', passed: coupledPressureChange > 1e-6 && coupledVelocity > 1e-8, value: coupledPressureChange, limit: 1e-6 },
    { name: 'Two-cell closed domain conserves total mass', passed: Math.abs(coupled.massChangeKg) < 1e-12, value: Math.abs(coupled.massChangeKg), limit: 1e-12 },
    { name: 'Two-cell transient state remains physical', passed: coupled.minimumDensityKgM3 > 0 && coupled.minimumPressurePa > 0, value: Math.min(coupled.minimumDensityKgM3, coupled.minimumPressurePa), limit: 0 },
    { name: 'Opt-in laminar transport advances the transient pressure field', passed: viscousPressureChange > 0 && viscousCoupled.viscousTimeStepLimitS !== undefined && viscousCoupled.viscousTimeStepLimitS > 0, value: viscousPressureChange, limit: 0 },
    { name: 'Viscous transient step preserves closed-domain mass and positive states', passed: Math.abs(viscousCoupled.massBalanceErrorKg) < 1e-12 && viscousCoupled.minimumDensityKgM3 > 0 && viscousCoupled.minimumPressurePa > 0, value: Math.abs(viscousCoupled.massBalanceErrorKg), limit: 1e-12 },
    { name: 'Boundary Euler/viscous momentum fluxes close against the net momentum accumulation rate', passed: momentumBudgetClosureErrorN < 1e-8, value: momentumBudgetClosureErrorN, limit: 1e-8 },
    { name: 'Momentum force-budget components are finite and grouped by named boundaries', passed: [...coupled.netMomentumAccumulationRateN, ...Object.values(coupled.boundaryMomentumFluxN.euler).flat(), ...Object.values(viscousCoupled.boundaryMomentumFluxN.viscous).flat()].every(Number.isFinite) && Boolean(coupled.boundaryMomentumFluxN.euler.wall) && Boolean(viscousCoupled.boundaryMomentumFluxN.viscous.wall), value: momentumBudgetClosureErrorN, limit: 1e-8 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
