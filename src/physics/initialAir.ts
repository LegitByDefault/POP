import type { MetricGmshFluidMesh } from './gmshFluidMesh';
import type { EulerPrimitive3D } from './tetraEuler';

export type InitialAirCondition = {
  /** User-confirmed initial absolute static pressure, Pa. */
  pressurePa: number;
  /** User-confirmed initial uniform temperature, K. */
  temperatureK: number;
  /** Specific gas constant for the selected gas; dry air default, J/(kg K). */
  specificGasConstantJPerKgK?: number;
};

export type TetraInitialAirState = {
  cellStates: EulerPrimitive3D[];
  cellVolumesM3: number[];
  cellMassesKg: number[];
  totalFluidVolumeM3: number;
  totalAirMassKg: number;
  initialPressurePa: number;
  initialTemperatureK: number;
  initialDensityKgM3: number;
  initialVelocityMps: [number, number, number];
};

/**
 * Fill every cell of an explicitly supplied fluid-volume mesh with initially
 * quiescent ideal-gas air. This represents the pre-test air inventory,
 * including blind branches and dead-end cavities present in the meshed
 * fluid domain. It does not infer sealed pockets from a surface-only model.
 */
export function initializeTetraAir(
  mesh: MetricGmshFluidMesh,
  condition: InitialAirCondition,
): TetraInitialAirState {
  const gasConstant = condition.specificGasConstantJPerKgK ?? 287.05;
  if (!mesh.tetrahedra.length || !Number.isFinite(mesh.totalVolumeM3) || mesh.totalVolumeM3 <= 0 ||
      !Number.isFinite(condition.pressurePa) || condition.pressurePa <= 0 ||
      !Number.isFinite(condition.temperatureK) || condition.temperatureK <= 0 ||
      !Number.isFinite(gasConstant) || gasConstant <= 0) {
    throw new RangeError('Initial air requires a non-empty SI fluid mesh and positive absolute pressure, temperature, and gas constant.');
  }
  const density = condition.pressurePa / (gasConstant * condition.temperatureK);
  if (!Number.isFinite(density) || density <= 0) throw new RangeError('Initial air density is not physically valid.');
  const cellVolumesM3 = mesh.tetrahedra.map(cell => cell.volumeM3);
  if (cellVolumesM3.some(volume => !Number.isFinite(volume) || volume <= 0)) {
    throw new RangeError('Every tetrahedral cell must have a finite positive SI volume.');
  }
  const totalFluidVolumeM3 = cellVolumesM3.reduce((sum, volume) => sum + volume, 0);
  if (Math.abs(totalFluidVolumeM3 - mesh.totalVolumeM3) > Math.max(mesh.totalVolumeM3 * 1e-9, 1e-15)) {
    throw new Error('Mesh total volume does not match the sum of its tetrahedral cell volumes.');
  }
  const velocityMps: [number, number, number] = [0, 0, 0];
  const cellStates = cellVolumesM3.map(() => ({
    densityKgM3: density,
    velocityMps: [...velocityMps] as [number, number, number],
    pressurePa: condition.pressurePa,
  }));
  const cellMassesKg = cellVolumesM3.map(volume => density * volume);
  const totalAirMassKg = cellMassesKg.reduce((sum, mass) => sum + mass, 0);
  return {
    cellStates,
    cellVolumesM3,
    cellMassesKg,
    totalFluidVolumeM3,
    totalAirMassKg,
    initialPressurePa: condition.pressurePa,
    initialTemperatureK: condition.temperatureK,
    initialDensityKgM3: density,
    initialVelocityMps: velocityMps,
  };
}

/** Basic inventory checks for the quiescent pre-test air initialization. */
export function validateTetraAirInitialization(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const mesh = {
    tetrahedra: [{ volumeM3: 1 / 6 }, { volumeM3: 1 / 3 }],
    totalVolumeM3: 0.5,
  } as MetricGmshFluidMesh;
  const initial = initializeTetraAir(mesh, { pressurePa: 101325, temperatureK: 293.15 });
  const expectedDensity = 101325 / (287.05 * 293.15);
  const massError = Math.abs(initial.totalAirMassKg - expectedDensity * 0.5);
  const checks = [
    { name: 'All fluid cells start filled with air at rest', passed: initial.cellStates.length === 2 && initial.cellStates.every(state => state.velocityMps.every(value => value === 0)), value: initial.cellStates.length, limit: 2 },
    { name: 'Ideal-gas initial density is correct', passed: Math.abs(initial.initialDensityKgM3 - expectedDensity) < 1e-12, value: Math.abs(initial.initialDensityKgM3 - expectedDensity), limit: 1e-12 },
    { name: 'Initial air mass equals density times total fluid volume', passed: massError < 1e-12, value: massError, limit: 1e-12 },
    { name: 'Cell air masses sum to total initial air mass', passed: Math.abs(initial.cellMassesKg.reduce((sum, mass) => sum + mass, 0) - initial.totalAirMassKg) < 1e-15, value: Math.abs(initial.cellMassesKg.reduce((sum, mass) => sum + mass, 0) - initial.totalAirMassKg), limit: 1e-15 },
    { name: 'Initial static pressure is retained in every cell', passed: initial.cellStates.every(state => state.pressurePa === 101325), value: initial.initialPressurePa, limit: 101325 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
