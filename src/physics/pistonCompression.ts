export type PistonCompressionInput = {
  pistonMassKg: number;
  pistonAreaM2: number;
  strokeM: number;
  deadVolumeM3: number;
  initialPressurePa: number;
  ambientPressurePa: number;
  appliedForceN: number;
  initialPositionM?: number;
  initialVelocityMps?: number;
  durationS: number;
  steps?: number;
  gamma?: number;
};

export type PistonCompressionResult = {
  finalPressurePa: number;
  finalPositionM: number;
  finalVelocityMps: number;
  maximumPressurePa: number;
  maximumPositionM: number;
  initialGasVolumeM3: number;
  finalGasVolumeM3: number;
  steps: number;
  simulatedTimeS: number;
  endStopContacts: number;
};

export type PistonValidation = {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
};

export function solvePistonCompression(input: PistonCompressionInput): PistonCompressionResult {
  const {
    pistonMassKg, pistonAreaM2, strokeM, deadVolumeM3, initialPressurePa,
    ambientPressurePa, appliedForceN, durationS,
    initialPositionM = 0, initialVelocityMps = 0, steps = 4000, gamma = 1.4,
  } = input;
  const values = [pistonMassKg,pistonAreaM2,strokeM,deadVolumeM3,initialPressurePa,ambientPressurePa,appliedForceN,durationS,initialPositionM,initialVelocityMps,gamma];
  if (!values.every(Number.isFinite) || pistonMassKg <= 0 || pistonAreaM2 <= 0 || strokeM <= 0 ||
      deadVolumeM3 <= 0 || initialPressurePa <= 0 || ambientPressurePa <= 0 || durationS <= 0 ||
      gamma <= 1 || !Number.isInteger(steps) || steps < 10 || steps > 200000 ||
      initialPositionM < 0 || initialPositionM > strokeM) {
    throw new Error('Invalid piston benchmark input: use positive physical dimensions, pressure, mass, duration, and a valid position.');
  }
  const initialVolume = deadVolumeM3 + pistonAreaM2 * (strokeM - initialPositionM);
  const dt = durationS / steps;
  let x = initialPositionM;
  let velocity = initialVelocityMps;
  let pressure = initialPressurePa;
  let maximumPressure = pressure;
  let maximumPosition = x;
  let endStopContacts = 0;
  for (let i = 0; i < steps; i++) {
    const volume = deadVolumeM3 + pistonAreaM2 * (strokeM - x);
    pressure = initialPressurePa * Math.pow(initialVolume / volume, gamma);
    const gasForce = (pressure - ambientPressurePa) * pistonAreaM2;
    velocity += ((appliedForceN - gasForce) / pistonMassKg) * dt;
    const previousPosition = x;
    x += velocity * dt;
    if (x < 0) { if (previousPosition > 0) endStopContacts++; x = 0; velocity = 0; }
    if (x > strokeM) { if (previousPosition < strokeM) endStopContacts++; x = strokeM; velocity = 0; }
    const nextVolume = deadVolumeM3 + pistonAreaM2 * (strokeM - x);
    pressure = initialPressurePa * Math.pow(initialVolume / nextVolume, gamma);
    if (!Number.isFinite(pressure) || pressure <= 0 || !Number.isFinite(velocity)) {
      throw new Error('Piston benchmark became numerically unstable; reduce the time step or applied force.');
    }
    maximumPressure = Math.max(maximumPressure, pressure);
    maximumPosition = Math.max(maximumPosition, x);
  }
  return {
    finalPressurePa: pressure,
    finalPositionM: x,
    finalVelocityMps: velocity,
    maximumPressurePa: maximumPressure,
    maximumPositionM: maximumPosition,
    initialGasVolumeM3: initialVolume,
    finalGasVolumeM3: deadVolumeM3 + pistonAreaM2 * (strokeM - x),
    steps,
    simulatedTimeS: durationS,
    endStopContacts,
  };
}

export function validatePistonCompression(): PistonValidation {
  const base: PistonCompressionInput = {
    pistonMassKg: 0.05, pistonAreaM2: 1e-4, strokeM: 0.02,
    deadVolumeM3: 5e-6, initialPressurePa: 101325, ambientPressurePa: 101325,
    appliedForceN: 0, durationS: 0.01, steps: 4000,
  };
  const stationary = solvePistonCompression(base);
  const drivenInput = {...base, appliedForceN: 10};
  const driven = solvePistonCompression(drivenInput);
  const coarse = solvePistonCompression({...drivenInput, steps: 1000});
  const medium = solvePistonCompression({...drivenInput, steps: 2000});
  const fine = solvePistonCompression({...drivenInput, steps: 4000});
  const stopCase = solvePistonCompression({...base, appliedForceN: 100, durationS: 0.05, steps: 4000});
  const invariant = driven.finalPressurePa * Math.pow(driven.finalGasVolumeM3, 1.4);
  const initialInvariant = base.initialPressurePa * Math.pow(driven.initialGasVolumeM3, 1.4);
  const initialGasEnergy = base.initialPressurePa * driven.initialGasVolumeM3 / (1.4 - 1);
  const finalGasEnergy = driven.finalPressurePa * driven.finalGasVolumeM3 / (1.4 - 1);
  const finalMechanicalEnergy = 0.5 * base.pistonMassKg * driven.finalVelocityMps ** 2;
  const energyBalance = finalGasEnergy + finalMechanicalEnergy -
    base.ambientPressurePa * base.pistonAreaM2 * driven.finalPositionM -
    drivenInput.appliedForceN * driven.finalPositionM;
  const energyResidual = Math.abs(energyBalance - initialGasEnergy) / initialGasEnergy;
  const coarseError = Math.abs(coarse.finalPositionM - medium.finalPositionM);
  const fineError = Math.abs(medium.finalPositionM - fine.finalPositionM);
  const checks = [
    {name:'Zero-load stationary equilibrium',value:Math.abs(stationary.finalPositionM),limit:1e-12,passed:Math.abs(stationary.finalPositionM)<1e-12},
    {name:'Applied force moves piston inward',value:driven.finalPositionM,limit:0,passed:driven.finalPositionM>0},
    {name:'Adiabatic pressure-volume invariant',value:Math.abs(invariant-initialInvariant)/initialInvariant,limit:1e-10,passed:Math.abs(invariant-initialInvariant)/initialInvariant<1e-10},
    {name:'Gas plus piston energy balance',value:energyResidual,limit:2e-5,passed:energyResidual<2e-5},
    {name:'Compression raises gas pressure',value:driven.finalPressurePa,limit:base.initialPressurePa,passed:driven.finalPressurePa>base.initialPressurePa},
    {name:'Piston remains within stroke',value:Math.max(driven.finalPositionM-base.strokeM,0),limit:0,passed:driven.finalPositionM>=0&&driven.finalPositionM<=base.strokeM},
    {name:'End-stop contact is detected',value:stopCase.endStopContacts,limit:1,passed:stopCase.endStopContacts>0&&stopCase.finalPositionM<=base.strokeM},
    {name:'Time-step refinement reduces position error',value:fineError/Math.max(coarseError,Number.EPSILON),limit:1,passed:fineError<coarseError},
    {name:'Finite positive final state',value:driven.finalPressurePa,limit:0,passed:Number.isFinite(driven.finalPressurePa)&&driven.finalPressurePa>0&&Number.isFinite(driven.finalVelocityMps)},
  ];
  return {passed:checks.every(check=>check.passed),checks};
}
