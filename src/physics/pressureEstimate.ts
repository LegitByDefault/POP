export type PressureEstimateInput = {
  airVelocityMps: number;
  airDensityKgM3: number;
  ambientPressurePa: number;
};

export type PressureEstimate = {
  dynamicPressurePa: number;
  referenceStaticPressurePa: number;
  estimatedTotalPressurePa: number;
  mach: number;
  compressibilityWarning: boolean;
};

/**
 * Low-speed Bernoulli estimate only. This does not solve for outlet static
 * pressure or account for geometry losses, turbulence, compressibility,
 * shocks, or non-uniform velocity profiles.
 */
export function estimateOutletPressure({
  airVelocityMps,
  airDensityKgM3,
  ambientPressurePa,
}: PressureEstimateInput): PressureEstimate {
  if (!Number.isFinite(airVelocityMps) || airVelocityMps < 0) {
    throw new RangeError('Air velocity must be a finite, non-negative value.');
  }
  if (!Number.isFinite(airDensityKgM3) || airDensityKgM3 <= 0) {
    throw new RangeError('Air density must be a finite positive value.');
  }
  if (!Number.isFinite(ambientPressurePa) || ambientPressurePa <= 0) {
    throw new RangeError('Reference ambient pressure must be a finite positive value.');
  }

  const dynamicPressurePa = 0.5 * airDensityKgM3 * airVelocityMps ** 2;
  const mach = airVelocityMps / 343;
  return {
    dynamicPressurePa,
    referenceStaticPressurePa: ambientPressurePa,
    estimatedTotalPressurePa: ambientPressurePa + dynamicPressurePa,
    mach,
    compressibilityWarning: mach >= 0.3,
  };
}
