/**
 * Independent reference relations for geometry-dependent internal-flow losses.
 *
 * The sudden-expansion relation is the Borda–Carnot result for steady,
 * incompressible flow with a fully mixed downstream section. It represents
 * irreversible loss from the separated expansion region; straight-wall
 * friction is separate and must be measured/subtracted in a CFD comparison.
 * This module is a reference only and does not claim to solve a 3D geometry.
 */

export type SuddenExpansionReferenceInput = {
  upstreamAreaM2: number;
  downstreamAreaM2: number;
  upstreamMeanVelocityMps: number;
  densityKgM3: number;
};

export type SuddenExpansionReferenceResult = {
  areaRatio: number;
  downstreamMeanVelocityMps: number;
  upstreamDynamicPressurePa: number;
  lossCoefficientReferencedToUpstreamVelocity: number;
  irreversibleTotalPressureLossPa: number;
};

/**
 * Borda–Carnot sudden-expansion loss:
 * Δp0 = ρ (V1 - V2)^2 / 2, with V2 = V1 A1/A2.
 * The input is intentionally restricted to an expansion (A2 >= A1).
 */
export function calculateSuddenExpansionReference(
  input: SuddenExpansionReferenceInput,
): SuddenExpansionReferenceResult {
  const values = [
    input.upstreamAreaM2,
    input.downstreamAreaM2,
    input.upstreamMeanVelocityMps,
    input.densityKgM3,
  ];
  if (!values.every(Number.isFinite) ||
      input.upstreamAreaM2 <= 0 ||
      input.downstreamAreaM2 < input.upstreamAreaM2 ||
      input.upstreamMeanVelocityMps < 0 ||
      input.densityKgM3 <= 0) {
    throw new RangeError(
      'Sudden-expansion reference requires positive finite areas and density, downstream area no smaller than upstream area, and non-negative velocity.',
    );
  }
  const areaRatio = input.upstreamAreaM2 / input.downstreamAreaM2;
  const downstreamMeanVelocityMps = input.upstreamMeanVelocityMps * areaRatio;
  const lossCoefficientReferencedToUpstreamVelocity = (1 - areaRatio) ** 2;
  const upstreamDynamicPressurePa =
    0.5 * input.densityKgM3 * input.upstreamMeanVelocityMps ** 2;
  const irreversibleTotalPressureLossPa =
    upstreamDynamicPressurePa * lossCoefficientReferencedToUpstreamVelocity;
  return {
    areaRatio,
    downstreamMeanVelocityMps,
    upstreamDynamicPressurePa,
    lossCoefficientReferencedToUpstreamVelocity,
    irreversibleTotalPressureLossPa,
  };
}

/** Algebraic checks for the independent sudden-expansion reference relation. */
export function validateSuddenExpansionReference(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const baseInput = {
    upstreamAreaM2: 1e-4,
    downstreamAreaM2: 2e-4,
    upstreamMeanVelocityMps: 10,
    densityKgM3: 1.2,
  };
  const base = calculateSuddenExpansionReference(baseInput);
  const equalArea = calculateSuddenExpansionReference({
    ...baseInput,
    downstreamAreaM2: baseInput.upstreamAreaM2,
  });
  const doubledVelocity = calculateSuddenExpansionReference({
    ...baseInput,
    upstreamMeanVelocityMps: 20,
  });
  const doubledDensity = calculateSuddenExpansionReference({
    ...baseInput,
    densityKgM3: 2.4,
  });
  const checks = [
    {
      name: 'Expansion continuity gives the correct downstream mean velocity',
      passed: Math.abs(base.downstreamMeanVelocityMps - 5) < 1e-12,
      value: Math.abs(base.downstreamMeanVelocityMps - 5),
      limit: 1e-12,
    },
    {
      name: 'Borda–Carnot loss coefficient matches a 2:1 area expansion',
      passed: Math.abs(base.lossCoefficientReferencedToUpstreamVelocity - 0.25) < 1e-12,
      value: Math.abs(base.lossCoefficientReferencedToUpstreamVelocity - 0.25),
      limit: 1e-12,
    },
    {
      name: 'Equal-area limit has zero expansion loss',
      passed: equalArea.irreversibleTotalPressureLossPa === 0,
      value: equalArea.irreversibleTotalPressureLossPa,
      limit: 0,
    },
    {
      name: 'Irreversible pressure loss scales with velocity squared',
      passed: Math.abs(doubledVelocity.irreversibleTotalPressureLossPa /
        base.irreversibleTotalPressureLossPa - 4) < 1e-12,
      value: Math.abs(doubledVelocity.irreversibleTotalPressureLossPa /
        base.irreversibleTotalPressureLossPa - 4),
      limit: 1e-12,
    },
    {
      name: 'Irreversible pressure loss scales linearly with density',
      passed: Math.abs(doubledDensity.irreversibleTotalPressureLossPa /
        base.irreversibleTotalPressureLossPa - 2) < 1e-12,
      value: Math.abs(doubledDensity.irreversibleTotalPressureLossPa /
        base.irreversibleTotalPressureLossPa - 2),
      limit: 1e-12,
    },
  ];
  let invalidContractionRejected = false;
  try {
    calculateSuddenExpansionReference({
      ...baseInput,
      downstreamAreaM2: baseInput.upstreamAreaM2 / 2,
    });
  } catch {
    invalidContractionRejected = true;
  }
  checks.push({
    name: 'Contraction input is rejected instead of misusing the expansion relation',
    passed: invalidContractionRejected,
    value: invalidContractionRejected ? 0 : 1,
    limit: 0,
  });
  return { passed: checks.every(check => check.passed), checks };
}
