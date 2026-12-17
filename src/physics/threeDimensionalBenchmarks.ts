/**
 * Independent analytical reference for fully developed laminar flow in a
 * straight rectangular duct. This is a reference solution only; it does not
 * run the tetrahedral transient solver.
 */

export type RectangularDuctReferenceInput = {
  lengthM: number;
  widthM: number;
  heightM: number;
  dynamicViscosityPaS: number;
  volumetricFlowM3PerS: number;
};

export type RectangularDuctReferenceResult = {
  pressureDropPa: number;
  meanVelocityMPerS: number;
  hydraulicDiameterM: number;
  frictionFactorDarcy: number;
  rectangularCorrection: number;
  seriesTerms: number;
};

/**
 * Exact fully-developed Stokes/Poiseuille rectangular-duct resistance,
 * evaluated by the standard odd-integer Fourier series. width >= height is
 * enforced by swapping the dimensions internally.
 */
export function calculateRectangularDuctPressureDrop(
  input: RectangularDuctReferenceInput,
): RectangularDuctReferenceResult {
  const values = [input.lengthM, input.widthM, input.heightM,
    input.dynamicViscosityPaS, input.volumetricFlowM3PerS];
  if (!values.every(Number.isFinite) || input.lengthM <= 0 ||
      input.widthM <= 0 || input.heightM <= 0 ||
      input.dynamicViscosityPaS <= 0 || input.volumetricFlowM3PerS <= 0) {
    throw new RangeError('Rectangular-duct reference requires positive finite dimensions, viscosity, and flow rate.');
  }
  const width = Math.max(input.widthM, input.heightM);
  const height = Math.min(input.widthM, input.heightM);
  let series = 0;
  const terms = 2000;
  for (let index = 0; index < terms; index++) {
    const odd = 2 * index + 1;
    series += Math.tanh(odd * Math.PI * width / (2 * height)) / odd ** 5;
  }
  const correction = 1 - (192 * height / (Math.PI ** 5 * width)) * series;
  if (!Number.isFinite(correction) || correction <= 0 || correction > 1) {
    throw new Error('Rectangular-duct analytical series did not produce a physical correction.');
  }
  const area = width * height;
  const meanVelocity = input.volumetricFlowM3PerS / area;
  const pressureDrop = 12 * input.dynamicViscosityPaS * input.lengthM *
    input.volumetricFlowM3PerS / (width * height ** 3 * correction);
  const hydraulicDiameter = 2 * width * height / (width + height);
  const reynolds = meanVelocity * hydraulicDiameter / (input.dynamicViscosityPaS / 1);
  const frictionFactor = reynolds > 0
    ? (pressureDrop / input.lengthM) * hydraulicDiameter /
      (0.5 * meanVelocity ** 2)
    : Number.POSITIVE_INFINITY;
  return {
    pressureDropPa: pressureDrop,
    meanVelocityMPerS: meanVelocity,
    hydraulicDiameterM: hydraulicDiameter,
    frictionFactorDarcy: frictionFactor,
    rectangularCorrection: correction,
    seriesTerms: terms,
  };
}

/** Algebraic reference checks for rectangular-duct Poiseuille resistance. */
export function validateRectangularDuctPressureDropReference(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const base = calculateRectangularDuctPressureDrop({
    lengthM: 0.2, widthM: 0.02, heightM: 0.01,
    dynamicViscosityPaS: 1.8e-5, volumetricFlowM3PerS: 1e-5,
  });
  const doubledFlow = calculateRectangularDuctPressureDrop({
    lengthM: 0.2, widthM: 0.02, heightM: 0.01,
    dynamicViscosityPaS: 1.8e-5, volumetricFlowM3PerS: 2e-5,
  });
  const doubledViscosity = calculateRectangularDuctPressureDrop({
    lengthM: 0.2, widthM: 0.02, heightM: 0.01,
    dynamicViscosityPaS: 3.6e-5, volumetricFlowM3PerS: 1e-5,
  });
  const doubledLength = calculateRectangularDuctPressureDrop({
    lengthM: 0.4, widthM: 0.02, heightM: 0.01,
    dynamicViscosityPaS: 1.8e-5, volumetricFlowM3PerS: 1e-5,
  });
  const square = calculateRectangularDuctPressureDrop({
    lengthM: 1, widthM: 1, heightM: 1,
    dynamicViscosityPaS: 1, volumetricFlowM3PerS: 1,
  });
  const wide = calculateRectangularDuctPressureDrop({
    lengthM: 1, widthM: 1000, heightM: 1,
    dynamicViscosityPaS: 1, volumetricFlowM3PerS: 1,
  });
  const flowRatio = doubledFlow.pressureDropPa / base.pressureDropPa;
  const viscosityRatio = doubledViscosity.pressureDropPa / base.pressureDropPa;
  const lengthRatio = doubledLength.pressureDropPa / base.pressureDropPa;
  const checks = [
    { name: 'Reference pressure drop is finite and positive', passed: Number.isFinite(base.pressureDropPa) && base.pressureDropPa > 0, value: base.pressureDropPa, limit: 0 },
    { name: 'Pressure drop is linear in volumetric flow in the laminar regime', passed: Math.abs(flowRatio - 2) < 1e-10, value: Math.abs(flowRatio - 2), limit: 1e-10 },
    { name: 'Pressure drop is linear in dynamic viscosity', passed: Math.abs(viscosityRatio - 2) < 1e-10, value: Math.abs(viscosityRatio - 2), limit: 1e-10 },
    { name: 'Pressure drop is linear in duct length', passed: Math.abs(lengthRatio - 2) < 1e-10, value: Math.abs(lengthRatio - 2), limit: 1e-10 },
    { name: 'Square-duct Poiseuille correction matches the analytical constant', passed: Math.abs(square.rectangularCorrection - 0.421731) < 2e-6, value: square.rectangularCorrection, limit: 2e-6 },
    { name: 'Wide-duct correction approaches the parallel-plate limit', passed: Math.abs(wide.rectangularCorrection - 1) < 1e-5, value: Math.abs(wide.rectangularCorrection - 1), limit: 1e-5 },
  ];
  let invalidRejected = false;
  try {
    calculateRectangularDuctPressureDrop({
      lengthM: 0, widthM: 1, heightM: 1,
      dynamicViscosityPaS: 1, volumetricFlowM3PerS: 1,
    });
  } catch {
    invalidRejected = true;
  }
  checks.push({
    name: 'Nonphysical reference inputs are rejected',
    passed: invalidRejected,
    value: invalidRejected ? 0 : 1,
    limit: 0,
  });
  return { passed: checks.every(check => check.passed), checks };
}
