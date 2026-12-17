export type CouetteBenchmarkRun = {
  cells: number;
  steps: number;
  timeStepS: number;
  normalizedL2Error: number;
  maximumAbsoluteError: number;
};

export type CouetteBenchmarkResult = {
  passed: boolean;
  meshRuns: CouetteBenchmarkRun[];
  timeStepErrors: { diffusionNumber: number; steps: number; l2DifferenceFromReference: number }[];
  checks: { name: string; passed: boolean; value: number; limit: number }[];
};

type CouetteProfile = { values: number[]; steps: number; timeStepS: number };

/**
 * One-dimensional cell-centred finite-volume momentum-diffusion benchmark.
 * Both plates are no-slip; the lower plate is fixed and the upper plate moves
 * at unit speed. This isolated benchmark is not the tetrahedral 3D solver.
 */
function advanceCouetteProfile(cells: number, fourierNumber: number, diffusionNumber: number): CouetteProfile {
  if (!Number.isInteger(cells) || cells < 4 || cells > 256 ||
      !Number.isFinite(fourierNumber) || fourierNumber <= 0 ||
      !Number.isFinite(diffusionNumber) || diffusionNumber <= 0 || diffusionNumber > 0.2) {
    throw new RangeError('Couette benchmark requires 4–256 cells and positive time parameters (diffusion number ≤ 0.2).');
  }
  const heightM = 1;
  const kinematicViscosityM2PerS = 1;
  const plateSpeedMps = 1;
  const spacing = heightM / cells;
  const finalTimeS = fourierNumber * heightM * heightM / kinematicViscosityM2PerS;
  const steps = Math.ceil(finalTimeS / (diffusionNumber * spacing * spacing / kinematicViscosityM2PerS));
  if (!Number.isSafeInteger(steps) || steps > 1_000_000) throw new RangeError('Couette benchmark step cap exceeded.');
  const timeStepS = finalTimeS / steps;
  let velocity = Array.from({ length: cells }, () => 0);
  for (let step = 0; step < steps; step++) {
    const previous = velocity;
    const next = new Array<number>(cells);
    for (let cell = 0; cell < cells; cell++) {
      const left = cell === 0 ? 0 : previous[cell - 1];
      const right = cell === cells - 1 ? plateSpeedMps : previous[cell + 1];
      let laplacian = (right - 2 * previous[cell] + left) / (spacing * spacing);
      if (cell === 0) laplacian -= previous[cell] / (spacing * spacing);
      if (cell === cells - 1) laplacian += (plateSpeedMps - previous[cell]) / (spacing * spacing);
      next[cell] = previous[cell] + kinematicViscosityM2PerS * timeStepS * laplacian;
    }
    velocity = next;
  }
  return { values: velocity, steps, timeStepS };
}

/** Exact transient planar Couette profile from its Fourier-series solution. */
function exactCouetteVelocity(yOverHeight: number, fourierNumber: number): number {
  let value = yOverHeight;
  for (let mode = 1; mode <= 80; mode++) {
    value += 2 * (mode % 2 === 0 ? 1 : -1) / (mode * Math.PI) *
      Math.sin(mode * Math.PI * yOverHeight) *
      Math.exp(-mode * mode * Math.PI * Math.PI * fourierNumber);
  }
  return value;
}

function profileError(values: number[], fourierNumber: number): { l2: number; maximum: number } {
  let sumSquares = 0;
  let maximum = 0;
  for (let index = 0; index < values.length; index++) {
    const exact = exactCouetteVelocity((index + 0.5) / values.length, fourierNumber);
    const error = Math.abs(values[index] - exact);
    sumSquares += error * error;
    maximum = Math.max(maximum, error);
  }
  return { l2: Math.sqrt(sumSquares / values.length), maximum };
}

/**
 * Canonical Couette validation: compare transient momentum diffusion against
 * the analytical Fourier solution, then check spatial and temporal refinement.
 * The temporal sequence is compared with a much smaller-step solution on the
 * same grid to isolate time-integration error from spatial discretization.
 */
export function validatePlanarCouetteBenchmark(): CouetteBenchmarkResult {
  const fourierNumber = 0.2;
  const meshRuns = [12, 24, 48].map(cells => {
    const profile = advanceCouetteProfile(cells, fourierNumber, 0.12);
    const error = profileError(profile.values, fourierNumber);
    return {
      cells,
      steps: profile.steps,
      timeStepS: profile.timeStepS,
      normalizedL2Error: error.l2,
      maximumAbsoluteError: error.maximum,
    };
  });

  const temporalCells = 32;
  const reference = advanceCouetteProfile(temporalCells, fourierNumber, 0.003).values;
  const timeStepErrors = [0.12, 0.06, 0.03, 0.015].map(diffusionNumber => {
    const profile = advanceCouetteProfile(temporalCells, fourierNumber, diffusionNumber);
    const difference = Math.sqrt(profile.values.reduce((sum, value, index) =>
      sum + (value - reference[index]) ** 2, 0) / temporalCells);
    return { diffusionNumber, steps: profile.steps, l2DifferenceFromReference: difference };
  });

  const meshMonotonic = meshRuns[1].normalizedL2Error < meshRuns[0].normalizedL2Error &&
    meshRuns[2].normalizedL2Error < meshRuns[1].normalizedL2Error;
  const timeMonotonic = timeStepErrors.every((entry, index) =>
    index === 0 || entry.l2DifferenceFromReference < timeStepErrors[index - 1].l2DifferenceFromReference
  );
  const bounded = meshRuns.every(run => Number.isFinite(run.normalizedL2Error) &&
    run.maximumAbsoluteError < 0.01) &&
    timeStepErrors.every(entry => Number.isFinite(entry.l2DifferenceFromReference));
  const checks = [
    { name: 'Transient Couette profile agrees with the analytical Fourier solution', passed: bounded, value: meshRuns[2].maximumAbsoluteError, limit: 0.01 },
    { name: 'Analytical-profile error decreases under 12/24/48-cell mesh refinement', passed: meshMonotonic, value: meshRuns[2].normalizedL2Error, limit: meshRuns[0].normalizedL2Error },
    { name: 'Time-integration difference decreases under four time-step refinements', passed: timeMonotonic, value: timeStepErrors[3].l2DifferenceFromReference, limit: timeStepErrors[0].l2DifferenceFromReference },
  ];
  return { passed: checks.every(check => check.passed), meshRuns, timeStepErrors, checks };
}


export type PoiseuilleBenchmarkRun = {
  cells: number;
  steps: number;
  normalizedL2Error: number;
  maximumAbsoluteError: number;
};

export type PoiseuilleBenchmarkResult = {
  passed: boolean;
  meshRuns: PoiseuilleBenchmarkRun[];
  timeStepErrors: { diffusionNumber: number; steps: number; l2DifferenceFromReference: number }[];
  checks: { name: string; passed: boolean; value: number; limit: number }[];
};

type PoiseuilleProfile = { values: number[]; steps: number };

/**
 * One-dimensional finite-volume pressure-gradient/body-force channel benchmark.
 * Both walls are stationary and no-slip. Unit density, viscosity, channel
 * height and pressure-gradient acceleration give u(y)=y(1-y)/2 at steady state.
 * This isolated benchmark does not exercise the tetrahedral 3D solver.
 */
function advancePoiseuilleProfile(cells: number, finalTimeS: number, diffusionNumber: number): PoiseuilleProfile {
  if (!Number.isInteger(cells) || cells < 4 || cells > 256 ||
      !Number.isFinite(finalTimeS) || finalTimeS <= 0 ||
      !Number.isFinite(diffusionNumber) || diffusionNumber <= 0 || diffusionNumber > 0.2) {
    throw new RangeError('Poiseuille benchmark requires 4–256 cells, positive time, and diffusion number ≤ 0.2.');
  }
  const heightM = 1;
  const kinematicViscosityM2PerS = 1;
  const pressureGradientAccelerationMps2 = 1;
  const spacing = heightM / cells;
  const steps = Math.ceil(finalTimeS / (diffusionNumber * spacing * spacing / kinematicViscosityM2PerS));
  if (!Number.isSafeInteger(steps) || steps > 1_000_000) throw new RangeError('Poiseuille benchmark step cap exceeded.');
  const timeStepS = finalTimeS / steps;
  let velocity = Array.from({ length: cells }, () => 0);
  for (let step = 0; step < steps; step++) {
    const previous = velocity;
    const next = new Array<number>(cells);
    for (let cell = 0; cell < cells; cell++) {
      let laplacian: number;
      if (cell === 0) {
        laplacian = (previous[1] - 3 * previous[0]) / (spacing * spacing);
      } else if (cell === cells - 1) {
        laplacian = (previous[cells - 2] - 3 * previous[cells - 1]) / (spacing * spacing);
      } else {
        laplacian = (previous[cell + 1] - 2 * previous[cell] + previous[cell - 1]) / (spacing * spacing);
      }
      next[cell] = previous[cell] + timeStepS *
        (kinematicViscosityM2PerS * laplacian + pressureGradientAccelerationMps2);
    }
    velocity = next;
  }
  return { values: velocity, steps };
}

function exactPoiseuilleVelocity(yOverHeight: number): number {
  return 0.5 * yOverHeight * (1 - yOverHeight);
}

function poiseuilleProfileError(values: number[]): { l2: number; maximum: number } {
  let sumSquares = 0;
  let maximum = 0;
  for (let index = 0; index < values.length; index++) {
    const exact = exactPoiseuilleVelocity((index + 0.5) / values.length);
    const error = Math.abs(values[index] - exact);
    sumSquares += error * error;
    maximum = Math.max(maximum, error);
  }
  return { l2: Math.sqrt(sumSquares / values.length), maximum };
}

/** Pressure-driven channel benchmark with spatial and temporal refinement. */
export function validatePlanarPoiseuilleBenchmark(): PoiseuilleBenchmarkResult {
  const finalTimeS = 1.5;
  const meshRuns = [12, 24, 48].map(cells => {
    const profile = advancePoiseuilleProfile(cells, finalTimeS, 0.12);
    const error = poiseuilleProfileError(profile.values);
    return { cells, steps: profile.steps, normalizedL2Error: error.l2, maximumAbsoluteError: error.maximum };
  });
  const temporalCells = 32;
  const reference = advancePoiseuilleProfile(temporalCells, finalTimeS, 0.003).values;
  const timeStepErrors = [0.12, 0.06, 0.03, 0.015].map(diffusionNumber => {
    const profile = advancePoiseuilleProfile(temporalCells, finalTimeS, diffusionNumber);
    const difference = Math.sqrt(profile.values.reduce((sum, value, index) =>
      sum + (value - reference[index]) ** 2, 0) / temporalCells);
    return { diffusionNumber, steps: profile.steps, l2DifferenceFromReference: difference };
  });
  const meshMonotonic = meshRuns[1].normalizedL2Error < meshRuns[0].normalizedL2Error &&
    meshRuns[2].normalizedL2Error < meshRuns[1].normalizedL2Error;
  const timeMonotonic = timeStepErrors.every((entry, index) =>
    index === 0 || entry.l2DifferenceFromReference < timeStepErrors[index - 1].l2DifferenceFromReference
  );
  const bounded = meshRuns.every(run => Number.isFinite(run.normalizedL2Error) &&
    run.maximumAbsoluteError < 0.01) &&
    timeStepErrors.every(entry => Number.isFinite(entry.l2DifferenceFromReference));
  const checks = [
    { name: 'Pressure-driven channel profile agrees with the analytical parabolic solution', passed: bounded, value: meshRuns[2].maximumAbsoluteError, limit: 0.01 },
    { name: 'Analytical-profile error decreases under 12/24/48-cell mesh refinement', passed: meshMonotonic, value: meshRuns[2].normalizedL2Error, limit: meshRuns[0].normalizedL2Error },
    { name: 'Time-integration difference decreases under four time-step refinements', passed: timeMonotonic, value: timeStepErrors[3].l2DifferenceFromReference, limit: timeStepErrors[0].l2DifferenceFromReference },
  ];
  return { passed: checks.every(check => check.passed), meshRuns, timeStepErrors, checks };
}
