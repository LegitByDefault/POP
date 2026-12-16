export type FlowPrimitive = {
  densityKgM3: number;
  velocityMps: number;
  pressurePa: number;
};

export type FlowCell = FlowPrimitive & {
  positionM: number;
  temperatureK: number;
};

export type ShockTubeInput = {
  cells?: number;
  lengthM?: number;
  finalTimeS: number;
  left: FlowPrimitive;
  right: FlowPrimitive;
  gamma?: number;
  cfl?: number;
};

export type CompressibleFlowResult = {
  cells: FlowCell[];
  timeS: number;
  steps: number;
  gamma: number;
  massKgPerM2: number;
  momentumKgPerM2s: number;
  totalEnergyJPerM2: number;
  outletStaticPressurePa: number;
  outletDensityKgM3: number;
  outletVelocityMps: number;
  minimumDensityKgM3: number;
  minimumPressurePa: number;
  maximumMach: number;
};

type Conserved = [number, number, number];
type State = { u: Conserved; rho: number; velocity: number; pressure: number; energy: number; sound: number };

const GAS_GAMMA = 1.4;
const AIR_GAS_CONSTANT = 287.05;

function toConserved(state: FlowPrimitive, gamma: number): Conserved {
  const { densityKgM3: rho, velocityMps: velocity, pressurePa: pressure } = state;
  if (![rho, velocity, pressure].every(Number.isFinite) || rho <= 0 || pressure <= 0) {
    throw new RangeError('Density and pressure must be finite and positive; velocity must be finite.');
  }
  return [rho, rho * velocity, pressure / (gamma - 1) + 0.5 * rho * velocity * velocity];
}

function decode(u: Conserved, gamma: number): State {
  const [rho, momentum, energy] = u;
  if (!Number.isFinite(rho) || rho <= 0) throw new Error('Non-physical density encountered.');
  const velocity = momentum / rho;
  const internal = energy - 0.5 * momentum * velocity;
  const pressure = (gamma - 1) * internal;
  if (!Number.isFinite(pressure) || pressure <= 0) throw new Error('Non-physical pressure encountered.');
  return { u, rho, velocity, pressure, energy, sound: Math.sqrt(gamma * pressure / rho) };
}

function flux(s: State): Conserved {
  return [s.rho * s.velocity, s.rho * s.velocity * s.velocity + s.pressure, (s.energy + s.pressure) * s.velocity];
}

function rusanov(left: State, right: State): Conserved {
  const fl = flux(left);
  const fr = flux(right);
  const speed = Math.max(Math.abs(left.velocity) + left.sound, Math.abs(right.velocity) + right.sound);
  return [
    0.5 * (fl[0] + fr[0]) - 0.5 * speed * (right.u[0] - left.u[0]),
    0.5 * (fl[1] + fr[1]) - 0.5 * speed * (right.u[1] - left.u[1]),
    0.5 * (fl[2] + fr[2]) - 0.5 * speed * (right.u[2] - left.u[2]),
  ];
}

function derivative(cells: Conserved[], gamma: number, dx: number): Conserved[] {
  const states = cells.map(cell => decode(cell, gamma));
  const interfaces: Conserved[] = [];
  interfaces.push(flux(states[0]));
  for (let i = 0; i < states.length - 1; i++) interfaces.push(rusanov(states[i], states[i + 1]));
  interfaces.push(flux(states[states.length - 1]));
  return cells.map((_, i) => [
    -(interfaces[i + 1][0] - interfaces[i][0]) / dx,
    -(interfaces[i + 1][1] - interfaces[i][1]) / dx,
    -(interfaces[i + 1][2] - interfaces[i][2]) / dx,
  ]);
}

function addScaled(a: Conserved[], b: Conserved[], scale: number): Conserved[] {
  return a.map((v, i) => [v[0] + b[i][0] * scale, v[1] + b[i][1] * scale, v[2] + b[i][2] * scale]);
}

/** First-order Rusanov finite-volume solver for the 1D ideal-gas Euler equations. */
export function solveShockTube(input: ShockTubeInput): CompressibleFlowResult {
  const count = input.cells ?? 400;
  const length = input.lengthM ?? 1;
  const gamma = input.gamma ?? GAS_GAMMA;
  const cfl = input.cfl ?? 0.4;
  if (!Number.isInteger(count) || count < 40 || count > 4000) throw new RangeError('Cell count must be an integer from 40 to 4000.');
  if (!Number.isFinite(length) || length <= 0 || !Number.isFinite(input.finalTimeS) || input.finalTimeS <= 0) throw new RangeError('Domain length and final time must be finite and positive.');
  if (!Number.isFinite(gamma) || gamma <= 1 || gamma > 2 || !Number.isFinite(cfl) || cfl <= 0 || cfl > 0.5) throw new RangeError('Use 1 < gamma <= 2 and 0 < CFL <= 0.5.');

  const left = toConserved(input.left, gamma);
  const right = toConserved(input.right, gamma);
  const dx = length / count;
  let cells: Conserved[] = Array.from({ length: count }, (_, i) => (i < count / 2 ? [...left] : [...right]) as Conserved);
  let time = 0;
  let steps = 0;
  while (time < input.finalTimeS) {
    const states = cells.map(cell => decode(cell, gamma));
    const maxSpeed = Math.max(...states.map(s => Math.abs(s.velocity) + s.sound));
    const dt = Math.min(cfl * dx / maxSpeed, input.finalTimeS - time);
    const first = derivative(cells, gamma, dx);
    const stage = addScaled(cells, first, dt);
    stage.forEach(cell => decode(cell, gamma));
    const second = derivative(stage, gamma, dx);
    cells = cells.map((cell, i) => [
      0.5 * (cell[0] + stage[i][0] + dt * second[i][0]),
      0.5 * (cell[1] + stage[i][1] + dt * second[i][1]),
      0.5 * (cell[2] + stage[i][2] + dt * second[i][2]),
    ]);
    cells.forEach(cell => decode(cell, gamma));
    time += dt;
    steps++;
    if (steps > 200000) throw new Error('Solver exceeded the 200,000-step safety limit.');
  }

  const dxMass = cells.reduce((sum, cell) => sum + cell[0] * dx, 0);
  const dxMomentum = cells.reduce((sum, cell) => sum + cell[1] * dx, 0);
  const dxEnergy = cells.reduce((sum, cell) => sum + cell[2] * dx, 0);
  const decoded = cells.map((cell, i) => {
    const s = decode(cell, gamma);
    return {
      positionM: (i + 0.5) * dx,
      densityKgM3: s.rho,
      velocityMps: s.velocity,
      pressurePa: s.pressure,
      temperatureK: s.pressure / (s.rho * AIR_GAS_CONSTANT),
    };
  });
  const outlet = decoded[decoded.length - 1];
  return {
    cells: decoded,
    timeS: time,
    steps,
    gamma,
    massKgPerM2: dxMass,
    momentumKgPerM2s: dxMomentum,
    totalEnergyJPerM2: dxEnergy,
    outletStaticPressurePa: outlet.pressurePa,
    outletDensityKgM3: outlet.densityKgM3,
    outletVelocityMps: outlet.velocityMps,
    minimumDensityKgM3: Math.min(...decoded.map(c => c.densityKgM3)),
    minimumPressurePa: Math.min(...decoded.map(c => c.pressurePa)),
    maximumMach: Math.max(...decoded.map(c => Math.abs(c.velocityMps) / Math.sqrt(gamma * c.pressurePa / c.densityKgM3))),
  };
}

function exactSodPressure(x: number, time: number): number {
  const gamma = GAS_GAMMA;
  const left = { rho: 1, velocity: 0, pressure: 1 };
  const right = { rho: 0.125, velocity: 0, pressure: 0.1 };
  const soundL = Math.sqrt(gamma * left.pressure / left.rho);
  const soundR = Math.sqrt(gamma * right.pressure / right.rho);
  const pressureFunction = (p: number, side: typeof left, sound: number) => {
    if (p > side.pressure) {
      const a = 2 / ((gamma + 1) * side.rho);
      const b = (gamma - 1) / (gamma + 1) * side.pressure;
      return (p - side.pressure) * Math.sqrt(a / (p + b));
    }
    return 2 * sound / (gamma - 1) * (Math.pow(p / side.pressure, (gamma - 1) / (2 * gamma)) - 1);
  };
  let pStar = 0.5 * (left.pressure + right.pressure);
  for (let i = 0; i < 40; i++) {
    const f = pressureFunction(pStar, left, soundL) + pressureFunction(pStar, right, soundR);
    const delta = Math.max(1e-8, pStar * 1e-5);
    const fp = (pressureFunction(pStar + delta, left, soundL) + pressureFunction(pStar + delta, right, soundR) - f) / delta;
    const next = Math.max(1e-8, pStar - f / fp);
    if (Math.abs(next - pStar) < 1e-12) { pStar = next; break; }
    pStar = next;
  }
  const uStar = 0.5 * (pressureFunction(pStar, right, soundR) - pressureFunction(pStar, left, soundL));
  const xi = (x - 0.5) / time;
  const aStarL = soundL * Math.pow(pStar / left.pressure, (gamma - 1) / (2 * gamma));
  if (xi <= -soundL) return left.pressure;
  if (xi < uStar - aStarL) {
    const sound = 2 / (gamma + 1) * (soundL - 0.5 * (gamma - 1) * xi);
    return left.pressure * Math.pow(sound / soundL, 2 * gamma / (gamma - 1));
  }
  if (xi <= uStar) return pStar;
  const shockSpeed = soundR * Math.sqrt((gamma + 1) / (2 * gamma) * pStar / right.pressure + (gamma - 1) / (2 * gamma));
  if (xi < shockSpeed) return pStar;
  return right.pressure;
}

/** Built-in numerical checks against the Sod shock-tube reference solution. */
export function validateCompressibleSolver(): { passed: boolean; checks: { name: string; passed: boolean; value: number; limit: number }[] } {
  const reference = {
    lengthM: 1,
    finalTimeS: 0.2,
    left: { densityKgM3: 1, velocityMps: 0, pressurePa: 1 },
    right: { densityKgM3: 0.125, velocityMps: 0, pressurePa: 0.1 },
  };
  const resolutions = [100, 200, 400].map(cells => solveShockTube({ ...reference, cells }));
  const errors = resolutions.map(result =>
    result.cells.reduce((sum, cell) => sum + Math.abs(cell.pressurePa - exactSodPressure(cell.positionM, result.timeS)), 0) /
    result.cells.length
  );
  const coarse = resolutions[0];
  const result = resolutions[2];
  const uniform = solveShockTube({
    cells: 80,
    lengthM: 1,
    finalTimeS: 0.01,
    left: { densityKgM3: 1.2, velocityMps: 12, pressurePa: 101325 },
    right: { densityKgM3: 1.2, velocityMps: 12, pressurePa: 101325 },
  });
  const uniformDrift = Math.max(
    ...uniform.cells.map(cell => Math.abs(cell.pressurePa - 101325)),
    ...uniform.cells.map(cell => Math.abs(cell.densityKgM3 - 1.2)),
    ...uniform.cells.map(cell => Math.abs(cell.velocityMps - 12))
  );
  const checks = [
    { name: 'Positive density and pressure', passed: result.minimumDensityKgM3 > 0 && result.minimumPressurePa > 0, value: Math.min(result.minimumDensityKgM3, result.minimumPressurePa), limit: 0 },
    { name: 'Sod shock-tube pressure L1 error at 400 cells', passed: errors[2] < 0.045, value: errors[2], limit: 0.045 },
    { name: 'Pressure error decreases with grid refinement', passed: errors[2] < errors[1] && errors[1] < errors[0], value: errors[2] / errors[0], limit: 1 },
    { name: 'Finite outlet pressure', passed: Number.isFinite(result.outletStaticPressurePa), value: result.outletStaticPressurePa, limit: Number.MAX_VALUE },
    { name: 'Conservative stationary-boundary mass', passed: Math.abs(result.massKgPerM2 - 0.5625) < 1e-8, value: Math.abs(result.massKgPerM2 - 0.5625), limit: 1e-8 },
    { name: 'Uniform-flow preservation', passed: uniformDrift < 1e-8, value: uniformDrift, limit: 1e-8 },
    { name: 'All tested resolutions remain positive', passed: resolutions.every(item => item.minimumDensityKgM3 > 0 && item.minimumPressurePa > 0), value: Math.min(...resolutions.map(item => item.minimumDensityKgM3)), limit: 0 },
    { name: 'Grid-refinement baseline', passed: coarse.steps > 0 && result.steps >= coarse.steps, value: result.steps / coarse.steps, limit: 1 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
