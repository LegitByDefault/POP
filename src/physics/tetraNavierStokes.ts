import type { EulerPrimitive3D, EulerConserved3D } from './tetraEuler';

export type LaminarTransportProperties = {
  /** Dynamic viscosity in Pa·s. Constant-property model for this kernel. */
  dynamicViscosityPaS: number;
  /** Thermal conductivity in W/(m·K). */
  thermalConductivityWPerMK: number;
};
export type PrimitiveGradients3D = {
  /** velocityGradient[velocity component][spatial coordinate], in 1/s. */
  velocityGradientPerS: [[number, number, number], [number, number, number], [number, number, number]];
  /** Absolute-temperature gradient in K/m. */
  temperatureGradientKPerM: [number, number, number];
};
export type NewtonianViscousFlux3D = {
  /** Viscous contribution to the conservative flux, per unit face area. */
  flux: EulerConserved3D;
  /** Symmetric Newtonian stress tensor in Pa, row-major by velocity component. */
  stressPa: [[number, number, number], [number, number, number], [number, number, number]];
  /** Fourier heat-flux vector in W/m², q = -k grad(T). */
  heatFluxWPerM2: [number, number, number];
};

/**
 * Constant-property, laminar Newtonian/Fourier viscous face-flux kernel.
 * Uses Stokes' hypothesis (zero bulk viscosity). The returned viscous flux
 * must be SUBTRACTED from the inviscid Euler flux in the Navier–Stokes
 * conservation law. Gradients are supplied by the caller; this function does
 * not reconstruct them or advance a flow solution.
 */
export function evaluateNewtonianViscousFlux3D(
  state: EulerPrimitive3D,
  gradients: PrimitiveGradients3D,
  transport: LaminarTransportProperties,
  outwardNormal: [number, number, number],
): NewtonianViscousFlux3D {
  if (!Number.isFinite(state.densityKgM3) || state.densityKgM3 <= 0 ||
      !Number.isFinite(state.pressurePa) || state.pressurePa <= 0 ||
      state.velocityMps.length !== 3 || !state.velocityMps.every(Number.isFinite) ||
      !Number.isFinite(transport.dynamicViscosityPaS) || transport.dynamicViscosityPaS <= 0 ||
      !Number.isFinite(transport.thermalConductivityWPerMK) || transport.thermalConductivityWPerMK < 0 ||
      !gradients.velocityGradientPerS.flat().every(Number.isFinite) ||
      !gradients.temperatureGradientKPerM.every(Number.isFinite) ||
      !outwardNormal.every(Number.isFinite) || Math.abs(Math.hypot(...outwardNormal) - 1) > 1e-8) {
    throw new RangeError('Viscous flux requires a physical state, finite gradients and transport properties, and a unit face normal.');
  }

  const mu = transport.dynamicViscosityPaS;
  const gradient = gradients.velocityGradientPerS;
  const divergence = gradient[0][0] + gradient[1][1] + gradient[2][2];
  const stress = Array.from({ length: 3 }, (_, i) =>
    Array.from({ length: 3 }, (_, j) =>
      mu * (gradient[i][j] + gradient[j][i] - (i === j ? (2 / 3) * divergence : 0))
    )
  ) as NewtonianViscousFlux3D['stressPa'];
  const heatFlux = gradients.temperatureGradientKPerM.map(value =>
    -transport.thermalConductivityWPerMK * value
  ) as [number, number, number];

  const momentumFlux: [number, number, number] = [0, 0, 0];
  let viscousWorkFlux = 0;
  let conductiveFlux = 0;
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 3; j++) {
      momentumFlux[i] += stress[i][j] * outwardNormal[j];
      viscousWorkFlux += state.velocityMps[i] * stress[i][j] * outwardNormal[j];
    }
    conductiveFlux += heatFlux[i] * outwardNormal[i];
  }
  return {
    flux: [0, ...momentumFlux, viscousWorkFlux - conductiveFlux],
    stressPa: stress,
    heatFluxWPerM2: heatFlux,
  };
}

/** Algebraic checks for Newtonian shear/normal stress and Fourier conduction. */
export function validateNewtonianViscousFlux3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const state: EulerPrimitive3D = { densityKgM3: 1.2, velocityMps: [3, 0, 0], pressurePa: 101325 };
  const transport: LaminarTransportProperties = { dynamicViscosityPaS: 0.01, thermalConductivityWPerMK: 0.02 };
  const zero: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const noGradient = evaluateNewtonianViscousFlux3D(state, zero, transport, [0, 1, 0]);
  const shear: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 2, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const shearFlux = evaluateNewtonianViscousFlux3D(state, shear, transport, [0, 1, 0]);
  const expansion: PrimitiveGradients3D = {
    velocityGradientPerS: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    temperatureGradientKPerM: [0, 0, 0],
  };
  const expansionFlux = evaluateNewtonianViscousFlux3D(state, expansion, transport, [1, 0, 0]);
  const conduction: PrimitiveGradients3D = {
    velocityGradientPerS: [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
    temperatureGradientKPerM: [10, 0, 0],
  };
  const conductionFlux = evaluateNewtonianViscousFlux3D(state, conduction, transport, [1, 0, 0]);
  const checks = [
    { name: 'Uniform velocity and temperature have zero viscous flux', passed: noGradient.flux.every(value => Math.abs(value) < 1e-14), value: Math.max(...noGradient.flux.map(Math.abs)), limit: 1e-14 },
    { name: 'Linear Couette shear produces analytic Newtonian shear stress', passed: Math.abs(shearFlux.stressPa[0][1] - 0.02) < 1e-14 && Math.abs(shearFlux.flux[2] - 0.02) < 1e-14, value: Math.abs(shearFlux.stressPa[0][1] - 0.02), limit: 1e-14 },
    { name: 'Isotropic expansion has zero deviatoric Stokes stress', passed: Math.max(...expansionFlux.stressPa.flat().map(Math.abs)) < 1e-14, value: Math.max(...expansionFlux.stressPa.flat().map(Math.abs)), limit: 1e-14 },
    { name: 'Fourier heat flux has the correct down-gradient sign and magnitude', passed: Math.abs(conductionFlux.heatFluxWPerM2[0] + 0.2) < 1e-14 && Math.abs(conductionFlux.flux[4] + 0.2) < 1e-14, value: Math.abs(conductionFlux.flux[4] + 0.2), limit: 1e-14 },
    { name: 'Non-unit face normals are rejected', passed: (() => { try { evaluateNewtonianViscousFlux3D(state, zero, transport, [2, 0, 0]); return false; } catch { return true; } })(), value: 0, limit: 0 },
    { name: 'Negative viscosity is rejected', passed: (() => { try { evaluateNewtonianViscousFlux3D(state, zero, { ...transport, dynamicViscosityPaS: -1 }, [1, 0, 0]); return false; } catch { return true; } })(), value: 0, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
