# POP Physics and Validation

## Target speed is not guaranteed flow speed
The 1,050 ft/s default and 1,300 / 830 / 600 ft/s presets are requested target/reference speeds, not guaranteed outcomes. Actual flow depends on upstream pressure and temperature, pressure ratio, gas properties, piston/driver dynamics, losses, geometry, and outlet pressure.

At ordinary room temperature, sound speed in air is approximately 1,125 ft/s. Thus 1,050 ft/s is near sonic and 1,300 ft/s is supersonic under typical ambient conditions. An incompressible-only model is inappropriate for these cases.

## Launch source
Initial dimensions:
- Tube length: 18.5 in.
- Tube inside diameter: 0.2255 in.
- Driver/piston plug: nominally 0.5 in long, intended to seal against tube ID.
- Component inlet at downstream end.

A physically faithful transient model of a sealed moving piston compressing air requires more than tube dimensions and a target speed. Inputs include piston mass, initial position and motion/force history; initial gas pressure and temperature; gas model; leakage/friction; outlet/back pressure; wall roughness; and heat-transfer assumptions.

Distinguish piston speed from gas speed. They are not interchangeable. A simplified target-speed boundary mode may be offered, but must be labeled and checked for consistency with source conditions.

## Solver roadmap
1. Tracer-only demonstrator and analytic duct estimates, explicitly illustrative.
2. Transient quasi-1D compressible model for launch tube and simple passages.
3. Compressible 2D planar and axisymmetric finite-volume solvers with conservative variables and shock-capable numerical fluxes.
4. Reduced-order quasi-3D linked slices/networks.
5. Reduced-resolution 3D compressible solver or validated solver-library integration.

Select a production solver only after checking license, platform support, compressible-flow capability, mesh formats, and validation evidence.

## Phenomena
Compressibility, density variation, choking, expansion/compression waves, shocks where applicable, wall friction, boundary layers, separation, recirculation, secondary flow, and heat transfer. Each mode must state what it includes, approximates, or omits.

## Boundary conditions
Model the inlet source as a configurable time-dependent source. Model outlets with pressure/outflow boundaries unless another justified condition is specified. Detect openings, but ask when a secondary opening's role is ambiguous. A sealed connector is a no-leak interface condition; verify mesh/interface integrity.

## Tracers
Passive tracers are visual markers advected by computed velocity, not molecules and not part of the flow solution. Use a bounded pool, deterministic replay seed, and field interpolation. Cull on domain exit, configured speed threshold, or maximum age. Tracer culling must not suppress physical recirculation.

## Validation
Test unit conversion and geometry; isentropic nozzle and choking benchmarks; normal shock and shock-tube benchmarks; compressible duct/friction cases; mesh refinement; mass, momentum, and energy conservation; and reduced-dimensional comparisons against selected 3D cases. Report residuals, conservation imbalance, mesh quality, and warnings.

## Accuracy labels
- Illustrative: visual behavior only.
- Estimated: reduced-order result with assumptions.
- Solver-backed: numerical solution within documented validation envelope.
- Out of validated range: warn and avoid false precision.