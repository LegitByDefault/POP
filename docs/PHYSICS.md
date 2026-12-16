# POP Physics and Validation

## Clarified physical interpretation

The configured speed presets describe the **moving solid piston/driver**, not the air velocity. Default piston speed is 1,050 ft/s, with presets of 1,300, 830, and 600 ft/s. The air ahead of the piston is driven by the piston and expanding compressed gas; its local velocity, pressure, density, and temperature must be calculated independently. Piston speed and gas speed are never interchangeable.

The intended baseline event is a sealed driver moving down the launch tube and into/through a compatible component passage, displacing and compressing the gas ahead of it. The piston is a distinct solid moving body, not a particle tracer. Its motion, geometry, mass, contact with walls, and interaction with the gas must be represented separately from the fluid field. Whether a piston can physically enter a particular model is a geometry/clearance question: POP must validate passage dimensions, collisions, and possible blockage before running. If the component is intended to remain stationary and only receive airflow, provide a separate **airflow-only** scenario with the piston/driver remaining in the source assembly and an appropriate inlet boundary.

## Source dimensions and operating inputs

Initial nominal dimensions:
- Launch tube length: 18.5 in.
- Launch tube inside diameter: 0.2255 in.
- Piston/driver length: 0.5 in.
- Piston/driver seals against the tube; actual radial clearance and seal model must be specified.
- Component inlet attaches at the downstream end of the launch tube.

A prescribed piston speed is a motion input, not a complete pressure-source specification. A physically faithful transient model also needs piston mass, initial position, drive pressure/force history, initial gas pressure and temperature, gas properties, friction/seal leakage, wall interaction, outlet/back pressure, and thermal assumptions. POP should allow either a prescribed motion profile for controlled studies or a pressure/force-driven piston whose speed emerges from the coupled dynamics. Clearly label which mode is active.

At ordinary room temperature, sound speed in air is approximately 1,125 ft/s. The listed piston speeds are near-sonic or supersonic relative to ambient air, but piston speed alone does not establish the gas Mach number or shock strength. Compressible transient flow and possible shock waves must be considered; an incompressible-only model is not appropriate.

## Visible simulation domain

The viewport must include a configurable **ambient/downstream buffer volume** beyond the component outlet and enough upstream/source space to show the launch sequence. The buffer is part of the computational/display domain, not an invisible screen-edge cutoff. With no component attached, POP must still run an empty-domain demonstration in which the piston advances through the open test volume while the pressure wave and gas disturbance spread and weaken visibly.

A moving piston may leave the camera view after passing through the test section, but its physical state must not be confused with the airflow. The solver domain and camera framing are separate: the simulation must not terminate merely because the piston or tracers leave the viewport. Air tracers that leave a component outlet should continue into the visible ambient buffer and dissipate there according to the solved field and configured visualization rules. Do not delete particles just because they approach a screen edge. If they leave the actual computational domain, apply an explicit outflow boundary and remove them there.

## Solver roadmap

1. Tracer-only demonstrator and analytic estimates, explicitly illustrative.
2. Transient quasi-1D compressible model for launch tube, moving piston, and simple passages.
3. Coupled piston/solid motion and compressible 2D planar or axisymmetric finite-volume flow.
4. Reduced-order quasi-3D linked sections/networks.
5. Reduced-resolution 3D compressible flow with moving-boundary treatment where the piston physically traverses the model.

A piston moving through a component requires a moving-boundary or immersed-boundary/ALE-type treatment, collision/contact handling, and conservative accounting of displaced fluid. It is a substantially more demanding case than a stationary-wall airflow simulation. Build and validate the simpler source and stationary-component cases first, but keep the interfaces capable of adding moving-solid coupling.

## Phenomena

Compressibility, density variation, choking, expansion/compression waves, shocks where applicable, wall friction, boundary layers, separation, recirculation, secondary flow, piston-wall contact, moving-boundary effects, and heat transfer. Each simulation mode must state what it includes, approximates, or omits.

## Boundary conditions

Model the inlet/source as a time-dependent, physically specified piston/driver and gas state. Model component outlets and the ambient buffer with appropriate pressure/outflow conditions. Detect all openings, but ask when a secondary opening's role is ambiguous. A sealed connector is a no-leak interface condition; verify mesh/interface integrity. When the piston enters the component, validate clearance and prevent impossible interpenetration.

## Tracers

Passive tracers are visualization markers advected by the computed gas velocity, not molecules and not part of the flow solution. They are distinct from the solid piston. Use a bounded pool, deterministic replay seed, and field interpolation. Cull tracers after they leave the computational domain, fall below a configured speed threshold, or exceed maximum age. Do not cull merely because they approach the viewport edge. Tracer culling must not suppress physical recirculation or alter solver state.

## Validation

Test unit conversion and geometry; piston kinematics and swept-volume conservation; piston/tube clearance and contact; isentropic nozzle and choking benchmarks; normal shock and shock-tube benchmarks; compressible duct/friction cases; moving-boundary conservation; mesh refinement; mass, momentum, and energy conservation; and reduced-dimensional comparisons against selected 3D cases. Report residuals, conservation imbalance, mesh quality, and warnings.

## Accuracy labels

- Illustrative: visual behavior only.
- Estimated: reduced-order result with assumptions.
- Solver-backed: numerical solution within documented validation envelope.
- Out of validated range: warn and avoid false precision.
## Outlet pressure estimate and solver-backed results

The current UI includes a deliberately limited low-speed outlet estimate. It accepts an independently specified air velocity, air density, and ambient reference pressure, then calculates dynamic pressure using

    q = 0.5 × ρ × V²

and a Bernoulli total-pressure estimate of ambient reference plus dynamic pressure. It does **not** calculate outlet static pressure from the imported geometry. The reference static pressure is an explicit ambient-pressure assumption, not a solved field value. A Mach 0.3 warning flags conditions where the incompressible estimate should not be relied on.

The estimate must remain separate from tracer animation speed: the tracer speed multiplier is a display control, not a physical velocity input. It also assumes a uniform velocity profile at a notional exit plane and omits geometry-dependent losses, turbulence, separation, shocks, and transient effects.

Solver-backed outlet pressure is not implemented yet. The planned result must come from the validated transient compressible solver, sampled on a user-confirmed outlet boundary and reported as a spatial static-pressure field with area-weighted average, minimum, maximum, reference pressure, units, convergence status, conservation diagnostics, and solver/version metadata. Do not populate solver-result fields with the analytic estimate or present the estimate as a measured static pressure. The initial solver milestone remains a validated quasi-1D compressible model before more complex 2D/3D flow.