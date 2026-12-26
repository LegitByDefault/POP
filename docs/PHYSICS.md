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
## Outlet pressure estimate and solver development status

The UI includes a limited low-speed outlet estimate. It accepts an independently specified air velocity, air density, and ambient reference pressure, then calculates dynamic pressure using

    q = 0.5 × ρ × V²

It does **not** calculate outlet static pressure from imported geometry. The ambient reference is an assumption, and the estimate omits geometry-dependent losses, turbulence, separation, shocks, and transient effects. The tracer speed multiplier is a display control, not a physical velocity input.

A transient 1D ideal-gas Euler prototype is available only as a numerical-development benchmark. It uses a first-order Rusanov finite-volume flux and SSP-RK2 time integration. Its Sod shock-tube benchmark checks positive states, pressure-profile error against an exact Riemann reference, grid-refinement trend, uniform-flow preservation, and stationary-boundary mass conservation. A successful benchmark does not validate a prediction for an imported part.

**The geometry-coupled solver is not implemented.** The current imported files are surface triangle meshes; they are not a validated fluid-volume mesh. The 1D benchmark does not extract the internal flow passage, represent changing cross-sectional area, resolve three-dimensional recirculation, or calculate viscous wall losses. It also does not couple a moving piston to the gas pressure field.

Before a final solver-backed outlet result is enabled, the application must implement and validate all of the following:

1. Identify and orient a watertight fluid-domain volume from the imported solid or an explicitly supplied internal-flow volume; reject ambiguous, open, self-intersecting, or non-manifold solver domains.
2. Generate and quality-check a volume mesh with boundary labels for inlet, outlet, walls, and moving piston. Surface triangle count alone is not a CFD mesh.
3. Solve compressible conservation of mass, momentum, and total energy on the geometry-resolved volume mesh, including viscous stresses, thermal transport, no-slip wall conditions, and documented wall roughness / turbulence treatment where the operating regime requires it.
4. Account for geometry-dependent pressure losses by resolving contractions, expansions, bends, separation, and wall shear in the flow field; do not add an arbitrary loss coefficient to disguise missing geometry physics.
5. Couple piston motion to gas pressure through a documented piston mass, effective area, stroke, initial position/velocity, and applied force or load. Enforce moving-wall flux and coupled momentum/energy conservation, including contact or end-stop handling where configured.
6. Sample static pressure over the user-confirmed outlet boundary and report area-weighted mean, minimum, maximum, pressure reference, units, mass flow, Mach / Reynolds ranges, residual history, conservation imbalance, mesh quality, and convergence status.
7. Validate against canonical compressible duct, nozzle, shock, viscous-loss, and moving-piston benchmarks, then perform mesh/time-step refinement and selected comparisons against an independent reference solver or published experimental data.

Until these gates pass, the UI must label the 1D mode as a benchmark and must not show its outlet value as the imported design's calculated pressure. A green build is a software check, not a CFD validation result.


## Current moving-piston benchmark

The experimental piston panel implements a separate lumped 0D adiabatic gas-chamber model. It accepts piston mass, face area, stroke, clearance volume, initial gas pressure, ambient pressure, applied compression force, and simulation duration. It advances piston motion against the gas pressure computed from an ideal-gas isentropic relation, enforces rigid travel stops, and reports chamber pressure and piston state. Its self-checks cover stationary equilibrium, force-driven motion, the adiabatic pressure-volume invariant, pressure rise under compression, stroke limits, and finite positive states.

This is a piston/gas coupling benchmark, **not** the requested moving piston inside the imported 3D passage. It has no spatial flow field, no inlet/outlet exchange, no wall friction or leakage, and no geometry-resolved pressure loss. Do not interpret its chamber pressure as the outlet pressure of an imported design.


## Explicit fluid-volume mesh input groundwork

The solver-preparation code now includes a deliberately limited Gmsh 2.2 ASCII parser for linear tetrahedral volume cells and explicitly named triangular boundary facets. It checks positive cell volumes, duplicate or unmatched boundary faces, exterior-face coverage, and the required `inlet`, `outlet`, and `wall` physical groups. A `piston` group is recognized and reported as a prerequisite for moving-boundary coupling.

Gmsh node coordinates are kept in their native file unit until a user-confirmed length scale is applied. The SI conversion routine scales coordinates and volumes consistently; it does not guess whether a file uses metres, millimetres, or another unit. Binary Gmsh, other Gmsh versions, high-order tetrahedra, and quadrilateral boundary facets are rejected rather than silently misread.

This is **mesh-ingestion groundwork only**. It is not yet connected to the import UI, does not generate a volume mesh from STL/OBJ/GLB/glTF surface models, does not calculate fluid fluxes, and does not constitute a 3D CFD solver. A parsed mesh still needs stronger cell-quality and domain-connectivity checks, a boundary-condition setup, a validated compressible finite-volume method, and coupled piston treatment before it can be used for a physical result.


### Finite-volume mesh connectivity groundwork

The mesh module now derives an oriented triangular face table from the SI-converted tetrahedra. Each face records its owner cell, optional neighbor cell, named boundary group, centroid, outward unit normal, and metric area. It also builds per-cell face-index lists and totals boundary areas by group. Regression checks cover SI cubic-volume scaling and the analytic surface area of a one-tetrahedron fixture.

This provides geometric connectivity needed by a cell-centred finite-volume method. The subsequent flux-kernel milestone now evaluates inviscid Euler face fluxes on this topology, but there is still no 3D time integrator or application UI connection.


# 3D tetrahedral Euler flux-kernel milestone

A first 3D compressible-flow numerical kernel now evaluates the inviscid Euler equations on the SI tetrahedral finite-volume face topology. Each cell carries density, three velocity components, and static pressure; the kernel converts these primitive values to conservative mass, momentum, and total-energy states. It computes normal physical fluxes and a local Rusanov (local Lax-Friedrichs) numerical flux, integrates each flux by the actual triangular face area, and applies the same shared-face flux with opposite signs to its two adjacent cells.

Named boundary faces use a transmissive copy of the adjacent cell state unless an explicit named boundary state is supplied to the kernel. This is a flux-operator default for numerical development, not a complete inlet/outlet/wall boundary-condition model. In particular, it does not yet implement no-slip viscous walls, pressure-controlled outlet treatment, time-dependent inlet histories, or moving piston boundaries.

The initial regression fixtures check uniform-state geometric flux balance on one- and two-tetrahedron domains, finite acoustic wave-speed estimates, finite boundary mass flux, shared-face flux evaluation, and rejection of nonphysical negative-pressure states. These are kernel-level consistency checks, not shock-capturing, convergence, or experimental validation of a 3D flow solution.

**Current scope:** the code can now calculate conservative inviscid 3D Euler face fluxes on an explicitly supplied tetrahedral fluid mesh. It does not yet advance those fluxes in time, produce a transient pressure field, calculate viscous/thermal wall losses, derive a fluid volume from imported surface geometry, or couple piston motion. It must not be presented as a calculated outlet pressure for an imported design.


## Pre-test trapped-air initial condition

The tetrahedral solver groundwork now includes an explicit pre-test air initializer. Given a validated SI fluid-volume mesh and user-confirmed initial absolute pressure and temperature, it fills every fluid cell with ideal-gas air at zero initial velocity. It computes density from the selected gas constant, then records per-cell volume, per-cell air mass, total fluid volume, and total initial air mass. This inventory includes blind branches and dead-end cavities **when those spaces are included in the supplied fluid-volume mesh**.

This distinction matters: a blind branch connected to the main passage can begin full of stationary air and then exchange/compress as the test starts; a truly sealed pocket remains isolated only if its geometry and boundary topology represent it as sealed. The initializer does not guess internal cavities from STL/OBJ/GLB/glTF surface geometry, nor does it yet classify trapped pockets or simulate their pressure equalization. Surface-only imports still require a valid fluid-volume extraction/mesh step.

The initializer is an initial-condition and mass-inventory module, not a transient flow solution. The current 3D Euler kernel still needs a time integrator and physically appropriate boundary conditions before it can predict how this initially stationary air accelerates, compresses, vents, or remains trapped. Initial pressure and temperature are explicit inputs; they are not inferred from the fact that a design has not been tested.


## Transient tetrahedral compressible-flow time integration

The fixed-mesh tetrahedral solver advances cell-centred 3D ideal-gas states with a first-order spatial Rusanov flux and SSP-RK2 time integration. Its default mode is inviscid Euler. Named inlet/outlet faces default to transmissive states, while wall and piston-tagged faces default to inviscid slip-wall reflection. It reports transient cell states, pressure summaries by boundary, integrated boundary mass flow, mass-balance error, and Mach / positivity diagnostics.

An opt-in **experimental laminar Navier–Stokes mode** is now connected to the same transient time integrator. When constant dynamic viscosity and thermal conductivity are supplied, each RK stage builds cell-neighbor and reflected no-slip wall ghost stencils, reconstructs velocity and ideal-gas temperature gradients, applies a scalar Barth–Jespersen-style limiter, assembles conservative area-integrated Newtonian/Fourier face fluxes, and adds those viscous contributions to the Euler residual with the documented sign convention. The explicit time step is constrained by both the acoustic/convective CFL estimate and the cellwise viscous/thermal diffusion estimate. The result includes the most restrictive viscous diffusion time-step ceiling and maximum assembled viscous momentum flux.

The application exposes this as a user-selectable experimental laminar option with constant reference-air properties (dynamic viscosity 1.8×10⁻⁵ Pa·s and thermal conductivity 0.026 W/(m·K)). The default remains inviscid. Rank-deficient boundary stencils are rejected instead of assigned guessed gradients. Viscous fluxes at unspecified open boundaries are omitted; this is not a complete inlet/outlet viscous boundary-condition treatment.

Regression coverage now includes a two-cell transient fixture in which the opt-in thermal diffusion changes the pressure field while preserving closed-domain mass and positive states, in addition to the inviscid equilibrium, uniform-flow, topology, and conservation checks. This is an integration check, **not yet canonical Poiseuille/Couette duct validation, mesh/time-step convergence, or independent experimental validation**.

Important remaining limitations: constant-property laminar flow only; no turbulence closure, temperature-dependent transport, non-orthogonal gradient correction, complete open-boundary viscous conditions, geometry-derived fluid-volume extraction from STL/OBJ/GLB/glTF, moving piston coupling, or solver-driven particles. Do not describe the experimental result as a validated engineering pressure prediction. A green software build and internal regression suite do not establish predictive accuracy.

## Laminar Newtonian viscous-flux kernel groundwork

A separate 3D face-flux kernel now evaluates the constant-property Newtonian viscous stress tensor using Stokes' hypothesis (zero bulk viscosity) and Fourier heat conduction. It accepts a cell/face primitive state, caller-supplied velocity and absolute-temperature gradients, dynamic viscosity, thermal conductivity, and an outward unit normal. It returns the viscous momentum and total-energy flux contribution with an explicit sign convention: subtract this contribution from the inviscid Euler flux when assembling the Navier–Stokes flux.

Algebraic regression checks cover zero-gradient equilibrium, the analytic shear stress for a linear Couette velocity profile, zero deviatoric stress for isotropic expansion, Fourier heat-flow direction/magnitude, and rejection of invalid transport data or face normals.

**This is a constitutive face-kernel milestone only.** It does not reconstruct gradients on tetrahedra, impose no-slip wall ghost states, integrate viscous fluxes into the transient solver, select temperature-dependent air properties, or calculate a geometry-dependent pressure drop. It assumes laminar Newtonian flow and constant transport coefficients; it contains no turbulence closure. Until gradient reconstruction, boundary treatment, transient Navier–Stokes integration, and canonical duct/Poiseuille mesh-refinement validation are implemented, the existing 3D solver remains inviscid Euler and must not claim viscous-loss predictions.


## Tetrahedral mesh-neighbor gradient stencils

The laminar transport groundwork now includes a mesh-connectivity adapter that calculates each tetrahedron's SI cell centroid and builds reciprocal neighbor-state samples from the actual shared interior faces in the finite-volume topology. It does not infer neighbors from geometric proximity, and it does not invent boundary ghost states. The resulting samples can be passed to the weighted least-squares velocity/temperature gradient reconstruction.

Regression checks verify analytic tetrahedron centroids and reciprocal state sampling across a shared face. This remains a reconstruction-input milestone: boundary-cell stencils may be geometrically rank-deficient, and the reconstruction routine rejects such stencils rather than fabricating a gradient. Boundary ghost treatment, robust gradient limiting, viscous face-flux assembly, viscous time-step restrictions, and transient Navier–Stokes integration remain unimplemented. The experimental 3D panel still runs the inviscid Euler solver only.


## Boundary-aware wall-gradient stencil milestone

The tetrahedral gradient-stencil builder supports reflected ghost samples on explicitly named solid boundaries (by default, `wall` and `piston`). Velocity is mirrored about the specified wall velocity, imposing a no-slip face value in the least-squares stencil. Thermal treatment is explicit: adiabatic reflection gives zero normal temperature difference, while an isothermal option mirrors temperature about a user-specified wall temperature. Callers may separately opt in named transmissive boundaries for reflected zero-normal-gradient samples; no open-boundary ghost is added by default. Degenerate face geometry, nonphysical owner states, and non-positive reflected temperatures are rejected.

Regression checks exercise stationary- and moving-wall reflection, adiabatic and isothermal temperature treatment, explicit zero-gradient boundary samples, and boundary-group filtering. These samples feed the experimental transient solver's least-squares gradient reconstruction. Zero-gradient ghosts only close the gradient stencil; they do not provide a complete physical inlet/outlet viscous boundary condition, and unspecified open-boundary viscous face fluxes remain omitted.


## Bounded tetrahedral gradient reconstruction

A Barth–Jespersen-style scalar limiter now scales a reconstructed cell gradient when its predictions at the supplied neighboring or wall-ghost sample locations would exceed the local sample-value minimum/maximum. Regression checks verify that an overshooting linear reconstruction is bounded, an admissible affine 3D gradient is left unchanged, and non-finite gradients are rejected.

This is a limiter primitive and regression milestone. It is not yet applied to every primitive variable in the transient solver, and sample-point boundedness alone does not guarantee bounded interpolation over every point of a skewed triangular face. The transient application calculation remains inviscid Euler; viscous face-flux assembly and integration are still outstanding.


## Conservative tetrahedral viscous face assembly

The viscous kernel now has a finite-volume face-assembly primitive. Interior-face primitive states and gradients are averaged between the owner and neighbor cells; the Newtonian/Fourier flux is integrated using the actual triangular face area and contributes equal-and-opposite residuals to the two cells. Explicitly tagged solid-wall faces use the owner-cell gradient and configured wall velocity. Open-boundary viscous fluxes are omitted rather than fabricated until suitable inlet/outlet gradient conditions are implemented.

The returned residual is the viscous contribution and must be subtracted from the inviscid Euler residual. Regression checks cover shared-face conservation, finite shear flux, and omission of unspecified outlet viscous flux. This remains an assembly kernel only: gradient limiting is not yet wired to every primitive field, non-orthogonal correction and complete open-boundary conditions remain outstanding, and the transient application solver still advances inviscid Euler only.


## Explicit viscous diffusion time-step estimate

A laminar diffusion stability estimate is now available for tetrahedral cells. It calculates a local length scale as three times cell volume divided by the sum of that cell's face areas, then estimates momentum and thermal diffusivities from density, constant dynamic viscosity, thermal conductivity, and constant-volume specific heat. The most restrictive cell sets an explicit diffusion time-step ceiling with a configurable safety factor. Regression checks verify inverse scaling when momentum viscosity or thermal diffusivity is doubled and reject invalid transport inputs.

This is a conservative engineering estimate based on a volume-to-surface length metric, not a complete eigenvalue/spectral stability analysis for highly skewed or non-orthogonal cells. The opt-in experimental laminar transient mode now applies it alongside the acoustic/convective CFL limit; the default inviscid mode does not.


## Analytical planar Couette-flow benchmark

A separate one-dimensional cell-centred finite-volume benchmark now advances laminar momentum diffusion between two parallel plates, with the lower plate fixed and the upper plate moving at constant speed. It compares the transient velocity profile with the analytical Fourier-series solution at a fixed dimensionless time. The self-validation runs 12-, 24-, and 48-cell meshes and checks decreasing analytical-profile error, then performs four time-step refinements on a fixed mesh against a much smaller-step reference.

This is an isolated canonical check of the shear-diffusion discretization and its spatial/temporal refinement behavior. It does **not** exercise the imported tetrahedral mesh, the 3D gradient reconstruction, open-boundary conditions, pressure-driven Poiseuille flow, or a geometry-dependent pressure drop. In particular, passing this benchmark does not validate the experimental tetrahedral Navier–Stokes mode as an engineering CFD solver. The next validation gates remain pressure-driven duct/Poiseuille flow, wall-shear and pressure-drop agreement, tetrahedral mesh/time-step convergence, complete inlet/outlet viscous boundary conditions, and independent reference comparison.


## Pressure-driven planar Poiseuille-flow benchmark

A separate one-dimensional cell-centred finite-volume benchmark now advances momentum diffusion in a channel with stationary no-slip walls and a constant pressure-gradient-equivalent acceleration. At steady state it compares the computed velocity profile with the analytical parabolic solution, runs 12-, 24-, and 48-cell spatial refinements, and compares four time-step sizes with a fine-step reference on a fixed grid. The benchmark uses normalized unit properties and forcing so it checks the canonical laminar profile and numerical refinement without pretending to represent a particular imported design.

This is a standalone 1D benchmark, not a pressure-drop calculation on the imported tetrahedral volume. It does not yet establish wall-shear stress or pressure-drop accuracy in the 3D transient solver, and it does not test nonuniform passages, contractions, expansions, separation, or moving boundaries. The Couette and Poiseuille benchmarks are useful canonical checks, but both still need to be complemented by tetrahedral 3D mesh/time-step convergence and independent reference comparisons before calculated outlet pressure can be treated as predictive.


## Transient wall-shear diagnostics

When the experimental constant-property laminar transport option is enabled, the transient tetrahedral solver now reports tangential viscous traction on each named solid-wall boundary (by default `wall` and `piston`). It uses the final reconstructed wall-face viscous momentum flux, removes its normal component, and reports wall area, area-weighted mean shear magnitude, peak shear magnitude, and face count. The workspace displays these values in pascals alongside the existing area-weighted adjacent-cell static-pressure and boundary mass-flow summaries. A quiescent uniform-state regression checks that the reported wall shear is zero within numerical tolerance.

These are solver-derived diagnostics for the supplied tetrahedral mesh, not yet an independently validated geometry-loss prediction. The existing first-order spatial flux, reconstructed/limited gradients, constant transport properties, incomplete open-boundary viscous conditions, and absence of turbulence and moving-piston coupling remain important limitations. A geometry-resolved pressure-drop benchmark with independent reference values and mesh/time-step convergence is still required before treating pressure loss or wall shear as engineering predictions.


## Three-dimensional rectangular-duct pressure-drop reference groundwork

A standalone analytical reference utility now evaluates fully developed laminar pressure drop in a straight rectangular duct from duct length, width, height, constant dynamic viscosity, and volumetric flow rate. It uses the classical odd-mode Fourier-series correction for finite aspect ratio, including the square-duct constant and the wide-channel parallel-plate limit. Regression checks cover positive finite output, linear scaling with flow rate, viscosity, and length, the square-duct correction, the wide-duct limit, and rejection of nonphysical inputs. The workspace exposes these reference checks.

A pressure-driven tetrahedral duct benchmark has now been added as a separate experimental harness. It generates three structured tetrahedral mesh resolutions for a rectangular duct, applies distinct inlet/outlet pressure states and no-slip walls, advances the transient laminar solver, regresses the computed cell-pressure field to recover an axial pressure drop, obtains the final instantaneous outlet flow from the numerical boundary flux and separately retains the whole-run time-averaged flow, and obtains area-averaged wall shear from the solver's viscous wall diagnostic. It compares the fitted pressure drop directly with the independently imposed pressure difference, independently inverts the analytical rectangular-duct resistance to predict flow from that pressure difference, and checks time-averaged numerical flow against that prediction; each generated mesh now measures tetrahedron mean-ratio quality and derives connected components from shared faces instead of hardcoding metadata, and the instantaneous outlet diagnostic uses the same SLAU2 flux as the transient solver; wall shear is checked against the pressure-force momentum balance. The workspace exposes these mesh runs and checks.

**This is benchmark groundwork, not yet a passed validation.** The harness now runs for 2.0 ms (four times the previous 0.5 ms duration) with a larger step ceiling, giving the pressure-driven transient substantially more physical time to develop. It reports the ratio of final instantaneous outlet flow to whole-run mean flow as a transient-development indicator. It also repeats the coarsest tetrahedral case at four successively halved acoustic and viscous CFL values, holding mesh and physical end time fixed, and reports pressure drop, wall shear, outlet flow, and differences from the finest-step run. This is a time-discretization diagnostic, not proof of steady state. The harness uses a constant-property Newtonian fluid with deliberately elevated viscosity to keep the experimental run tractable, and first-order tetrahedral fluxes. It does not yet establish a fully developed steady state or prove spatial convergence of the pressure-driven duct solution. A green build only establishes that the harness compiles; the runtime benchmark must be executed and its measured results inspected before this milestone can be accepted.

## Conservative pressure projection and tetrahedral velocity reconstruction

The 3D finite-volume groundwork now includes a cell-centred pressure-correction Poisson operator and a conservative face-flux projection. The projection accepts one predicted oriented volume flux per mesh face, assembles a pressure-correction system using the same two-point transmissibility used to correct each shared face flux, and checks the resulting cell-by-cell continuity residual. Internal-face corrections are shared with equal-and-opposite signs. Every disconnected fluid component must have a pressure-correction reference, and unsupported non-orthogonal connections are rejected rather than silently treated as orthogonal.

The continuity audit uses the configured linear-solver tolerances by default, with optional explicit absolute and relative continuity limits. A manufactured two-cell fixture checks the pressure solve, conservative shared-face update, corrected continuity, impermeable-wall flux rejection, and missing pressure-reference rejection.

A separate tetrahedral velocity reconstruction module recovers a cell-centred vector from the four oriented face-normal volume fluxes of each tetrahedron using an area-weighted least-squares fit. Its manufactured test recovers a known constant 3D velocity field from exact face fluxes and reports the maximum face-normal reconstruction residual and a pivot-conditioning diagnostic. A composed pressure-correction stage now applies the conservative shared-face correction and immediately reconstructs cell-centred velocity from the corrected face fluxes; its regression checks that the reconstructed vectors are finite and reproduce the corrected face-normal velocities within tolerance.

**These are pressure/flux and kinematic reconstruction components, not by themselves a complete incompressible Navier–Stokes solver.** The repository now also contains a transient fixed-mesh fractional-step coupling path that orchestrates the implicit-diffusion momentum predictor, pressure-gradient forcing, optional upwind convection, conservative face-flux pressure projection, and cell-velocity reconstruction. The predictor still omits implicit convection linearization and the complete cross-component Newtonian stress-divergence operator. The projection remains restricted to meshes within its configured two-point-flux non-orthogonality limit. The transient compressible Euler/experimental laminar solver remains a separate fixed-mesh explicit solver. Do not infer that these components resolve the low-Mach steady sudden-expansion problem or validate geometry-dependent loss coefficients.

The integrated coupling path is an important algorithmic step, but it is not yet an independently validated quantitative flow solver. Its regressions include one- and two-cell coupling cases and a cross-sectionally subdivided triangular-prism duct (120 tetrahedra across ten axial segments). The duct case checks connected topology, finite fields, positive pressure-driven outlet flow, global inlet/outlet flow balance, response to a doubled pressure drop, iterative convergence, cell continuity, and impermeable walls. Its single-triangle cross-section is deliberately under-resolved; these checks do not establish a correct velocity profile, flow rate, pressure drop, or wall shear against an independent physical reference. The next acceptance milestone is a cross-sectionally refined canonical duct with independently prescribed analytical reference values, followed by spatial and temporal refinement. Non-orthogonal correction and mesh-refinement sensitivity remain required before design predictions can be trusted.


## Transient pressure–velocity coupling stage

A first composed transient incompressible fractional-step path is now present in `tetraPressureVelocityCoupling3D.ts`. It initializes a shared face-volume-flux field, applies a conservative pressure projection, reconstructs cell velocity from the corrected fluxes, then repeats a momentum predictor, predicted face-flux construction, pressure correction, and velocity reconstruction. The cell pressure is updated by the pressure-correction field at each step. Pressure gradients are reconstructed with a boundary-aware Green–Gauss face sum, including prescribed values on named pressure boundaries and zero-normal-gradient extrapolation on other boundaries. A manufactured affine-pressure test and a constant-field preservation test cover the Green–Gauss operator.

The composed coupling stage is included in `Run 3D solver self-validation`. In addition to the one-tetrahedron zero-flow and pressure-driven integration cases, the suite exercises a two-cell shared-face case and a 120-tetrahedron triangular duct made from ten axial segments and four cross-sectional triangles. The duct regression checks a single connected component derived from shared tetrahedral faces (176 internal faces, four inlet faces, four outlet faces, and 120 wall faces), positive tetrahedron volumes, measured non-degenerate tetrahedron mean-ratio shape quality, and analytical prism volume, analytical inlet/outlet cross-sectional and wall surface areas, and the independently reconstructed face non-orthogonality metric cross-checked against the pressure-projection operator's own reported metric and configured 0.99 limit, manufactured divergence-free uniform axial and linear-shear flux fields that must survive pressure projection, plus exact cell-velocity reconstruction of the uniform field, finite pressure/velocity/flux fields, positive outlet flow, inlet/outlet flow balance, increased flow under a doubled prescribed pressure drop, iterative velocity/continuity convergence, and zero stationary-wall leakage. These are algorithmic and conservation checks, not analytical accuracy checks: the triangular cross-section has only four triangles and remains too coarse to establish a converged cross-sectional velocity profile or wall shear. The routine is a transient fixed-mesh fractional-step method, not a converged steady SIMPLE solver. It currently uses the restricted two-point pressure projection, implicit-diffusion momentum predictor, first-order upwind convection from the previous conservative face mass flux, and a cell-centred Green–Gauss pressure gradient. Non-orthogonal correction, full vector Newtonian stress, robust boundary-condition treatment for general moving walls, independently referenced canonical 3D accuracy tests, and a steady convergence study remain required before using this as a validated design solver.

## Implicit tetrahedral momentum-diffusion predictor groundwork

An additional backward-Euler finite-volume kernel now assembles and solves the transient viscous-diffusion part of all three momentum components on a tetrahedral mesh. It uses cell-volume transient coefficients, shared-face orthogonal diffusion conductances, and explicitly named no-slip velocity or zero-gradient boundary conditions. The same symmetric positive-definite sparse solver is used for each velocity component. Unsupported non-orthogonal faces are rejected, and the kernel checks finite geometry, positive material/time properties, and boundary-name consistency.

Its manufactured one-cell tests check preservation of a uniform velocity field under zero-gradient boundaries and the analytical implicit damping caused by prescribed no-slip walls. These checks are included in **Run 3D solver self-validation**.

**This is not yet the complete momentum predictor or a Navier–Stokes solve.** It includes an optional cell-centred pressure-gradient source in the momentum right-hand side, with a manufactured constant-gradient acceleration check. It also accepts oriented face mass flows and adds a conservative first-order upwind convective momentum flux explicitly to the predictor right-hand side. Supplied face mass flows are checked for cell-by-cell continuity before the momentum update. On prescribed no-slip boundaries, the face mass flow must also match the normal mass flux implied by the wall velocity (including zero flux for a stationary wall). The regression suite includes a balanced one-cell case, a two-tetrahedron shared-face transfer case, rejection of an unbalanced cell flux, rejection of mass leakage through a stationary wall, and rejection of an inflow face without a prescribed inlet velocity. It still omits implicit convection linearization and the full cross-component Newtonian stress-divergence operator, and it has not yet been integrated into a pressure–velocity iteration. The next coupling work must add those terms with consistent face fluxes, then connect the predictor to pressure correction and iterate to convergence. The diffusion-only kernel must not be interpreted as solving the user's sudden-expansion benchmark or as validating a steady-flow loss coefficient.
The predictor can also accept an explicit cell-centred gradient of velocity divergence, reconstruct it from a supplied divergence field, reconstruct it from the prior cell-velocity field, or derive it from a supplied conservative face-volume-flux field. The resulting constant-viscosity Newtonian correction μ/3 ∇(∇·u) is still an intermediate source term: its face-flux mode uses the actual shared-face continuity field, but a complete vector stress-divergence discretization, non-orthogonal treatment, and converged pressure–velocity coupling remain outstanding.
A separate boundary-aware Green–Gauss gradient operator is used for conservative face-flux divergence: it first forms cell divergence from equal-and-opposite shared-face fluxes, then sums face values and area normals over each cell. Prescribed boundary values are used for named Dirichlet faces; other boundaries use owner-cell extrapolation. This avoids rejecting valid boundary cells merely because they have fewer than three independent interior neighbors, but it is a first-order boundary treatment and requires accuracy validation on refined meshes.

A weighted least-squares scalar-gradient utility reconstructs gradients from supplied cell-centred scalar values and neighbor stencils. It converts mesh-native cell-center coordinates to SI meters using the mesh's declared scale, derives neighbor stencils from finite-volume interior-face topology, validates face incidence/orientation, and rejects boundary stencils without enough independent neighbors. A second utility reconstructs cell-centred velocity gradients component-by-component, takes their trace to obtain ∇·u, and then reconstructs ∇(∇·u) using supplied full-rank neighbor stencils. Its manufactured affine-velocity regression checks constant divergence and zero divergence gradient. A topology-based variant derives a two-ring face-connected stencil from the tetrahedral mesh and rejects cells whose stencil remains rank-deficient. The momentum predictor now has an opt-in mode that computes this divergence-gradient correction directly from its previous cell-velocity field, and a separate mode that derives cell divergence from one conservative owner-oriented volume flux per mesh face before reconstructing its gradient. The face-flux path applies each internal face flux with equal and opposite signs to its adjacent cells and divides each cell's net outward flux by its SI volume; a regression verifies the finite-volume divergence calculation and rejects rank-deficient gradient stencils. It can alternatively accept a supplied cell-centred divergence field or explicit gradient, with conflicting modes rejected. When the same face field is also supplied to the momentum convection term, the predictor verifies face-by-face that mass flow equals the constant-density value ρ times volume flow; inconsistent paired fluxes are rejected. This provides a continuity-consistent divergence input when the caller supplies the pressure-projected face flux, but does not itself run the projection or establish converged pressure–velocity coupling. It remains an intermediate stress correction rather than a complete Navier–Stokes solver.


## Imported-mesh driven-flow boundary conditions

The imported-mesh transient workspace now drives its named `inlet` with the solver's subsonic reservoir boundary condition, using the configured inlet pressure as total pressure and the configured temperature as total temperature. The named `outlet` receives a pressure-only subsonic boundary condition at the configured ambient static pressure. This replaces the previous zero-velocity full-state inlet and transmissive outlet. The reservoir and pressure-only characteristic boundary routines have separate solver validation coverage.

This is a more physically appropriate boundary-condition pairing for a pressure-driven, subsonic open-domain experiment; it does not make the transient Euler calculation a validated CFD prediction. The workspace still depends on an externally generated, correctly tagged Gmsh tetrahedral fluid-volume mesh, and the selected viewport inlet-to-mesh mapping does not yet independently verify a selected viewport outlet. Geometry-dependent losses, viscous open-boundary treatment, mesh/time-step convergence, and comparison against an independent reference remain outstanding.
