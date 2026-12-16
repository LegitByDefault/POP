# POP Architecture

## Proposed Windows-first stack

- Desktop shell: Tauri 2.
- UI: TypeScript and React.
- Viewport: Three.js / WebGL initially; WebGPU after capability checks.
- Geometry pipeline: isolated Rust library for import normalization, units, transforms, topology checks, and derived meshes.
- Physics core: Rust modules with a stable platform-neutral API.
- Persistence: versioned project JSON, original model assets, and simulation metadata.
- Android: reuse Rust core where practical; adapt shell, rendering, and input.

This is a proposed stack. Review CFD library licensing, platform support, compressible-flow capability, mesh formats, and validation before choosing a production solver.

## Modules

- app-shell: windowing, menus, project lifecycle, settings.
- workspace-ui: viewport, panels, tutorial, property editors, saved camera presets.
- geometry: import adapters, unit normalization, mesh/topology analysis, attachment detection, transforms, internal cavity and passage graph extraction.
- connection: fixed inlet, candidate scoring, preview, validation, sealed interface.
- cutaway: section-plane generation, clipping controls, adaptive cutaway suggestion, saved section presets. Operates on render geometry only.
- camera: predefined viewpoints, fit-to-model/domain, orbit/pan/zoom; camera state is independent of simulation state.
- path-analysis: continuous inlet-to-exit passage discovery, piston swept-volume validation, minimum-clearance and obstruction diagnostics.
- source-model: launch tube, piston geometry, seal, mass, and prescribed or force/pressure-driven motion.
- solid-dynamics: piston rigid-body state, kinematics, contact/collision, swept-volume tracking.
- simulation-api: typed inputs, run lifecycle, progress, warnings, results.
- solver: quasi-1D, planar 2D, axisymmetric 2D, quasi-3D, later 3D compressible flow.
- moving-boundary-coupling: interfaces for ALE/immersed-boundary or equivalent moving-solid fluid coupling.
- visualization: separate piston renderer, bounded gas-tracer pool, ambient-domain display, streamlines, scalar fields.
- project: versioned serialization and reproducibility metadata.

## Project data

Store source model/checksum, original units and transform, attachment candidate and confirmed inlet axis, outlet definitions, detected piston route and validation report, tube and piston dimensions, piston mass and motion/drive settings, gas state, requested piston-speed target and achieved piston/gas results separately, simulation mode/solver version, mesh settings, visible ambient-buffer extent, cutaway/section settings, camera preset, warnings/convergence, and visualization settings. Normalize geometry internally to SI units.

## Simulation-domain, cutaway, and camera separation

The computational domain must include launch tube, component, and configurable ambient/downstream buffer. The viewport camera is independent of the computational domain. Camera exit must not terminate piston or fluid simulation. Outlet tracers continue into ambient region and are culled by physical-domain/lifetime/speed rules, not screen coordinates.

Cutaway clipping is a rendering-only view over the original model. It must not alter collision geometry, solver mesh, wall boundary conditions, or piston clearance calculations. Generate a default section from the validated inlet-to-outlet route and model geometry; support user-adjustable section planes and saved views. For irregular or non-axis-aligned designs, support multiple clipping planes/section views rather than assuming a single longitudinal plane reveals the route.

## Performance

Run solver off the UI thread; support cancellation/progress; cap tracer count and render rate; cache geometry-derived data; use adaptive refinement only where justified; degrade visualization before compromising solver correctness; expose resource budgets. Treat moving-boundary coupling as a separately validated capability; do not fake it with a piston mesh moving through static fluid geometry.

## Development sequence

1. Product and geometry contracts.
2. Desktop shell and sample model.
3. Fixed inlet and attachment validation.
4. Empty-domain tracer/pressure-wave demonstrator, clearly illustrative.
5. Geometry import, passage graph, swept-volume/path validation, and cutaway rendering.
6. Validated quasi-1D compressible model with piston source and stationary test passage.
7. Coupled piston/flow in simple validated geometries.
8. Axisymmetric and planar compressible solvers where their assumptions hold.
9. Quasi-3D and reduced-resolution 3D moving-boundary capabilities.
10. Android client and tuning.