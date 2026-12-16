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
- workspace-ui: viewport, panels, tutorial, property editors.
- geometry: import adapters, unit normalization, mesh/topology analysis, attachment detection, transforms.
- connection: fixed inlet, candidate scoring, preview, validation, sealed interface.
- source-model: launch tube, piston geometry, seal, mass, and prescribed or force/pressure-driven motion.
- solid-dynamics: piston rigid-body state, kinematics, contact/collision, swept-volume tracking.
- simulation-api: typed inputs, run lifecycle, progress, warnings, results.
- solver: quasi-1D, planar 2D, axisymmetric 2D, quasi-3D, later 3D compressible flow.
- moving-boundary-coupling: interfaces for ALE/immersed-boundary or equivalent moving-solid fluid coupling.
- visualization: separate piston renderer, bounded gas-tracer pool, ambient-domain display, streamlines, scalar fields, section planes.
- project: versioned serialization and reproducibility metadata.

## Project data

Store source model/checksum, original units and transform, attachment candidate and confirmed inlet axis, outlet definitions, tube and piston dimensions, piston mass and motion/drive settings, gas state, requested piston-speed target and achieved piston/gas results separately, simulation mode/solver version, mesh settings, visible ambient-buffer extent, warnings/convergence, and visualization settings. Normalize geometry internally to SI units.

## Simulation-domain and camera separation

The computational domain must include the launch tube, component (if attached), and a configurable ambient/downstream buffer. The viewport camera is independent of the computational domain. Camera exit must not terminate the piston or fluid simulation. Outlet tracers continue into the ambient region and are culled by physical-domain/lifetime/speed rules, not screen coordinates. Empty-domain mode uses a visible open test volume to demonstrate pressure-wave and gas disturbance decay.

## Performance

Run solver off the UI thread; support cancellation/progress; cap tracer count and render rate; cache geometry-derived data; use adaptive refinement only where justified; degrade visualization before compromising solver correctness; expose resource budgets. Treat moving-boundary coupling as a later, separately validated capability; do not fake it with a piston mesh moving through static fluid geometry.

## Development sequence

1. Product and geometry contracts.
2. Desktop shell and sample model.
3. Fixed inlet and attachment validation.
4. Empty-domain tracer/pressure-wave demonstrator, clearly illustrative.
5. Geometry import and section generation.
6. Validated quasi-1D compressible model with piston source and stationary test passage.
7. Coupled piston/flow in simple validated geometries.
8. Axisymmetric and planar compressible solvers.
9. Quasi-3D and reduced-resolution 3D moving-boundary capabilities.
10. Android client and tuning.