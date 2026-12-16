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
- simulation-api: typed inputs, run lifecycle, progress, warnings, results.
- source-model: launch tube and piston/driver boundary conditions.
- solver: quasi-1D, planar 2D, axisymmetric 2D, quasi-3D, later 3D.
- visualization: tracer pool, streamlines, scalar fields, section planes.
- project: versioned serialization and reproducibility metadata.

## Project data
Store source model/checksum, original units and transform, attachment candidate and confirmed inlet axis, outlet definitions, tube dimensions, gas/source conditions, requested target and achieved results, simulation mode/solver version, mesh settings, warnings/convergence, and visualization settings. Normalize geometry internally to SI units.

## Performance
Run solver off the UI thread; support cancellation/progress; cap tracer count and render rate; cache geometry-derived data; use adaptive refinement only where justified; degrade visualization before compromising solver correctness; expose resource budgets.

## Development sequence
1. Product and geometry contracts.
2. Desktop shell and sample model.
3. Fixed inlet and attachment validation.
4. Tracer-only visualization clearly labeled illustrative.
5. Geometry import and section generation.
6. Validated quasi-1D compressible source/flow model.
7. Axisymmetric and planar compressible solvers.
8. Quasi-3D and reduced-resolution 3D.
9. Android client and tuning.