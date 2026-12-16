# POP Product Specification

## Vision
Connect one imported 3D component to a standardized inlet, configure a pressure-driven airflow scenario, and visualize air movement. Preserve original geometry and coordinates while deriving lower-cost simulation representations.

## Workspace
- Main viewport for geometry, tracers, streamlines, section planes, and scalar overlays.
- Fixed inlet at the right edge, nominal 0.5 in attachment feature.
- Upstream launch tube: 18.5 in long and 0.2255 in ID by default.
- Exactly one active component.
- Component geometry and mass extend left of the connector; the connector remains fixed.
- The upstream extension is simulation equipment, not part of imported geometry.
- Treat the interface as sealed only after validation.

## Import and connection
1. Import model and preserve source, units, coordinates, and geometry.
2. Find blue-coded attachment geometry.
3. Infer candidate face/region, center, normal, axis, and dimensions.
4. Preview the proposed connection.
5. Check topology, face orientation, local thickness, opening continuity, scale, units, and connector compatibility.
6. Ask for confirmation if multiple candidates or ambiguous geometry exist.
7. Reject invalid geometry with an explanation; never silently snap to another face.
8. Apply a sealed inlet boundary only after successful validation.

Blue is a discovery hint, not proof. Support named CAD faces/groups or semantic tags where possible.

## Particle lifecycle
- Spawn passive tracers at configurable display density/emission rate.
- Advect using the solver's local velocity field.
- Remove tracers when they leave the domain, fall below a configured speed threshold, or exceed maximum age.
- Cap tracer count and adapt rendering quality.
- Pause, resume, reset, and replay.
- Culling tracers must not remove solver state or hide physical recirculation.

## Airspeed settings
Default target/reference: 1,050 ft/s. Presets: 1,300, 830, and 600 ft/s. Custom values and units allowed. Display requested target separately from achieved local, maximum, and average speeds. Do not imply a target is attainable without adequate supply conditions.

## Simulation modes
### Axisymmetric 2D
For rotationally symmetric geometry and boundary conditions. Lowest cost; cannot represent true 3D asymmetry.

### Planar 2D
Selected plane or constant-depth assumption. Fast, but out-of-plane transport and side branches may be omitted.

### Multi-section / quasi-3D
Linked slices, reduced-order coupling, or cross-sectional flow networks. Captures section-to-section variation and branch connectivity, but may miss local 3D vortices and cross-flow.

### Reduced-resolution 3D
Coarse volumetric mesh with refinement near narrow passages, bends, outlets, and high-gradient regions. Best general geometric fidelity among initial options, at higher cost.

Recommend a mode based on geometry checks and allow comparison between modes. Warn when simplification may omit important phenomena.

## In-app instructions
Provide a guided first-run tutorial and searchable help covering import/units, blue marker design, clean geometry/openings, ambiguous candidates, mode selection, inlet settings, interpreting pressure/velocity/temperature/density/flow, warnings/convergence, limitations, and saving/exporting reproducible runs.

## Initial acceptance criteria
- Windows workspace launches.
- Sample component attaches to fixed inlet.
- Invalid/ambiguous candidates rejected or explicitly confirmed.
- Tube dimensions and all four speed settings are configurable.
- Tracers spawn, move, and are culled on exit/low speed/age.
- UI distinguishes illustrative motion from solver-backed results.
- CPU/GPU and particle budgets are configurable.