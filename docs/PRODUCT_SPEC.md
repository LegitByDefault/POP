# POP Product Specification

## Vision

Connect one imported 3D component to a standardized launch tube, configure a piston-driven transient airflow scenario, and visualize the moving solid driver and the gas it displaces. Preserve original geometry and coordinates while deriving lower-cost simulation representations.

## Workspace

- Main viewport for geometry, solid piston, gas tracers, pressure/velocity fields, streamlines, section planes, and scalar overlays.
- Fixed inlet at the right edge, nominal 0.5 in attachment feature.
- Upstream launch tube: 18.5 in long and 0.2255 in ID by default.
- Piston/driver nominal length: 0.5 in; actual diameter, seal, and clearance must be validated.
- Exactly one active component.
- Component geometry and mass extend left of the connector; the connector remains fixed.
- The upstream extension is simulation equipment, not part of imported geometry.
- Treat the interface as sealed only after validation.

## Physical scenario and modes

The default scenario represents a solid piston/driver propelled through the launch tube and, where the imported passage permits, into/through the component. The piston is rendered as a distinct solid object and its speed is not used as a substitute for gas velocity. The gas ahead of it is solved separately.

Provide two explicit scenario types:
1. **Piston-through-component:** moving solid driver enters the model. Validate passage clearance, contact, collisions, and displaced-fluid paths before simulation.
2. **Airflow-only:** component remains stationary and receives flow from a modeled source boundary; piston does not enter the component.

Do not silently switch between these scenarios. Warn or block a piston-through run if the component passage cannot accommodate the piston.

## Import and connection

1. Import model and preserve source, units, coordinates, and geometry.
2. Find blue-coded attachment geometry.
3. Infer candidate face/region, center, normal, axis, and dimensions.
4. Preview the proposed connection.
5. Check topology, face orientation, local thickness, opening continuity, scale, units, and connector compatibility.
6. Ask for confirmation if multiple candidates or ambiguous geometry exist.
7. For piston-through mode, additionally verify the swept path, minimum clearance, collision risk, and whether displaced gas has an escape path.
8. Reject invalid geometry with an explanation; never silently snap to another face.
9. Apply a sealed inlet boundary only after successful validation.

Blue is a discovery hint, not proof. Support named CAD faces/groups or semantic tags where possible.

## Moving piston settings

Default piston speed preset: 1,050 ft/s. Additional presets: 1,300, 830, and 600 ft/s. These are piston speeds, not airspeeds. Support custom values and units. Also support a pressure/force-driven mode in which piston speed is an output of the coupled simulation. Display piston speed separately from gas velocity.

## Visible domain and dissipation

The simulation viewport must reserve a visible ambient/downstream buffer beyond the model outlet and sufficient source-side space to show the launch. The empty-workspace mode must work without an attached model: show the piston moving through an open test volume and show the pressure/gas disturbance spreading and weakening within the visible domain.

The piston may pass out of the camera frame after traversing the test section, but camera framing must not terminate the physics. Air tracers must not be removed merely because they approach a screen edge. Tracers exiting a model outlet continue through the ambient buffer and are culled only after leaving the computational domain, reaching the configured low-speed threshold, or exceeding maximum age. Provide viewport framing/zoom controls so users can inspect dissipation without particles appearing to be arbitrarily clipped.

## Particle lifecycle

- Spawn passive gas tracers at configurable display density/emission rate.
- Advect using the solver's local gas velocity field.
- Remove tracers after domain exit, configured low-speed threshold, or maximum age.
- Cap tracer count and adapt rendering quality.
- Pause, resume, reset, and replay.
- Culling tracers must not remove solver state or hide physical recirculation.
- The solid piston is never represented by or culled as a gas tracer.

## Simulation modes

### Axisymmetric 2D
For rotationally symmetric geometry and boundary conditions. Lowest cost; cannot represent true 3D asymmetry.

### Planar 2D
Selected plane or constant-depth assumption. Fast, but out-of-plane transport and side branches may be omitted.

### Multi-section / quasi-3D
Linked slices, reduced-order coupling, or cross-sectional flow networks. Captures section-to-section variation and branch connectivity, but may miss local 3D vortices and cross-flow.

### Reduced-resolution 3D
Coarse volumetric mesh with refinement near narrow passages, bends, outlets, high-gradient regions, and moving-piston interfaces. Best general geometric fidelity among initial options, at higher cost.

Recommend a mode based on geometry checks and allow comparison between modes. Warn when simplification may omit important phenomena or cannot represent moving-solid interaction.

## In-app instructions

Provide a guided first-run tutorial and searchable help covering import/units, blue marker design, clean geometry/openings, ambiguous candidates, piston-through versus airflow-only scenarios, clearance checks, mode selection, piston/source settings, interpreting pressure/velocity/temperature/density/flow, warnings/convergence, limitations, and saving/exporting reproducible runs.

## Initial acceptance criteria

- Windows workspace launches.
- Sample component attaches to fixed inlet.
- Invalid/ambiguous candidates rejected or explicitly confirmed.
- Tube dimensions, piston dimensions, and all four piston-speed settings are configurable.
- Empty-domain simulation visibly shows piston motion and gas/pressure dissipation.
- Model outlet flows continue into visible ambient buffer; tracers are not clipped at viewport edge.
- Tracers spawn, move, and are culled on domain exit/low speed/age.
- UI distinguishes illustrative motion from solver-backed results.
- CPU/GPU and particle budgets are configurable.