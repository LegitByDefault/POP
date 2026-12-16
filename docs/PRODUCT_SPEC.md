# POP Product Specification

## Vision

Connect one imported 3D component to a standardized launch tube, configure a piston-driven transient airflow scenario, and visualize the moving solid driver and the gas it displaces. Preserve original geometry and coordinates while deriving lower-cost simulation representations.

## Workspace and 3D visualization

- Main interactive 3D viewport for the imported design, solid piston, gas tracers, pressure/velocity fields, streamlines, section planes, and scalar overlays.
- Fixed inlet at the right edge, nominal 0.5 in attachment feature.
- Upstream launch tube: 18.5 in long and 0.2255 in ID by default.
- Piston/driver nominal length: 0.5 in; actual diameter, seal, and clearance must be validated.
- Exactly one active component.
- Component geometry and mass extend left of the connector; the connector remains fixed.
- The upstream extension is simulation equipment, not part of imported geometry.
- Treat the interface as sealed only after validation.

### Adaptive cutaway

The imported 3D object must be visible during simulation, with an interior cutaway that lets the user see the piston and flow inside it. A lengthwise half-cut through a straight tube is the simplest example, but POP must not assume every model is a straight tube or that the inlet and outlet lie on one axis.

- Generate a default cutaway using the confirmed inlet axis, model bounds, internal cavity, and likely piston travel path.
- For simple tubular geometry, provide a longitudinal half-section that exposes the bore from inlet toward outlet.
- For irregular, branched, folded, compact, or phone-like designs, derive an appropriate section plane or combination of clipping planes from the actual geometry and intended piston route.
- Preserve enough surrounding exterior geometry to maintain spatial context; users should be able to understand where the cut surface lies on the intact object.
- Provide interactive cutaway controls: move/rotate the section plane, adjust cut depth, reverse the removed side, and restore the full exterior.
- Include predefined camera viewpoints such as inlet/side, outlet, top, bottom, front, rear, and along the piston axis. Provide fit-model and fit-simulation-domain views, plus free orbit/pan/zoom.
- Keep camera position, cutaway settings, and simulation coordinates independent. Changing perspective must never alter the physics.
- The cutaway is a rendering/inspection operation only; it must not remove walls from the computational geometry or change the solver domain.

## Physical scenario: mandatory piston traversal

The intended POP piston-through scenario requires the solid piston/driver to physically travel from the launch tube, through the attached design's designated passage, and out beyond the far-side exit into the downstream buffer. This is not an optional airflow-only substitute for the core use case.

The piston is a distinct solid object with its own position, velocity, geometry, and collision/contact state. It is not a gas particle. The gas ahead of and around it is solved separately. The piston continues beyond the model and may disappear from the camera view, but its simulation state is governed by the computational domain, not the viewport.

Before attachment is accepted for a piston-through run, POP must identify a continuous traversable path and validate the swept volume, minimum clearance, bends, transitions, internal obstructions, and a route for displaced gas. If a design cannot physically accommodate the piston, POP must clearly explain the incompatibility and prevent a misleading piston-through run. Do not silently substitute airflow-only mode, shrink the piston, deform the model, teleport the piston, or move it through solid walls. Users can revise the model or its intended passage and run validation again.

The component's cutaway should expose the piston route sufficiently for the user to watch the piston enter, traverse, and exit. For complex paths, allow multiple saved section views or a dynamically oriented cutaway that follows the route while retaining enough context to understand the object's shape.

## Import and connection

1. Import model and preserve source, units, coordinates, and geometry.
2. Find blue-coded attachment geometry.
3. Infer candidate face/region, center, normal, axis, and dimensions.
4. Preview the proposed connection.
5. Check topology, face orientation, local thickness, opening continuity, scale, units, and connector compatibility.
6. Ask for confirmation if multiple candidates or ambiguous geometry exist.
7. Identify the complete piston route from inlet to far-side exit; validate swept volume, clearance, collisions, and gas escape paths.
8. Reject invalid geometry with an explanation; never silently snap to another face or choose a different physical scenario.
9. Apply a sealed inlet boundary only after successful validation.

Blue is a discovery hint, not proof. Support named CAD faces/groups or semantic tags where possible.

## Moving piston settings

Default piston speed preset: 1,050 ft/s. Additional presets: 1,300, 830, and 600 ft/s. These are piston speeds, not airspeeds. Support custom values and units. Also support a pressure/force-driven mode in which piston speed is an output of the coupled simulation. Display piston speed separately from gas velocity.

## Visible domain and dissipation

The simulation viewport must reserve a visible ambient/downstream buffer beyond the model outlet and sufficient source-side space to show the launch. The empty-workspace mode must work without an attached model: show the piston moving through an open test volume and show the pressure/gas disturbance spreading and weakening within the visible domain.

The piston must continue through the attached design and into the downstream buffer. It may pass out of the camera frame after traversing the test section, but camera framing must not terminate the physics. Air tracers must not be removed merely because they approach a screen edge. Tracers exiting a model outlet continue through the ambient buffer and are culled only after leaving the computational domain, reaching the configured low-speed threshold, or exceeding maximum age. Provide viewport framing/zoom controls so users can inspect dissipation without particles appearing to be arbitrarily clipped.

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

Recommend a mode based on geometry checks and allow comparison between modes. Warn when simplification may omit important phenomena or cannot represent moving-solid interaction. Any mode selected for a piston-through run must support the required moving-solid path physics to the stated accuracy level.

## In-app instructions

Provide a guided first-run tutorial and searchable help covering import/units, blue marker design, clean geometry/openings, ambiguous candidates, piston path/clearance validation, adaptive cutaway controls, predefined viewpoints, mode selection, piston/source settings, interpreting pressure/velocity/temperature/density/flow, warnings/convergence, limitations, and saving/exporting reproducible runs.

## Initial acceptance criteria

- Windows workspace launches.
- Sample component attaches to fixed inlet.
- Invalid/ambiguous candidates rejected or explicitly confirmed.
- Tube dimensions, piston dimensions, and all four piston-speed settings are configurable.
- Cutaway reveals the interior and piston path without changing simulation geometry.
- Predefined viewpoints and interactive section-plane controls work for non-axis-aligned and irregular designs.
- Piston traverses a validated component and exits into the downstream buffer; incompatible paths are rejected with actionable diagnostics.
- Empty-domain simulation visibly shows piston motion and gas/pressure dissipation.
- Model outlet flows continue into visible ambient buffer; tracers are not clipped at viewport edge.
- Tracers spawn, move, and are culled on domain exit/low speed/age.
- UI distinguishes illustrative motion from solver-backed results.
- CPU/GPU and particle budgets are configurable.