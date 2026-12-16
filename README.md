# POP — Particle / Airflow Visualization

POP is a Windows-first engineering visualization application for exploring piston-driven, compressible airflow through imported 3D designs. Android is a planned target; the core simulation and geometry model should remain portable.

**Phase:** Product definition and architecture.

## Product principles
- Preserve original 3D geometry while deriving lower-cost simulation representations.
- Never silently accept an ambiguous or invalid attachment.
- Keep solid piston, gas physics, geometry pipeline, and renderer distinct.
- Show the model interior through adaptive cutaway views and predefined camera perspectives.
- Require a physically validated piston-sized route through every attached design in the core piston-through scenario.
- Make assumptions and limitations visible.

## Initial operating assumptions
- Windows desktop first; Android planned.
- Default **piston speed**: 1,050 ft/s.
- Additional piston-speed presets: 1,300, 830, and 600 ft/s; custom values allowed.
- Launch tube: 18.5 in long, 0.2255 in ID.
- Nominal piston/driver length: 0.5 in; diameter, seal, and clearance require validation.
- Nominal 0.5 in attachment feature.
- One active component at a time.
- Gas velocity is calculated separately from piston speed.
- Gas tracers are visual markers, not molecules or the solid piston.

The core attached-model scenario requires the solid piston to travel through the complete design and exit into a visible downstream buffer. POP validates the passage and rejects incompatible geometry rather than faking traversal. The cutaway is adaptive to the design's actual geometry; it is not limited to straight tubes or one fixed section plane.

## Simulation modes
1. Axisymmetric 2D.
2. Planar 2D.
3. Multi-section / quasi-3D.
4. Reduced-resolution 3D.

An empty-domain mode visibly demonstrates piston motion and gas/pressure disturbance dissipation in an ambient buffer. The simulation domain and camera view are independent; particles are not clipped just because they approach a screen edge.

## Documentation
- Product specification: docs/PRODUCT_SPEC.md
- Physics and validation: docs/PHYSICS.md
- Architecture: docs/ARCHITECTURE.md
- 3D model authoring: docs/MODEL_AUTHORING.md

POP is an engineering visualization and exploration tool, not a certified design or safety instrument. Early versions must distinguish illustrative output from solver-backed results.