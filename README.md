# POP — Particle / Airflow Visualization

POP is a Windows-first engineering visualization application for exploring piston-driven, compressible airflow through imported 3D designs. Android is a planned target; the core simulation and geometry model should remain portable.

**Phase:** Product definition and architecture.

## Product principles
- Preserve original 3D geometry while deriving lower-cost simulation representations.
- Never silently accept an ambiguous or invalid attachment.
- Keep solid piston, gas physics, geometry pipeline, and renderer distinct.
- Make assumptions and limitations visible.
- Prefer validated approximations over false precision.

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

POP supports two explicit intended scenarios: a piston physically entering a compatible component passage, and airflow-only through a stationary component. Geometry checks must validate piston clearance before piston-through simulation.

## Simulation modes
1. Axisymmetric 2D.
2. Planar 2D.
3. Multi-section / quasi-3D.
4. Reduced-resolution 3D.

An empty-domain mode must visibly demonstrate piston motion and gas/pressure disturbance dissipation in an ambient buffer. The simulation domain and camera view are independent; particles are not clipped just because they approach a screen edge.

## Documentation
- Product specification: docs/PRODUCT_SPEC.md
- Physics and validation: docs/PHYSICS.md
- Architecture: docs/ARCHITECTURE.md
- 3D model authoring: docs/MODEL_AUTHORING.md

POP is an engineering visualization and exploration tool, not a certified design or safety instrument. Early versions must distinguish illustrative output from validated solver results.