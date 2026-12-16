# POP — Particle / Airflow Visualization

POP is a Windows-first engineering visualization application for exploring pressure-driven airflow through imported 3D designs. Android is a planned target; the core simulation and geometry model should remain portable.

**Phase:** Product definition and architecture.

## Product principles
- Understand geometry; do not merely flatten a 3D model into a picture.
- Preserve original 3D geometry while deriving lower-cost simulation representations.
- Never silently accept an ambiguous or invalid attachment.
- Keep solver, geometry pipeline, and renderer separate.
- Make assumptions and limitations visible.
- Prefer validated approximations over false precision.

## Initial operating assumptions
- Windows desktop first; Android planned.
- Default target/reference airspeed: **1,050 ft/s**.
- Presets: **1,300, 830, and 600 ft/s**; custom values allowed.
- Launch tube: **18.5 in long**, **0.2255 in ID** by default.
- Nominal **0.5 in attachment feature**.
- One active component at a time.
- Tracers are visualization markers, not molecules; remove them on domain exit, low speed, or age limit.

These speeds are targets, not guaranteed physical results. Actual flow depends on pressure, temperature, gas state, source dynamics, losses, and geometry.

## Planned simulation modes
1. Axisymmetric 2D — efficient for rotationally symmetric passages.
2. Planar 2D — selected cross-section; may miss out-of-plane flow.
3. Multi-section / quasi-3D — linked slices with explicit limitations.
4. Reduced-resolution 3D — lower-cost volumetric representation.

## Documentation
- Product specification: docs/PRODUCT_SPEC.md
- Physics and validation: docs/PHYSICS.md
- Architecture: docs/ARCHITECTURE.md
- 3D model authoring: docs/MODEL_AUTHORING.md

POP is an engineering visualization and exploration tool, not a certified design or safety instrument. Early versions must distinguish illustrative output from validated solver results.