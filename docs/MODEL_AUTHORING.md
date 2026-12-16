# POP 3D Model Authoring Guide

## Attachment marker
- Color the intended inlet/mating face or region blue.
- Use a distinct, uniform blue material only for the attachment feature.
- Do not color unrelated surfaces blue.
- Prefer a persistent semantic face/group name such as POP_INLET or a metadata tag where supported; color may be lost during export.
- Mark the actual mating surface, not a decorative surface nearby.

## Piston-traversal passage: essential design requirement

POP's core attached-model scenario sends a solid piston from the launch tube, through the component's intended passage, and out through a far-side exit. Design the model with a continuous, unobstructed route that accommodates the piston body and its swept volume.

- Provide a clearly identifiable exit opening and a continuous passage from the blue inlet.
- Ensure the narrowest passage, bends, transitions, and internal features provide sufficient clearance for the piston.
- Avoid internal bridges, blind pockets, abrupt steps, or cross-members that physically block the piston unless the design is intentionally meant to fail POP's compatibility check.
- Provide paths for displaced gas to escape around or ahead of the piston; a fully sealed dead-end can create a different physical condition and must be identified.
- The exit need not be collinear with the inlet. POP's passage analysis and adaptive cutaway must support curved, angled, folded, branched, and compact layouts, subject to the selected solver's capabilities.
- If the design has no continuous piston-sized route, POP will report that it is incompatible with piston-through simulation. POP will not teleport, shrink, deform, or ghost the piston through solid material.

## Geometry expectations

- Model the internal air passage as a continuous cavity.
- Model secondary openings explicitly and identify intended vents/exits where possible.
- Avoid duplicate, self-intersecting, zero-area, or non-manifold faces.
- Ensure wall thickness is meaningful and openings are not accidentally capped.
- Set model units correctly.
- Keep the source coordinate system; POP can apply a validated transform.

## Cutaway-friendly design and viewing

No special straight-through shape is required. POP should derive cutaway views from the actual geometry and validated piston route. Designers can help by using clear internal cavities, named passage regions, and semantic inlet/exit labels. The cutaway is a viewing aid; it does not change the actual model or solver boundaries.

## POP checks

Check units/scale, marker count and connectedness, candidate face normal and axis, connector diameter and mating compatibility, mesh integrity and cavity continuity, inlet-to-exit passage, piston swept volume and clearance, internal obstructions, gas escape paths, main/secondary openings, orientation/interference, and whether the selected simulation mode can capture the geometry.

If multiple blue candidates or an uncertain normal exist, ask the user to select/confirm. Never silently attach to an arbitrary blue region.

## Troubleshooting

If the marker is missing, check whether the export preserved face colors/materials; otherwise use a named group or select the face manually. Correct units before attachment rather than changing connector dimensions to compensate for a scale error.