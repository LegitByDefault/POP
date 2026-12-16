# POP 3D Model Authoring Guide

## Attachment marker
- Color the intended inlet/mating face or region blue.
- Use a distinct, uniform blue material only for the attachment feature.
- Do not color unrelated surfaces blue.
- Prefer a persistent semantic face/group name such as POP_INLET or a metadata tag where supported; color may be lost during export.
- Mark the actual mating surface, not a decorative surface nearby.

## Geometry expectations
- Model the internal air passage as a continuous cavity.
- Provide a clearly open main outlet opposite the attachment.
- Model secondary openings explicitly.
- Avoid duplicate, self-intersecting, zero-area, or non-manifold faces.
- Ensure wall thickness is meaningful and openings are not accidentally capped.
- Set model units correctly.
- Keep the source coordinate system; POP can apply a validated transform.

## POP checks
Check units/scale, marker count and connectedness, candidate face normal and axis, connector diameter and mating compatibility, mesh integrity and cavity continuity, main/secondary openings, orientation/interference, and whether the selected simulation mode can capture the geometry.

If multiple blue candidates or an uncertain normal exist, ask the user to select/confirm. Never silently attach to an arbitrary blue region.

## Troubleshooting
If the marker is missing, check whether the export preserved face colors/materials; otherwise use a named group or select the face manually. Correct units before attachment rather than changing connector dimensions to compensate for a scale error.