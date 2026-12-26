"""Windows integration fixture for the STEP fluid-domain sidecar.

Uses a synthetic hollow block in place of a STEP file, then executes the same
passage-envelope Boolean, Netgen meshing, .vol adapter and POP mesh validation.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from netgen.occ import Box, Cylinder, Pnt, X
from pop_step_fluid_domain import mesh_fluid_passage


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    body = Box(Pnt(-1.0, -1.0, 0.0), Pnt(1.0, 1.0, 2.0))
    bore = Cylinder(Pnt(-1.5, 0.0, 1.0), X, r=0.35, h=3.0)
    hollow_body = body - bore
    job = {
        "units": "m",
        "inlet": {
            "center": [-1.0, 0.0, 1.0],
            "inward_normal": [1.0, 0.0, 0.0],
            "radius": 0.35,
        },
        "outlet": {
            "center": [1.0, 0.0, 1.0],
            "inward_normal": [-1.0, 0.0, 0.0],
            "radius": 0.35,
        },
        "mesh": {"maxh": 0.15},
    }
    manifest = mesh_fluid_passage(
        hollow_body, job, args.output, "synthetic-straight-bore-fixture"
    )
    manifest["fixture"] = "hollow-block-with-straight-through-bore"
    manifest["scope"] = (
        "Synthetic solid fixture only. STEP import is implemented in the sidecar; "
        "curved, stepped, non-circular, branched and rotated passages are not yet supported."
    )
    (args.output / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
