"""Windows smoke test for the OCCT -> Boolean fluid-domain -> Netgen meshing path.

This is an isolated feasibility fixture, not yet the production POP sidecar.
Requires the Netgen package built with OCCT support.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from netgen.occ import Box, Cylinder, OCCGeometry, Pnt, X


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    # A solid block with a through-bore represents a hollow STEP part.
    # The larger envelope adds inlet/outlet buffer space. Subtracting the
    # part from the envelope extracts the connected surrounding air region,
    # including the bore only because it is open at both ends.
    envelope = Box(Pnt(-2.0, -2.0, -1.0), Pnt(2.0, 2.0, 3.0))
    body = Box(Pnt(-1.0, -1.0, 0.0), Pnt(1.0, 1.0, 2.0))
    bore = Cylinder(Pnt(-1.5, 0.0, 1.0), X, r=0.35, h=3.0)
    hollow_body = body - bore
    fluid_domain = envelope - hollow_body

    geometry = OCCGeometry(fluid_domain)
    mesh = geometry.GenerateMesh(maxh=0.35)
    # Current Netgen Python bindings expose 3D elements as an iterator;
    # older releases exposed GetNE(). Support both APIs.
    if hasattr(mesh, "Elements3D"):
        volume_elements = len(list(mesh.Elements3D()))
    elif hasattr(mesh, "GetNE"):
        volume_elements = int(mesh.GetNE())
    else:
        raise RuntimeError(
            f"Unsupported Netgen Mesh API; available members: "
            f"{[name for name in dir(mesh) if 'elem' in name.lower() or 'ne' == name.lower()]}"
        )
    if volume_elements <= 0:
        raise RuntimeError("Netgen generated no volume elements")

    mesh_path = args.output / "occt-netgen-straight-bore.vol"
    mesh.Save(str(mesh_path))
    if not mesh_path.is_file() or mesh_path.stat().st_size == 0:
        raise RuntimeError("Netgen did not write the expected mesh artifact")

    manifest = {
        "status": "smoke-test-pass",
        "backend": "Netgen OCCGeometry / Open CASCADE",
        "fixture": "envelope-minus-hollow-block-with-through-bore",
        "volume_elements": volume_elements,
        "mesh_file": mesh_path.name,
        "mesh_bytes": mesh_path.stat().st_size,
        "note": "Native Netgen .vol output; not yet the POP Gmsh-mesh DTO.",
    }
    (args.output / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
