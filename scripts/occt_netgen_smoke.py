"""Windows smoke test for OCCT Boolean extraction, Netgen meshing and POP handoff.

The fixture is synthetic. It proves named boundary preservation and the strict
Netgen .vol -> Gmsh 2.2 adapter; it does not claim arbitrary STEP support.
Requires the Netgen package built with OCCT support.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from netgen.occ import Box, Cylinder, OCCGeometry, Pnt, X
from netgen_vol_to_gmsh import convert


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    # A solid block with a through-bore represents a hollow component. The
    # envelope adds upstream/downstream buffer. Subtraction extracts the
    # connected air region around the component and through its bore.
    envelope = Box(Pnt(-2.0, -2.0, -1.0), Pnt(2.0, 2.0, 3.0))
    body = Box(Pnt(-1.0, -1.0, 0.0), Pnt(1.0, 1.0, 2.0))
    bore = Cylinder(Pnt(-1.5, 0.0, 1.0), X, r=0.35, h=3.0)
    hollow_body = body - bore
    fluid_domain = envelope - hollow_body

    # Netgen OCC face names become mesh boundary names. Name every face first,
    # then override only the two envelope end caps. The adapter rejects any
    # remaining "default" or unclassified boundary.
    fluid_domain.faces.name = "wall"
    fluid_domain.faces.Min(X).name = "inlet"
    fluid_domain.faces.Max(X).name = "outlet"

    geometry = OCCGeometry(fluid_domain)
    mesh = geometry.GenerateMesh(maxh=0.35)
    if hasattr(mesh, "Elements3D"):
        volume_elements = len(list(mesh.Elements3D()))
    elif hasattr(mesh, "GetNE"):
        volume_elements = int(mesh.GetNE())
    else:
        raise RuntimeError(
            "Unsupported Netgen Mesh API; no Elements3D iterator or GetNE count."
        )
    if volume_elements <= 0:
        raise RuntimeError("Netgen generated no volume elements")

    mesh_path = args.output / "occt-netgen-straight-bore.vol"
    mesh.Save(str(mesh_path))
    if not mesh_path.is_file() or mesh_path.stat().st_size == 0:
        raise RuntimeError("Netgen did not write the expected native .vol mesh")

    # Convert and independently validate boundary coverage, tetrahedra,
    # connectedness and named inlet/outlet/wall groups before solver handoff.
    gmsh_path = args.output / "occt-netgen-straight-bore.msh"
    adapter_manifest = convert(mesh_path, gmsh_path)
    if adapter_manifest["tetrahedron_count"] != volume_elements:
        raise RuntimeError("Adapter tetrahedron count differs from Netgen's mesh count")

    manifest = {
        "status": "geometry-and-adapter-pass",
        "backend": "Netgen OCCGeometry / Open CASCADE",
        "fixture": "envelope-minus-hollow-block-with-through-bore",
        "native_mesh_file": mesh_path.name,
        "native_mesh_bytes": mesh_path.stat().st_size,
        "solver_mesh_file": gmsh_path.name,
        "solver_mesh_bytes": gmsh_path.stat().st_size,
        "adapter": adapter_manifest,
        "scope": "Synthetic Boolean fixture only; arbitrary STEP import, selected viewport-face mapping, and production sidecar remain unimplemented.",
    }
    (args.output / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
