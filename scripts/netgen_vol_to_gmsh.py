"""Strict adapter from Netgen v6.x native .vol meshes to POP's Gmsh 2.2 ASCII input.

The adapter accepts linear tetrahedra and linear triangular/quadrilateral boundary
facets (quads are split into triangles). Every exterior facet must carry an explicit
inlet/outlet/wall name.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from collections import defaultdict


def section(lines: list[str], name: str) -> list[str]:
    try:
        start = lines.index(name) + 1
    except ValueError as exc:
        raise ValueError(f"Netgen .vol is missing the {name!r} section") from exc
    for end in range(start, len(lines)):
        if lines[end] in {"mesh3d", "dimension", "geomtype", "facedescriptors",
                          "surfaceelementsuv", "volumeelements", "edgesegmentsgi2",
                          "points", "pointelements", "bcnames", "face_colours", "endmesh"}:
            return lines[start:end]
    raise ValueError(f"Netgen .vol section {name!r} has no following section")


def read_counted_rows(rows: list[str], name: str) -> list[str]:
    if not rows:
        raise ValueError(f"Empty Netgen .vol {name} section")
    try:
        count = int(rows[0])
    except ValueError as exc:
        raise ValueError(f"Invalid row count in {name}") from exc
    if count < 1 or len(rows[1:]) != count:
        raise ValueError(f"Incomplete {name}: declared {count}, found {len(rows) - 1}")
    return rows[1:]


def parse_vol(path: Path):
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    if not lines or lines[0] != "mesh3d":
        raise ValueError("Only Netgen 3D .vol meshes are supported")
    point_rows = read_counted_rows(section(lines, "points"), "points")
    points = []
    for index, row in enumerate(point_rows, 1):
        values = [float(value) for value in row.split()]
        if len(values) != 3 or not all(math.isfinite(value) for value in values):
            raise ValueError(f"Invalid coordinate for Netgen point {index}")
        points.append(values)

    boundary_names = {}
    for row in read_counted_rows(section(lines, "bcnames"), "bcnames"):
        fields = row.split(maxsplit=1)
        if len(fields) != 2:
            raise ValueError(f"Invalid Netgen boundary-name row: {row}")
        tag, name = int(fields[0]), fields[1].strip().lower()
        if tag <= 0 or not name or tag in boundary_names:
            raise ValueError(f"Invalid or duplicate Netgen boundary tag: {row}")
        boundary_names[tag] = name
    required = {"inlet", "outlet", "wall"}
    present = set(boundary_names.values())
    missing = required - present
    if missing:
        raise ValueError("Netgen mesh is missing explicitly named boundary group(s): " +
                         ", ".join(sorted(missing)))
    if "default" in present:
        raise ValueError("Unclassified 'default' boundary remains; name every fluid boundary explicitly")

    surfaces = []
    for row in read_counted_rows(section(lines, "surfaceelementsuv"), "surfaceelementsuv"):
        values = row.split()
        # Netgen surfaceelementsuv records: surface number, boundary-condition
        # number, inner/outer domain, node count, node IDs, optional UV values.
        if len(values) < 8:
            raise ValueError(f"Truncated Netgen surface element: {row}")
        tag = int(values[1])
        node_count = int(values[4])
        if node_count not in (3, 4):
            raise ValueError(f"Unsupported Netgen surface with {node_count} nodes; only linear triangles/quads can be converted: {row}")
        if len(values) < 5 + node_count:
            raise ValueError(f"Truncated Netgen surface node list: {row}")
        nodes = [int(value) for value in values[5:5 + node_count]]
        if tag not in boundary_names:
            raise ValueError(f"Surface references unknown Netgen boundary tag {tag}")
        if any(node < 1 or node > len(points) for node in nodes) or len(set(nodes)) != node_count:
            raise ValueError("Surface element references invalid or repeated point IDs")
        # Gmsh 2.2 linear boundary elements are triangles. Split linear quads
        # along a consistent diagonal while preserving their boundary patch tag.
        if node_count == 3:
            surfaces.append((tag, nodes))
        else:
            surfaces.append((tag, [nodes[0], nodes[1], nodes[2]]))
            surfaces.append((tag, [nodes[0], nodes[2], nodes[3]]))

    tetrahedra = []
    for row in read_counted_rows(section(lines, "volumeelements"), "volumeelements"):
        values = row.split()
        if len(values) != 6 or int(values[1]) != 4:
            raise ValueError("Only linear tetrahedral Netgen volume elements are supported")
        nodes = [int(value) for value in values[2:6]]
        if any(node < 1 or node > len(points) for node in nodes) or len(set(nodes)) != 4:
            raise ValueError("Tetrahedron references invalid or repeated point IDs")
        tetrahedra.append(nodes)
    if not surfaces or not tetrahedra:
        raise ValueError("Netgen mesh has no surface facets or tetrahedral cells")
    return points, boundary_names, surfaces, tetrahedra


def face_key(ids):
    return tuple(sorted(ids))


def determinant(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def convert(source: Path, destination: Path) -> dict:
    points, names, surfaces, tetrahedra = parse_vol(source)
    face_uses = defaultdict(int)
    parents = list(range(len(tetrahedra)))

    def root(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    total_volume = 0.0
    minimum_volume = float("inf")
    for cell_index, ids in enumerate(tetrahedra):
        a, b, c, d = [points[node - 1] for node in ids]
        volume = abs(determinant([b[k]-a[k] for k in range(3)],
                                 [c[k]-a[k] for k in range(3)],
                                 [d[k]-a[k] for k in range(3)])) / 6
        if not math.isfinite(volume) or volume <= 1e-18:
            raise ValueError(f"Degenerate tetrahedron at element {cell_index + 1}")
        total_volume += volume
        minimum_volume = min(minimum_volume, volume)
        for face in ((ids[0], ids[2], ids[1]), (ids[0], ids[1], ids[3]),
                     (ids[1], ids[2], ids[3]), (ids[2], ids[0], ids[3])):
            face_uses[face_key(face)] += 1
    for uses in face_uses.values():
        if uses > 2:
            raise ValueError("Non-manifold tetrahedral face is shared by more than two cells")
    exterior = {face for face, uses in face_uses.items() if uses == 1}
    labels = {}
    for tag, ids in surfaces:
        key = face_key(ids)
        if key in labels:
            raise ValueError("Duplicate Netgen boundary facet")
        if key not in exterior:
            raise ValueError("A tagged Netgen surface facet is not on the tetrahedral exterior")
        labels[key] = tag
    if set(labels) != exterior:
        raise ValueError(f"Boundary coverage mismatch: {len(exterior - set(labels))} unlabelled exterior facets")
    boundary_counts = defaultdict(int)
    boundary_metrics = defaultdict(lambda: {"area": 0.0, "centroid_sum": [0.0, 0.0, 0.0], "normal_sum": [0.0, 0.0, 0.0]})
    for tag, ids in surfaces:
        name = names[tag]
        boundary_counts[name] += 1
        a, b, c = [points[node - 1] for node in ids]
        ab = [b[k] - a[k] for k in range(3)]
        ac = [c[k] - a[k] for k in range(3)]
        cross = [ab[1]*ac[2]-ab[2]*ac[1], ab[2]*ac[0]-ab[0]*ac[2], ab[0]*ac[1]-ab[1]*ac[0]]
        twice_area = math.sqrt(sum(value * value for value in cross))
        area = twice_area * 0.5
        if not math.isfinite(area) or area <= 0:
            raise ValueError("Degenerate boundary triangle")
        metric = boundary_metrics[name]
        metric["area"] += area
        for axis in range(3):
            metric["centroid_sum"][axis] += ((a[axis] + b[axis] + c[axis]) / 3) * area
            metric["normal_sum"][axis] += cross[axis] * 0.5
    for metric in boundary_metrics.values():
        metric["centroid"] = [value / metric["area"] for value in metric.pop("centroid_sum")]
        normal = metric.pop("normal_sum")
        length = math.sqrt(sum(value * value for value in normal))
        metric["normal"] = [value / length for value in normal] if length > 1e-15 else [0.0, 0.0, 0.0]
    if any(boundary_counts[name] == 0 for name in ("inlet", "outlet", "wall")):
        raise ValueError("At least one required boundary group has no triangles")

    # Connected-component check over shared tetrahedral faces.
    owners = defaultdict(list)
    for cell_index, ids in enumerate(tetrahedra):
        for face in ((ids[0], ids[2], ids[1]), (ids[0], ids[1], ids[3]),
                     (ids[1], ids[2], ids[3]), (ids[2], ids[0], ids[3])):
            owners[face_key(face)].append(cell_index)
    for cells in owners.values():
        if len(cells) == 2:
            left, right = root(cells[0]), root(cells[1])
            if left != right:
                parents[right] = left
    components = len({root(i) for i in range(len(tetrahedra))})
    if components != 1:
        raise ValueError(f"Fluid mesh has {components} disconnected tetrahedral regions; select one passage explicitly")

    ordered_names = sorted({names[tag] for tag, _ in surfaces})
    physical_tags = {name: index + 1 for index, name in enumerate(ordered_names)}
    rows = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat",
            "$PhysicalNames", str(len(physical_tags))]
    rows += [f'2 {tag} "{name}"' for name, tag in physical_tags.items()]
    rows += ["$EndPhysicalNames", "$Nodes", str(len(points))]
    rows += [f"{i} {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}"
             for i, p in enumerate(points, 1)]
    rows += ["$EndNodes", "$Elements", str(len(surfaces) + len(tetrahedra))]
    element_id = 1
    for tag, ids in surfaces:
        physical = physical_tags[names[tag]]
        rows.append(f"{element_id} 2 2 {physical} {physical} " + " ".join(map(str, ids)))
        element_id += 1
    for ids in tetrahedra:
        rows.append(f"{element_id} 4 2 1 1 " + " ".join(map(str, ids)))
        element_id += 1
    rows.append("$EndElements")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(rows) + "\n", encoding="ascii")
    return {
        "status": "adapter-pass",
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "mesh_file": destination.name,
        "mesh_bytes": destination.stat().st_size,
        "node_count": len(points),
        "tetrahedron_count": len(tetrahedra),
        "total_volume_native_units3": total_volume,
        "minimum_tetrahedron_volume_native_units3": minimum_volume,
        "boundary_triangle_count": len(surfaces),
        "connected_components": components,
        "boundary_face_counts": dict(boundary_counts),
        "boundary_metrics": dict(boundary_metrics),
        "physical_groups": physical_tags,
        "format": "Gmsh 2.2 ASCII",
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    manifest = convert(args.input, args.output)
    if args.manifest:
        args.manifest.parent.mkdir(parents=True, exist_ok=True)
        args.manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(json.dumps({"status": "adapter-failed", "error": str(exc)}, indent=2))
        raise SystemExit(2)
