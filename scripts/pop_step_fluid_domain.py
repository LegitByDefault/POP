"""Offline Windows sidecar: extract and mesh a selected straight circular STEP passage.

Supported first slice: one straight, circular, axis-aligned passage with a
closed STEP solid and explicitly selected inlet/outlet centers, inward
normals, and radii. Complex/curved/branched passages are rejected rather than
approximated as a straight particle stream.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

from netgen.occ import Cylinder, OCCGeometry, Pnt, X, Y, Z
from netgen_vol_to_gmsh import convert

UNIT_TO_METERS = {"m": 1.0, "cm": 0.01, "mm": 0.001, "in": 0.0254}


def vec_length(v):
    return math.sqrt(sum(float(x) ** 2 for x in v))


def normalize(v, label):
    if not isinstance(v, list) or len(v) != 3:
        raise ValueError(f"{label} must be a three-number vector")
    values = [float(x) for x in v]
    length = vec_length(values)
    if not math.isfinite(length) or length < 1e-12:
        raise ValueError(f"{label} must be finite and non-zero")
    return [x / length for x in values]


def validate_circle_loop(selection, axis, label):
    boundary = selection.get("boundary")
    if not isinstance(boundary, list) or len(boundary) < 6:
        raise ValueError(f"{label} needs a traced planar boundary loop with at least six points")
    radii = []
    for point in boundary:
        if isinstance(point, dict):
            coords = [float(point.get(key, float("nan"))) for key in ("x", "y", "z")]
        elif isinstance(point, list) and len(point) == 3:
            coords = [float(value) for value in point]
        else:
            raise ValueError(f"{label} boundary points must be XYZ objects or three-number arrays")
        if not all(math.isfinite(value) for value in coords):
            raise ValueError(f"{label} boundary loop contains non-finite coordinates")
        delta = [coords[i] - selection["center"][i] for i in range(3)]
        axial = sum(delta[i] * axis[i] for i in range(3))
        if abs(axial) > selection["radius"] * 0.02:
            raise ValueError(f"{label} boundary loop is not planar at its selected center")
        radial = math.sqrt(max(0.0, sum(value * value for value in delta) - axial * axial))
        radii.append(radial)
    mean_radius = sum(radii) / len(radii)
    if mean_radius <= 0 or abs(mean_radius - selection["radius"]) / selection["radius"] > 0.02:
        raise ValueError(f"{label} traced loop radius does not match the selected opening radius")
    if (max(radii) - min(radii)) / mean_radius > 0.04:
        raise ValueError(f"{label} opening is not circular within 4%; this first-pass mesher requires circular ports")


def validate_job(job):
    units = job.get("units")
    if units not in UNIT_TO_METERS:
        raise ValueError("Confirm source units as m, cm, mm, or in; unknown units are rejected")
    inlet, outlet = job.get("inlet"), job.get("outlet")
    mesh = job.get("mesh")
    if not isinstance(inlet, dict) or not isinstance(outlet, dict) or not isinstance(mesh, dict):
        raise ValueError("Job must include inlet, outlet, and mesh objects")
    for name, selection in (("inlet", inlet), ("outlet", outlet)):
        selection["center"] = [float(x) for x in selection.get("center", [])]
        if len(selection["center"]) != 3 or not all(math.isfinite(x) for x in selection["center"]):
            raise ValueError(f"{name}.center must contain three finite coordinates")
        selection["inward_normal"] = normalize(selection.get("inward_normal"), f"{name}.inward_normal")
        selection["radius"] = float(selection.get("radius", 0))
        if not math.isfinite(selection["radius"]) or selection["radius"] <= 0:
            raise ValueError(f"{name}.radius must be finite and positive")
    maxh = float(mesh.get("maxh", 0))
    if not math.isfinite(maxh) or maxh <= 0:
        raise ValueError("mesh.maxh must be finite and positive")
    if maxh > float(inlet.get("radius", 0)) * 0.5:
        raise ValueError("mesh.maxh must be no larger than half the selected passage radius to resolve the opening")
    inlet["radius"] = float(inlet["radius"])
    outlet["radius"] = float(outlet["radius"])
    if abs(inlet["radius"] - outlet["radius"]) > max(inlet["radius"], outlet["radius"]) * 0.02:
        raise ValueError("Selected inlet and outlet radii differ by more than 2%; this straight circular passage workflow cannot safely map them")
    axis = inlet["inward_normal"]
    dominant = max(range(3), key=lambda i: abs(axis[i]))
    if abs(axis[dominant]) < 0.999 or any(abs(axis[i]) > 1e-3 for i in range(3) if i != dominant):
        raise ValueError("First-pass STEP meshing supports only passages aligned to a world X, Y, or Z axis")
    axis_vector = (X, Y, Z)[dominant] if axis[dominant] > 0 else -(X, Y, Z)[dominant]
    if sum(outlet["inward_normal"][i] * axis[i] for i in range(3)) > -0.95:
        raise ValueError("Outlet face normal does not oppose the inlet inward normal; reselect the two ends")
    delta = [outlet["center"][i] - inlet["center"][i] for i in range(3)]
    length = sum(delta[i] * axis[i] for i in range(3))
    radial = math.sqrt(max(0.0, sum(delta[i] ** 2 for i in range(3)) - length ** 2))
    if not math.isfinite(length) or length <= 0:
        raise ValueError("Outlet must lie downstream of the inlet along the selected flow axis")
    if radial > inlet["radius"] * 0.02:
        raise ValueError("Inlet and outlet centers are not collinear within 2% of the selected radius")
    validate_circle_loop(inlet, axis, "Inlet")
    validate_circle_loop(outlet, axis, "Outlet")
    return axis, axis_vector, length, maxh


def mesh_fluid_passage(solid_shape, job, output_dir: Path, source_sha256: str):
    axis, axis_vector, length, maxh = validate_job(job)
    inlet = job["inlet"]
    radius = inlet["radius"]

    # This is a passage-sized envelope, not a bounding box around the whole
    # part. It prevents external bypass air from entering the CFD domain.
    envelope_radius = radius * 1.5
    envelope = Cylinder(Pnt(*inlet["center"]), axis_vector, r=envelope_radius, h=length)
    fluid_domain = envelope - solid_shape
    fluid_domain.faces.name = "wall"
    fluid_domain.faces.Min(axis_vector).name = "inlet"
    fluid_domain.faces.Max(axis_vector).name = "outlet"

    geometry = OCCGeometry(fluid_domain)
    netgen_mesh = geometry.GenerateMesh(maxh=maxh)
    output_dir.mkdir(parents=True, exist_ok=True)
    native_path = output_dir / "fluid-domain.vol"
    gmsh_path = output_dir / "fluid-domain.msh"
    native_temp = output_dir / ".fluid-domain.partial.vol"
    gmsh_temp = output_dir / ".fluid-domain.partial.msh"
    if native_path.exists() or gmsh_path.exists() or (output_dir / "manifest.json").exists():
        raise FileExistsError("Output already exists; choose an empty output directory to avoid stale-result confusion")

    try:
        netgen_mesh.Save(str(native_temp))
        if not native_temp.is_file() or native_temp.stat().st_size == 0:
            raise RuntimeError("Netgen failed to write its native volume mesh")
        adapter = convert(native_temp, gmsh_temp)

        expected_area = math.pi * radius * radius
        expected_volume = expected_area * length
        volume_error = abs(adapter["total_volume_native_units3"] - expected_volume) / expected_volume
        if volume_error > 0.05:
            raise RuntimeError(
                f"Generated fluid volume differs from the selected cylindrical passage by {volume_error:.1%}; "
                "check the solid, opening selection, and units"
            )

        centroid_tolerance = max(maxh, radius * 0.05)
        for name, expected_center in (("inlet", inlet["center"]), ("outlet", job["outlet"]["center"])):
            metric = adapter["boundary_metrics"].get(name)
            if not metric:
                raise RuntimeError(f"Generated mesh has no {name} boundary metrics")
            relative_area_error = abs(metric["area"] - expected_area) / expected_area
            if relative_area_error > 0.05:
                raise RuntimeError(
                    f"Generated {name} area differs from the selected circular opening by {relative_area_error:.1%}; "
                    "verify face selection and model units"
                )
            center_error = vec_length([metric["centroid"][i] - expected_center[i] for i in range(3)])
            if center_error > centroid_tolerance:
                raise RuntimeError(
                    f"Generated {name} centroid is {center_error:g} model units from the selected opening; "
                    "verify source transform and units"
                )
            expected_outward = [-axis[i] for i in range(3)] if name == "inlet" else axis
            alignment = sum(metric["normal"][i] * expected_outward[i] for i in range(3))
            if alignment < 0.95:
                raise RuntimeError(
                    f"Generated {name} boundary normal points the wrong way or is not aligned with the selected opening "
                    f"(signed alignment {alignment:.4f}); verify face orientation and boundary labels"
                )

        # Publish final filenames only after every geometry and mesh gate passes.
        native_temp.replace(native_path)
        gmsh_temp.replace(gmsh_path)
    except Exception:
        native_temp.unlink(missing_ok=True)
        gmsh_temp.unlink(missing_ok=True)
        native_path.unlink(missing_ok=True)
        gmsh_path.unlink(missing_ok=True)
        raise

    adapter["mesh_file"] = gmsh_path.name
    adapter["mesh_bytes"] = gmsh_path.stat().st_size
    return {
        "status": "geometry-and-mesh-pass",
        "backend": "Netgen OCCGeometry / Open CASCADE",
        "source_sha256": source_sha256,
        "source_units": job["units"],
        "meters_per_source_unit": UNIT_TO_METERS[job["units"]],
        "supported_geometry": "single straight circular passage, world-axis aligned",
        "flow_axis": axis,
        "passage_length_source_units": length,
        "passage_radius_source_units": radius,
        "envelope_radius_source_units": envelope_radius,
        "fluid_volume_source_units3": adapter["total_volume_native_units3"],
        "expected_cylinder_volume_source_units3": expected_volume,
        "fluid_volume_relative_error": volume_error,
        "native_mesh_file": native_path.name,
        "native_mesh_bytes": native_path.stat().st_size,
        "solver_mesh_file": gmsh_path.name,
        "solver_mesh_bytes": gmsh_path.stat().st_size,
        "adapter": adapter,
    }

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--job", type=Path, required=True, help="JSON job file")
    args = parser.parse_args()
    job_path = args.job.resolve()
    job = json.loads(job_path.read_text(encoding="utf-8"))
    source = Path(job["source_step"])
    if not source.is_absolute():
        source = (job_path.parent / source).resolve()
    if source.suffix.lower() not in {".step", ".stp"} or not source.is_file():
        raise ValueError("source_step must be an existing STEP/STP file")
    output = Path(job["output_dir"])
    if not output.is_absolute():
        output = (job_path.parent / output).resolve()
    source_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    step_geometry = OCCGeometry(str(source))
    manifest = mesh_fluid_passage(step_geometry.shape, job, output, source_hash)
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(json.dumps({"status": "geometry-mesh-failed", "error": str(exc)}, indent=2))
        raise SystemExit(2)
