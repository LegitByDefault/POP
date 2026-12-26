"""Windows integration fixture for the STEP fluid-domain sidecar.

Uses a synthetic hollow block in place of a STEP file, then executes the same
passage-envelope Boolean, Netgen meshing, .vol adapter and POP mesh validation.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import math
import json
from pathlib import Path

from netgen.occ import Box, Cylinder, OCCGeometry, Pnt, X
from pop_step_fluid_domain import mesh_fluid_passage, validate_job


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
            "boundary": [[-1.0, 0.35 * math.cos(2 * math.pi * i / 32), 1.0 + 0.35 * math.sin(2 * math.pi * i / 32)] for i in range(32)],
        },
        "outlet": {
            "center": [1.0, 0.0, 1.0],
            "inward_normal": [-1.0, 0.0, 0.0],
            "radius": 0.35,
            "boundary": [[1.0, 0.35 * math.cos(2 * math.pi * i / 32), 1.0 + 0.35 * math.sin(2 * math.pi * i / 32)] for i in range(32)],
        },
        "mesh": {"maxh": 0.08},
    }
    # Verify unsupported or ambiguous selections fail closed before meshing.
    invalid_jobs = []
    unknown_units = copy.deepcopy(job); unknown_units["units"] = "unknown"; invalid_jobs.append(unknown_units)
    tilted_axis = copy.deepcopy(job); tilted_axis["inlet"]["inward_normal"] = [0.707, 0.707, 0.0]; invalid_jobs.append(tilted_axis)
    wrong_outlet_normal = copy.deepcopy(job); wrong_outlet_normal["outlet"]["inward_normal"] = [1.0, 0.0, 0.0]; invalid_jobs.append(wrong_outlet_normal)
    mismatched_radius = copy.deepcopy(job); mismatched_radius["outlet"]["radius"] = 0.30; invalid_jobs.append(mismatched_radius)
    off_axis_outlet = copy.deepcopy(job); off_axis_outlet["outlet"]["center"][1] = 0.1; invalid_jobs.append(off_axis_outlet)
    missing_loop = copy.deepcopy(job); missing_loop["inlet"].pop("boundary"); invalid_jobs.append(missing_loop)
    non_circular = copy.deepcopy(job); non_circular["inlet"]["boundary"][0][1] *= 1.1; invalid_jobs.append(non_circular)
    for invalid in invalid_jobs:
        try:
            validate_job(invalid)
        except ValueError:
            continue
        raise RuntimeError("An unsupported or ambiguous flow selection was incorrectly accepted")

    # Exercise the actual STEP writer and importer instead of passing only an in-memory OCC shape.
    step_path = args.output / "hollow-bore-fixture.step"
    hollow_body.WriteStep(str(step_path))
    imported_step = OCCGeometry(str(step_path))
    source_hash = hashlib.sha256(step_path.read_bytes()).hexdigest()
    manifest = mesh_fluid_passage(imported_step.shape, job, args.output, source_hash)
    manifest["step_round_trip"] = True
    manifest["step_fixture_file"] = step_path.name
    manifest["fixture"] = "hollow-block-with-straight-through-bore"
    manifest["invalid_selection_cases_rejected"] = len(invalid_jobs)
    manifest["scope"] = (
        "Synthetic STEP fixture round-tripped through the real STEP importer; "
        "curved, stepped, non-circular, branched and rotated passages are not yet supported."
    )
    (args.output / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
