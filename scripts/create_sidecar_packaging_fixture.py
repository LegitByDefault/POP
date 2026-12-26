"""Create a real STEP/job pair to smoke-test the frozen Windows sidecar."""
from __future__ import annotations
import json, math, sys
from pathlib import Path
from netgen.occ import Box, Cylinder, OCCGeometry, Pnt, X

def main():
    root = Path(sys.argv[1]).resolve()
    root.mkdir(parents=True, exist_ok=True)
    body = Box(Pnt(-1.0, -1.0, 0.0), Pnt(1.0, 1.0, 2.0))
    bore = Cylinder(Pnt(-1.5, 0.0, 1.0), X, r=0.35, h=3.0)
    step = root / "fixture.step"
    (body - bore).WriteStep(str(step))
    # Re-open here to ensure the fixture itself is a valid STEP file.
    OCCGeometry(str(step))
    boundary = lambda x: [[x, 0.35 * math.cos(2 * math.pi * i / 32), 1.0 + 0.35 * math.sin(2 * math.pi * i / 32)] for i in range(32)]
    job = {
      "source_step": str(step),
      "output_dir": str(root / "output"),
      "units": "m",
      "inlet": {"center": [-1.0, 0.0, 1.0], "inward_normal": [1.0, 0.0, 0.0], "radius": 0.35, "boundary": boundary(-1.0)},
      "outlet": {"center": [1.0, 0.0, 1.0], "inward_normal": [-1.0, 0.0, 0.0], "radius": 0.35, "boundary": boundary(1.0)},
      "mesh": {"maxh": 0.08}
    }
    (root / "job.json").write_text(json.dumps(job, indent=2), encoding="utf-8")

if __name__ == "__main__":
    main()
