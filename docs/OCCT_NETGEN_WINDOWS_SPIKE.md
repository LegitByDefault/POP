# OCCT + Netgen Windows feasibility spike

Status: candidate selected for a bounded engineering spike; not yet integrated or approved for distribution.

## Objective

Prove the entire geometry chain on Windows before touching the production import/solver path:

`STEP solid -> OCCT B-rep -> envelope-minus-solid Boolean -> connected air-region B-rep -> Netgen tetrahedral mesh -> validated mesh adapter -> POP solver DTO`.

The spike must run offline after installation and must not depend on Gmsh.

## Why this stack

- OCCT provides native STEP/B-rep operations, including Boolean construction and shape inspection.
- Netgen is a 3D tetrahedral mesher with an OCCT geometry interface and Windows support.
- Both are LGPL-family projects. This is a more promising proprietary-app distribution path than GPL-licensed Gmsh, but it still requires LGPL compliance and review of the exact binary build and dependencies.

Official technical/licensing references:
- OCCT overview and LGPL 2.1 plus exception: https://occt3d.com/dev/doc/overview/html/
- OCCT exception text: https://github.com/Open-Cascade-SAS/OCCT/blob/master/OCCT_LGPL_EXCEPTION.txt
- Netgen repository, Windows support, STEP/B-rep support, LGPL-2.1: https://github.com/NGSolve/netgen
- Netgen OCC geometry tutorial: https://docu.ngsolve.org/ngs24/tutorials/03_occ.html

## Spike deliverables

A first Windows CI smoke fixture now exists at `scripts/occt_netgen_smoke.py`, wired by `.github/workflows/occt-netgen-spike.yml`. It constructs a hollow solid with a through-bore, subtracts it from a larger envelope using Netgen's OCCT wrapper, generates a 3D mesh, and uploads the native `.vol` mesh plus a manifest. This proves only the basic OCCT Boolean-to-Netgen-meshing API path; it does not yet import arbitrary STEP, isolate a passage-only domain, preserve selected inlet/outlet physical groups, or feed POP's solver.

1. Pin an OCCT release and a Netgen release known to use that OCCT ABI. Record source commits, compiler/toolset, build flags, and hashes of all shipped binaries.
2. Build a minimal Windows x64 command-line sidecar. It accepts a JSON job file and writes a JSON manifest plus a mesh file to a caller-provided output directory. It must return nonzero on every failure and never report success with partial outputs.
3. Import a STEP solid with unit metadata. Reject unknown units, invalid B-reps, empty shapes, and unsupported assemblies rather than silently guessing.
4. Construct a simple inlet/outlet-extended envelope around a straight-bore fixture. Perform the OCCT Boolean cut (envelope minus solid). Validate the Boolean result and connected fluid regions before meshing.
5. Mesh the resulting fluid B-rep with Netgen. Export tetrahedra, boundary triangles, and boundary names into a backend-neutral DTO. Do not assume native Netgen .vol is Gmsh .msh.
6. Add an independent POP-side parser/validator for that DTO. Validate positive tetra volumes, manifold exterior facets, complete boundary classification, connected components, and inlet/outlet area and centroid agreement.
7. Demonstrate that the selected inlet and outlet survive the Boolean and meshing operations as named groups; all remaining exterior fluid faces must be wall.
8. Run the generated mesh through the existing topology builder and a canonical straight-duct benchmark. Record solver results separately from geometry and mesh validation.

## First fixtures

- Straight tube with planar inlet/outlet and wall.
- Tube with a stepped bore.
- 90-degree bend.
- Sudden expansion.
- Two disconnected passages (must require explicit passage selection).
- Blind side cavity (must remain a cavity, not become an artificial outlet).
- Sealed cavity (must not be mistaken for a through-flow passage).
- Invalid/open solid (must fail with a useful repair message).

## Required evidence before integration

- Reproducible Windows CI build and fixture run.
- Actual generated mesh and manifest retained as workflow artifacts.
- Mesh independently parsed by POP and accepted only after all validation gates pass.
- No hardcoded or guessed physical group IDs; boundary provenance is explicit.
- Performance and binary-size measurements on Windows.
- Complete third-party notices, LGPL texts, source/build offer or access, dynamic replacement/relinking plan, and documented DLL dependency inventory.
- Explicit confirmation that the selected package/build configuration satisfies LGPL obligations for POP's actual installer model.

## Stop conditions

Stop and report the blocker rather than weakening validation if:
- the Boolean result is invalid or has ambiguous connected regions;
- selected face loops cannot be mapped uniquely to fluid boundaries;
- Netgen cannot preserve boundary identity through meshing/export;
- the mesh adapter cannot produce a complete, manifold boundary;
- the required LGPL user-modification/relinking rights cannot be provided by the Windows packaging model.

## Not part of this spike

No automatic thread attachment, arbitrary STL/OBJ reconstruction, moving-boundary simulation, or claims of validated imported-part CFD. Those remain later milestones.