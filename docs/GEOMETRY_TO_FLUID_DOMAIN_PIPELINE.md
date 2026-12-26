# Geometry-to-fluid-domain pipeline

## Purpose

Convert an imported component into a solver-ready, SI-unit tetrahedral air volume. The rendered triangle mesh is not itself a fluid domain. The pipeline must preserve the distinction between (1) the imported solid, (2) the extracted air region, and (3) the finite-volume mesh consumed by the solver.

This work is deliberately independent of the built-in threaded attachment. The flow-first workflow uses explicit inlet and outlet selection and does not wait for automatic connector placement.

## Current state (verified against the application)

- `src/stepImport.worker.ts` calls `@sunbox/occt-import-js` `ReadStepFile` and returns tessellated meshes/nodes. Its public declaration in `src/occt-import-js.d.ts` exposes no solid topology, Boolean operations, or volume meshing.
- STL/OBJ import is surface geometry. Neither format inherently supplies a tagged, oriented fluid volume.
- `src/physics/gmshFluidMesh.ts` already parses Gmsh 2.2 ASCII tetrahedra and boundary triangles, validates mesh topology, and builds the finite-volume topology.
- `FluidVolumeSolverPanel` already checks the user-selected inlet/outlet against Gmsh physical groups. This is a useful downstream contract, not a geometry extraction pipeline.
- Consequently, the current application cannot automatically turn an arbitrary imported part into a CFD mesh. A surface render or a successful benchmark must never be presented as proof that it can.

## First implemented backend slice

The feature branch now has a deliberately narrow, fail-closed first implementation:

- The viewport now retains each selected opening loop in both display coordinates and source-model coordinates, so model auto-scaling/placement does not corrupt the geometry job. scripts/pop_step_fluid_domain.py loads a STEP solid with Netgen/OCCT and accepts confirmed source units plus selected inlet/outlet centers, inward normals, radii, and traced circular boundary loops.
- It supports one straight, circular passage aligned to world X, Y, or Z. It constructs a passage-sized cylindrical envelope between the selected openings, subtracts the STEP solid, and labels the resulting boundary faces inlet, outlet, and wall.
- scripts/netgen_vol_to_gmsh.py converts Netgen's native .vol mesh to Gmsh 2.2 ASCII. It independently checks positive tetrahedral volumes, manifold face use, complete explicit exterior-boundary labels, and one connected tetrahedral region. It also reports fluid volume and boundary area/centroid/normal metrics.
- The sidecar checks that both traced opening loops are planar and circular, then verifies generated inlet/outlet area, centroid, normal alignment, and fluid volume before publishing output files.
- scripts/validate-generated-fluid-mesh.mjs sends the generated mesh through POP's actual Gmsh parser, confirmed unit conversion, and finite-volume topology builder.
- .github/workflows/occt-netgen-spike.yml runs the synthetic hollow-block fixture through this chain on Windows and retains both native and solver mesh files.

This is not arbitrary imported-design CFD. Curved, stepped, non-circular, branched, rotated, or ambiguous passages are not supported by this first slice. The sidecar is not yet invoked by the Tauri UI, and its Windows execution/package/license checks remain outstanding. Do not enable pressure/flow reports for an imported model until the sidecar is packaged, selected-face mapping is connected to the UI, and generated-mesh solver benchmarks pass.

## Required user workflow

1. Import one part. Keep its original source geometry and source-unit transform.
2. Select the flow inlet and outlet on the rendered part (existing UI). Show the selected face center, outward normal, opening loop/area, and a clear confirmation step.
3. Ask the user to identify the intended connected flow passage when the geometry contains multiple cavities, branches, or ambiguous openings. Do not guess which void is air.
4. Construct a fluid-domain envelope that extends upstream and downstream of the selected openings. The extension lengths are explicit settings and are included in the domain.
5. Subtract the solid component from the envelope using a boundary-representation CAD kernel. This produces the air region for the selected passage. Preserve separate connected fluid regions; do not silently merge sealed or disconnected cavities.
6. Map the selected inlet and outlet surfaces to named mesh physical groups. Label every remaining fluid boundary as wall, and label any configured moving piston separately.
7. Generate a tetrahedral volume mesh. Retain source-to-mesh transforms and boundary provenance.
8. Validate the domain and mesh. Only then enable the geometry-coupled solver.

## Geometry backend decision

The current browser OCCT importer is a tessellator, not a CAD Boolean/meshing API. Do not add pretend methods to its TypeScript declaration.

Evaluate a dedicated CAD/meshing backend for the Windows Tauri application. Gmsh is a strong technical feasibility candidate: its OpenCASCADE kernel can import STEP and perform Boolean operations, while its mesher can generate tetrahedra and named physical groups. However, Gmsh is GPL v2-or-later; its official licensing notice says it cannot be integrated into closed-source software without a commercial license. POP currently has no declared repository license. Therefore **do not bundle or link Gmsh into a distributable POP build** unless the project owner deliberately chooses a compatible open-source distribution model or obtains written commercial licensing. A local developer-only feasibility spike may be used to prove geometry operations, subject to the applicable terms, but it is not an approved shipping dependency. Before any packaging decision, review the exact Gmsh build, OpenCASCADE configuration, Windows runtime dependencies, binary size, and redistribution obligations. Do not silently download an executable at runtime. Keep the backend behind a narrow interface so a permissively licensed or commercially licensed alternative can replace it.

For STEP, prefer exact B-rep operations. For STL/OBJ, first require a closed, consistently oriented, non-self-intersecting surface and use a separately validated surface-to-solid route; reject unsupported or ambiguous cases with actionable diagnostics. A triangle soup must not be assumed to enclose a usable solid.

## Backend interface (target)

The backend should accept a job containing:
- source format and source file bytes/path;
- source units and source-to-world transform;
- inlet and outlet selections in source coordinates (center, normal, opening loop, area);
- selected passage/region identifier when more than one is present;
- upstream/downstream buffer lengths and target mesh size controls.

It should return:
- a Gmsh 2.2 ASCII mesh or a documented newer format supported by the parser;
- a manifest containing backend/version, source hash, unit transform, fluid volume, region count, element counts, mesh-size settings, and physical-group areas;
- structured diagnostics and explicit warnings/errors.

Never accept a backend-supplied success boolean alone. The application independently parses and validates the returned mesh and checks its manifest against the selected source openings.

## Mandatory validation gates

Reject the job before solver startup if any of these fail:

- source unit is unknown or transform is non-finite/non-invertible;
- selected inlet/outlet loops are invalid, open, degenerate, or cannot be mapped uniquely to the extracted fluid boundary;
- Boolean result is empty, invalid, self-intersecting, or has unexpected connected components;
- fluid volume is non-positive, non-finite, or implausible relative to the envelope and source dimensions;
- tetrahedron has non-positive volume or unsupported element order/type;
- boundary faces are missing, duplicated, non-manifold, or unclassified;
- physical groups do not contain the selected inlet, selected outlet, and all remaining wall faces;
- inlet/outlet group area or centroid differs materially from the selected source opening after unit conversion;
- the mesh has disconnected fluid regions not explicitly selected by the user;
- minimum element quality, size growth, or boundary-layer requirements fail configured thresholds.

Report each failed gate with a concrete repair action. Do not automatically relabel an unclassified boundary as inlet or outlet.

## Milestones and acceptance tests

### A. Backend feasibility spike
- Build and run the pinned backend on Windows CI and the supported developer machine.
- Import a simple STEP tube, perform envelope-minus-solid Boolean, create named inlet/outlet/wall groups, and produce a tetrahedral mesh.
- Verify the executable and required DLLs are packaged and invoked from a Tauri sidecar without network access.
- Complete license and redistribution review before bundling.

### B. Deterministic geometry fixtures
Create fixtures for: straight tube; stepped bore; 90-degree bend; sudden expansion; two independent passages; blind cavity; sealed cavity; and a deliberately invalid/open surface model.
For every valid fixture assert positive fluid volume, expected connected-component count, nonzero inlet/outlet area, wall coverage, valid tetrahedra, and stable results across repeated runs. Invalid/ambiguous fixtures must fail closed with the expected diagnostic.

### C. Selected-face mapping
Test rotated and translated models in inch, mm, cm, and m. Confirm that selected source faces map to the correct physical groups independent of display scaling. Test reversed normals, nearby coplanar faces, multiple openings, and selection of the wrong passage.

### D. Solver handoff
Feed only validated generated meshes into the existing Gmsh parser/topology builder. Re-run mesh quality, mass conservation, and canonical flow benchmarks on generated—not hand-authored—meshes. Keep benchmark pass/fail separate from physical-model validation.

### E. UI and reporting
Expose domain extraction progress, selected passage, buffer lengths, mesh counts/quality, connected regions, physical-group areas, and validation failures. Label any particle-only preview as visualization, not CFD. Do not show imported-design pressure as solver-backed until the geometry-coupled solver itself passes its documented validation envelope.

## Non-goals for the first pass

- Do not revive automatic threaded attachment placement as a prerequisite.
- Do not infer the internal air passage from the outer rendered silhouette.
- Do not fabricate a fluid mesh by tetrahedralizing the whole bounding box around a part.
- Do not report the existing 1D benchmark or the current manually supplied Gmsh mesh as a prediction for an imported design.
- Do not silently simplify away small passages, threads, or internal features. If the mesher cannot resolve them, report that limitation and request an explicit user-approved simplification.

## Completion definition

This pipeline is complete only when a user can import a supported model, select its inlet/outlet, extract the intended connected air volume, generate a valid tetrahedral mesh with correctly mapped physical groups, inspect the domain/mesh, and run the solver on that generated mesh with validation and provenance visible in the report.