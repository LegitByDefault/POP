import {
  parseGmsh22FluidMesh,
  validateGmshFluidMesh,
  convertGmshFluidMeshToMeters,
  buildGmshFiniteVolumeTopology,
} from "../src/physics/gmshFluidMesh.ts";

const path = process.argv[2];
if (!path) throw new Error("Usage: node --experimental-strip-types scripts/validate-generated-fluid-mesh.mjs <mesh.msh>");
const metersPerUnit = Number(process.argv[3] ?? "1");
if (!Number.isFinite(metersPerUnit) || metersPerUnit <= 0) throw new Error("metersPerUnit must be a finite positive number");
const source = await (await import("node:fs/promises")).readFile(path, "utf8");
const parsed = parseGmsh22FluidMesh(source);
const validation = validateGmshFluidMesh(parsed);
if (!validation.passed) throw new Error("POP Gmsh parser rejected generated mesh: " + validation.errors.join(" "));
const metric = convertGmshFluidMeshToMeters(parsed, metersPerUnit);
const topology = buildGmshFiniteVolumeTopology(metric);
if (topology.boundaryAreasM2.inlet <= 0 || topology.boundaryAreasM2.outlet <= 0 ||
    topology.boundaryAreasM2.wall <= 0) {
  throw new Error("Generated finite-volume topology is missing a positive-area inlet, outlet, or wall.");
}
console.log(JSON.stringify({
  status: "pop-parser-and-topology-pass",
  metersPerNativeUnit: metersPerUnit,
  nodes: validation.nodeCount,
  tetrahedra: validation.tetrahedronCount,
  boundaryTriangles: validation.boundaryFaceCount,
  connectedComponents: validation.connectedComponents,
  minimumCellQuality: validation.minimumCellQuality,
  boundaryAreasM2: topology.boundaryAreasM2,
  finiteVolumeFaces: topology.faces.length,
}, null, 2));
