export type GmshNode = { id: number; x: number; y: number; z: number };
export type GmshBoundaryFace = {
  nodeIds: [number, number, number];
  physicalTag: number;
  physicalName: string;
};
export type GmshTetrahedron = { nodeIds: [number, number, number, number]; volumeNativeUnits3: number; quality: number };
export type GmshFluidMesh = {
  format: 'Gmsh 2.2 ASCII';
  nodes: GmshNode[];
  tetrahedra: GmshTetrahedron[];
  boundaryFaces: GmshBoundaryFace[];
  physicalNames: Map<string, number>;
  boundaryFaceCounts: Record<string, number>;
  totalVolumeNativeUnits3: number;
  minimumCellVolumeNativeUnits3: number;
  maximumCellVolumeNativeUnits3: number;
  connectedComponents: number;
  minimumCellQuality: number;
};
export type MetricGmshFluidMesh = {
  format: 'Gmsh 2.2 ASCII';
  nodes: GmshNode[];
  tetrahedra: { nodeIds: [number, number, number, number]; volumeM3: number }[];
  boundaryFaces: GmshBoundaryFace[];
  physicalNames: Map<string, number>;
  boundaryFaceCounts: Record<string, number>;
  totalVolumeM3: number;
  minimumCellVolumeM3: number;
  maximumCellVolumeM3: number;
  connectedComponents: number;
  minimumCellQuality: number;
  metersPerNativeUnit: number;
};
export type GmshMeshValidation = {
  passed: boolean;
  errors: string[];
  warnings: string[];
  nodeCount: number;
  tetrahedronCount: number;
  boundaryFaceCount: number;
  totalVolumeNativeUnits3: number;
  connectedComponents: number;
  minimumCellQuality: number;
  boundaryFaceCounts: Record<string, number>;
};
const keyForFace = (ids: number[]) => [...ids].sort((a, b) => a - b).join(':');
const vector = (a: GmshNode, b: GmshNode): [number, number, number] => [b.x - a.x, b.y - a.y, b.z - a.z];
const determinant = (a: number[], b: number[], c: number[]) =>
  a[0] * (b[1] * c[2] - b[2] * c[1]) -
  a[1] * (b[0] * c[2] - b[2] * c[0]) +
  a[2] * (b[0] * c[1] - b[1] * c[0]);

/**
 * Reads the deliberately narrow, auditable Gmsh v2.2 ASCII subset used for
 * tetrahedral fluid volumes with explicitly tagged triangular boundary faces.
 * Coordinates are returned in the mesh's native length unit; callers must
 * require and apply a user-confirmed unit scale before physical calculations.
 */
export function parseGmsh22FluidMesh(source: string): GmshFluidMesh {
  if (typeof source !== 'string' || source.length === 0) throw new Error('The Gmsh mesh file is empty.');
  const lines = source.replace(/\r/g, '').split('\n').map(line => line.trim());
  const section = (name: string): string[] => {
    const start = lines.indexOf(`$${name}`);
    if (start < 0) throw new Error(`Missing $${name} section.`);
    const end = lines.indexOf(`$End${name}`, start + 1);
    if (end < 0) throw new Error(`Missing $End${name} section.`);
    return lines.slice(start + 1, end).filter(Boolean);
  };
  const format = section('MeshFormat');
  const formatParts = format[0]?.split(/\s+/).map(Number) ?? [];
  if (formatParts[0] !== 2.2 || formatParts[1] !== 0) throw new Error('Only Gmsh 2.2 ASCII meshes are supported; binary and other versions are rejected.');

  const physicalNames = new Map<string, number>();
  const physicalTagNames = new Map<number, string>();
  const namesSection = lines.includes('$PhysicalNames') ? section('PhysicalNames') : [];
  for (const row of namesSection.slice(1)) {
    const match = row.match(/^\s*(\d+)\s+(\d+)\s+"([^"]+)"\s*$/);
    if (!match) throw new Error(`Invalid Gmsh physical-name row: ${row}`);
    const dimension = Number(match[1]);
    const tag = Number(match[2]);
    const name = match[3].trim().toLowerCase();
    if (dimension === 2) {
      if (physicalTagNames.has(tag)) throw new Error(`Duplicate surface physical tag ${tag}.`);
      physicalTagNames.set(tag, name);
      physicalNames.set(name, tag);
    }
  }

  const nodeRows = section('Nodes');
  const nodeCount = Number(nodeRows[0]);
  if (!Number.isInteger(nodeCount) || nodeCount < 4 || nodeCount > 5_000_000 || nodeRows.length !== nodeCount + 1) throw new Error('Invalid Gmsh node count or incomplete node section.');
  const nodes = new Map<number, GmshNode>();
  for (const row of nodeRows.slice(1)) {
    const values = row.split(/\s+/).map(Number);
    if (values.length !== 4 || !values.every(Number.isFinite) || !Number.isInteger(values[0])) throw new Error(`Invalid Gmsh node row: ${row}`);
    const [id, x, y, z] = values;
    if (id <= 0 || nodes.has(id)) throw new Error(`Invalid or duplicate node ID ${id}.`);
    nodes.set(id, { id, x, y, z });
  }

  const elementRows = section('Elements');
  const elementCount = Number(elementRows[0]);
  if (!Number.isInteger(elementCount) || elementCount < 1 || elementCount > 10_000_000 || elementRows.length !== elementCount + 1) throw new Error('Invalid Gmsh element count or incomplete element section.');
  const tetrahedra: GmshTetrahedron[] = [];
  const boundaryFaces: GmshBoundaryFace[] = [];
  const faceUse = new Map<string, number>();
  const faceOwners = new Map<string, number[]>();
  const boundaryLabels = new Map<string, GmshBoundaryFace>();

  for (const row of elementRows.slice(1)) {
    const values = row.split(/\s+/).map(Number);
    if (values.length < 4 || !values.every(Number.isFinite)) throw new Error(`Invalid Gmsh element row: ${row}`);
    const [, type, tagCount, ...tail] = values;
    if (!Number.isInteger(type) || !Number.isInteger(tagCount) || tagCount < 0 || tail.length < tagCount) throw new Error(`Malformed Gmsh element row: ${row}`);
    const tags = tail.slice(0, tagCount);
    const ids = tail.slice(tagCount);
    const physicalTag = tags[0] ?? 0;
    if (type === 4) {
      if (ids.length !== 4 || !ids.every(id => nodes.has(id))) throw new Error('A tetrahedron references missing nodes or has an invalid node count.');
      const [a, b, c, d] = ids.map(id => nodes.get(id)!);
      const volume = Math.abs(determinant(vector(a, b), vector(a, c), vector(a, d))) / 6;
      if (!Number.isFinite(volume) || volume <= 0) throw new Error('Degenerate or zero-volume tetrahedron detected.');
      const edgePairs = [[a,b],[a,c],[a,d],[b,c],[b,d],[c,d]];
      const edgeSquareSum = edgePairs.reduce((sum, pair) => sum + (pair[0].x-pair[1].x)**2 + (pair[0].y-pair[1].y)**2 + (pair[0].z-pair[1].z)**2, 0);
      const quality = 12 * Math.pow(3 * volume, 2 / 3) / edgeSquareSum;
      if (!Number.isFinite(quality) || quality <= 0) throw new Error('Tetrahedron has invalid shape quality.');
      const cellIndex = tetrahedra.length;
      tetrahedra.push({ nodeIds: ids as [number, number, number, number], volumeNativeUnits3: volume, quality });
      const faces = [[ids[0], ids[2], ids[1]], [ids[0], ids[1], ids[3]], [ids[1], ids[2], ids[3]], [ids[2], ids[0], ids[3]]];
      for (const face of faces) {
        const key = keyForFace(face);
        faceUse.set(key, (faceUse.get(key) ?? 0) + 1);
        const owners = faceOwners.get(key) ?? [];
        owners.push(cellIndex);
        faceOwners.set(key, owners);
      }
    } else if (type === 2) {
      if (ids.length !== 3 || !ids.every(id => nodes.has(id))) throw new Error('A boundary triangle references missing nodes or has an invalid node count.');
      const name = physicalTagNames.get(physicalTag);
      if (!name) throw new Error(`Boundary triangle has no named 2D physical group (tag ${physicalTag}).`);
      const key = keyForFace(ids);
      if (boundaryLabels.has(key)) throw new Error('Duplicate boundary triangle detected.');
      const face = { nodeIds: ids as [number, number, number], physicalTag, physicalName: name };
      boundaryLabels.set(key, face);
      boundaryFaces.push(face);
    } else if (type === 3) {
      throw new Error('Quadrilateral boundary elements are not supported; export triangular boundary facets for this solver mesh.');
    }
  }

  if (tetrahedra.length === 0) throw new Error('No linear tetrahedral volume elements (Gmsh type 4) were found.');
  const errors: string[] = [];
  for (const [face, uses] of faceUse) {
    if (uses > 2) errors.push(`Non-manifold tetrahedral face ${face} is shared by ${uses} cells.`);
    if (uses === 1 && !boundaryLabels.has(face)) errors.push(`Exterior tetrahedral face ${face} has no named boundary element.`);
  }
  for (const face of boundaryLabels.keys()) if (faceUse.get(face) !== 1) errors.push(`Tagged boundary face ${face} is not an exterior tetrahedral face.`);
  if (errors.length) throw new Error('Invalid fluid-volume boundary topology: ' + errors.slice(0, 8).join(' '));

  const parents = tetrahedra.map((_, index) => index);
  const findRoot = (value: number): number => {
    while (parents[value] !== value) {
      parents[value] = parents[parents[value]];
      value = parents[value];
    }
    return value;
  };
  for (const owners of faceOwners.values()) {
    if (owners.length === 2) {
      const left = findRoot(owners[0]);
      const right = findRoot(owners[1]);
      if (left !== right) parents[right] = left;
    }
  }
  const connectedComponents = new Set(parents.map((_, index) => findRoot(index))).size;
  if (connectedComponents !== 1) throw new Error('Fluid volume contains ' + connectedComponents + ' disconnected cell regions; one connected fluid domain is required.');

  const boundaryFaceCounts: Record<string, number> = {};
  for (const face of boundaryFaces) boundaryFaceCounts[face.physicalName] = (boundaryFaceCounts[face.physicalName] ?? 0) + 1;
  const missingGroups = ['inlet', 'outlet', 'wall'].filter(name => !boundaryFaceCounts[name]);
  if (missingGroups.length) throw new Error(`Missing required named boundary group(s): ${missingGroups.join(', ')}.`);
  const totalVolumeNativeUnits3 = tetrahedra.reduce((sum, cell) => sum + cell.volumeNativeUnits3, 0);
  return {
    format: 'Gmsh 2.2 ASCII', nodes: [...nodes.values()], tetrahedra, boundaryFaces, physicalNames, boundaryFaceCounts,
    totalVolumeNativeUnits3,
    minimumCellVolumeNativeUnits3: tetrahedra.reduce((min, cell) => Math.min(min, cell.volumeNativeUnits3), Number.POSITIVE_INFINITY),
    maximumCellVolumeNativeUnits3: tetrahedra.reduce((max, cell) => Math.max(max, cell.volumeNativeUnits3), 0),
    connectedComponents, minimumCellQuality: tetrahedra.reduce((min, cell) => Math.min(min, cell.quality), Number.POSITIVE_INFINITY),
  };
}

export function validateGmshFluidMesh(mesh: GmshFluidMesh): GmshMeshValidation {
  const errors: string[] = [];
  const warnings: string[] = [];
  const faceUse = new Map<string, number>();
  for (const cell of mesh.tetrahedra) {
    const [a, b, c, d] = cell.nodeIds;
    for (const face of [[a, c, b], [a, b, d], [b, c, d], [c, a, d]]) {
      const key = keyForFace(face);
      faceUse.set(key, (faceUse.get(key) ?? 0) + 1);
    }
  }
  const boundaryKeys = new Set(mesh.boundaryFaces.map(face => keyForFace(face.nodeIds)));
  const exterior = [...faceUse.entries()].filter(([, count]) => count === 1);
  if (exterior.length !== boundaryKeys.size) errors.push('Boundary facet count does not match the tetrahedral exterior face count.');
  if (exterior.some(([key]) => !boundaryKeys.has(key))) errors.push('One or more exterior tetrahedral faces are unlabelled.');
  if ([...faceUse.values()].some(count => count > 2)) errors.push('Non-manifold internal tetrahedral face detected.');
  if (!mesh.tetrahedra.length || !Number.isFinite(mesh.totalVolumeNativeUnits3) || mesh.totalVolumeNativeUnits3 <= 0) errors.push('Fluid volume is empty or invalid.');
  if (!mesh.boundaryFaceCounts.inlet || !mesh.boundaryFaceCounts.outlet || !mesh.boundaryFaceCounts.wall) errors.push('Named inlet, outlet, and wall boundary groups are required.');
  if (mesh.boundaryFaceCounts.piston === undefined) warnings.push('No moving-piston boundary group is tagged; piston coupling cannot be enabled for this mesh.');
  if (mesh.connectedComponents !== 1) errors.push('Fluid volume must be one connected tetrahedral region.');
  if (mesh.minimumCellQuality < 1e-8) errors.push('At least one tetrahedron is numerically degenerate by the normalized mean-ratio quality metric.');
  else if (mesh.minimumCellQuality < 0.05) warnings.push('Poor tetrahedron shape quality detected; refine or remesh before simulation.');
  return {
    passed: errors.length === 0, errors, warnings, nodeCount: mesh.nodes.length, tetrahedronCount: mesh.tetrahedra.length,
    boundaryFaceCount: mesh.boundaryFaces.length, totalVolumeNativeUnits3: mesh.totalVolumeNativeUnits3,
    connectedComponents: mesh.connectedComponents, minimumCellQuality: mesh.minimumCellQuality, boundaryFaceCounts: mesh.boundaryFaceCounts,
  };
}

/** Convert a parsed mesh to SI only after the user confirms its native length unit. */
export function convertGmshFluidMeshToMeters(mesh: GmshFluidMesh, metersPerNativeUnit: number): MetricGmshFluidMesh {
  if (!Number.isFinite(metersPerNativeUnit) || metersPerNativeUnit <= 0) throw new RangeError('A finite, positive, user-confirmed mesh unit scale is required.');
  const volumeScale = metersPerNativeUnit ** 3;
  const tetrahedra = mesh.tetrahedra.map(cell => ({ nodeIds: cell.nodeIds, volumeM3: cell.volumeNativeUnits3 * volumeScale }));
  return {
    format: mesh.format,
    nodes: mesh.nodes.map(node => ({ id: node.id, x: node.x * metersPerNativeUnit, y: node.y * metersPerNativeUnit, z: node.z * metersPerNativeUnit })),
    tetrahedra, boundaryFaces: mesh.boundaryFaces, physicalNames: new Map(mesh.physicalNames),
    boundaryFaceCounts: { ...mesh.boundaryFaceCounts }, totalVolumeM3: mesh.totalVolumeNativeUnits3 * volumeScale,
    minimumCellVolumeM3: mesh.minimumCellVolumeNativeUnits3 * volumeScale,
    maximumCellVolumeM3: mesh.maximumCellVolumeNativeUnits3 * volumeScale,
    connectedComponents: mesh.connectedComponents, minimumCellQuality: mesh.minimumCellQuality, metersPerNativeUnit,
  };
}

/** Small deterministic parser regression fixture: one tetrahedron and four named boundary facets. */
export function validateGmsh22Parser(): { passed: boolean; checks: { name: string; passed: boolean }[] } {
  const fixture = `$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
4
2 1 "inlet"
2 2 "outlet"
2 3 "wall"
2 4 "piston"
$EndPhysicalNames
$Nodes
4
1 0 0 0
2 1 0 0
3 0 1 0
4 0 0 1
$EndNodes
$Elements
5
1 2 2 1 1 1 3 2
2 2 2 2 2 1 2 4
3 2 2 3 3 2 3 4
4 2 2 4 4 3 1 4
5 4 2 5 5 1 2 3 4
$EndElements`;
  try {
    const mesh = parseGmsh22FluidMesh(fixture);
    const validation = validateGmshFluidMesh(mesh);
    const metricMesh = convertGmshFluidMeshToMeters(mesh, 0.001);
    const topology = buildGmshFiniteVolumeTopology(metricMesh);
    const expectedBoundaryArea = (3 + Math.sqrt(3)) / 2 * 1e-6;

    const twoCellFixture = `$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
3
2 1 "inlet"
2 2 "outlet"
2 3 "wall"
$EndPhysicalNames
$Nodes
5
1 0 0 0
2 1 0 0
3 0 1 0
4 0 0 1
5 0 0 -1
$EndNodes
$Elements
8
1 2 2 1 1 1 2 4
2 2 2 2 2 1 3 5
3 2 2 3 3 2 3 4
4 2 2 3 3 3 1 4
5 2 2 3 3 1 2 5
6 2 2 3 3 2 3 5
7 4 2 5 5 1 2 3 4
8 4 2 5 5 1 3 2 5
$EndElements`;
    const twoCellMesh = parseGmsh22FluidMesh(twoCellFixture);
    const twoCellMetric = convertGmshFluidMeshToMeters(twoCellMesh, 1);
    const twoCellTopology = buildGmshFiniteVolumeTopology(twoCellMetric);
    const sharedFace = twoCellTopology.faces.find(face => face.neighborCell !== null);
    const sharedFaceIndex = sharedFace ? twoCellTopology.faces.indexOf(sharedFace) : -1;
    const ownerFacePosition = sharedFace ? twoCellTopology.cellFaceIndices[sharedFace.ownerCell].indexOf(sharedFaceIndex) : -1;
    const neighborFacePosition = sharedFace ? twoCellTopology.cellFaceIndices[sharedFace.neighborCell!].indexOf(sharedFaceIndex) : -1;
    const cellCentroids = twoCellMesh.tetrahedra.map(cell => {
      const points = cell.nodeIds.map(id => twoCellMesh.nodes.find(node => node.id === id)!);
      return points.reduce((sum, point) => [sum[0] + point.x / 4, sum[1] + point.y / 4, sum[2] + point.z / 4], [0, 0, 0] as number[]);
    });
    const centerToNeighbor = cellCentroids[sharedFace?.neighborCell ?? 1].map((value, axis) => value - cellCentroids[sharedFace?.ownerCell ?? 0][axis]);
    const normalTowardNeighbor = sharedFace ? sharedFace.outwardNormal.reduce((sum, value, axis) => sum + value * centerToNeighbor[axis], 0) : -1;

    const checks = [
      { name: 'One tetrahedron parsed', passed: mesh.tetrahedra.length === 1 },
      { name: 'Tetrahedron volume is correct', passed: Math.abs(mesh.totalVolumeNativeUnits3 - 1 / 6) < 1e-12 },
      { name: 'Single connected fluid region', passed: mesh.connectedComponents === 1 },
      { name: 'Tetrahedron shape quality is finite and positive', passed: mesh.minimumCellQuality > 0 },
      { name: 'All named boundary groups parsed', passed: mesh.boundaryFaceCounts.inlet === 1 && mesh.boundaryFaceCounts.outlet === 1 && mesh.boundaryFaceCounts.wall === 1 && mesh.boundaryFaceCounts.piston === 1 },
      { name: 'Boundary topology closes the volume', passed: validation.passed },
      { name: 'SI conversion scales volume cubically', passed: Math.abs(metricMesh.totalVolumeM3 - 1 / 6e9) < 1e-20 },
      { name: 'Finite-volume faces are oriented and connected', passed: topology.faces.length === 4 && topology.interiorFaceCount === 0 && topology.cellFaceIndices[0].length === 4 },
      { name: 'Boundary face areas are computed in SI', passed: Math.abs(Object.values(topology.boundaryAreasM2).reduce((sum, area) => sum + area, 0) - expectedBoundaryArea) < 1e-12 },
      { name: 'Two tetrahedra parse as one connected volume', passed: twoCellMesh.tetrahedra.length === 2 && twoCellMesh.connectedComponents === 1 && Math.abs(twoCellMesh.totalVolumeNativeUnits3 - 1 / 3) < 1e-12 },
      { name: 'Shared face has reciprocal cell adjacency', passed: twoCellTopology.interiorFaceCount === 1 && twoCellTopology.boundaryFaceCount === 6 && twoCellTopology.faces.length === 7 && twoCellTopology.cellFaceIndices.every(indices => indices.length === 4) && sharedFace?.neighborCell !== null && sharedFace?.ownerCell !== sharedFace?.neighborCell },
      { name: 'Shared-face normal points from owner toward neighbor', passed: !!sharedFace && normalTowardNeighbor > 0 },
      { name: 'Shared-face flux orientation is opposite for adjacent cells', passed: !!sharedFace && ownerFacePosition >= 0 && neighborFacePosition >= 0 && twoCellTopology.cellFaceOrientations[sharedFace.ownerCell][ownerFacePosition] === 1 && twoCellTopology.cellFaceOrientations[sharedFace.neighborCell!][neighborFacePosition] === -1 },
      { name: 'Shared face area is correct', passed: !!sharedFace && Math.abs(sharedFace.areaM2 - 0.5) < 1e-12 },
    ];
    return { passed: checks.every(check => check.passed), checks };
  } catch {
    return { passed: false, checks: [{ name: 'Valid Gmsh topology regression fixtures', passed: false }] };
  }
}

export type GmshFiniteVolumeFace = {
  nodeIds: [number, number, number];
  ownerCell: number;
  neighborCell: number | null;
  boundaryName: string | null;
  centerM: [number, number, number];
  outwardNormal: [number, number, number];
  areaM2: number;
};

export type GmshFiniteVolumeTopology = {
  faces: GmshFiniteVolumeFace[];
  cellFaceIndices: number[][];
  /** +1 means the stored face normal is outward from this cell; -1 means inward. */
  cellFaceOrientations: number[][];
  interiorFaceCount: number;
  boundaryFaceCount: number;
  boundaryAreasM2: Record<string, number>;
};

/**
 * Builds oriented face connectivity and metric face geometry for a validated
 * SI tetrahedral mesh. The normal points out of ownerCell; for an interior
 * face, neighborCell is across that face. No flow equations are solved here.
 */
export function buildGmshFiniteVolumeTopology(mesh: MetricGmshFluidMesh): GmshFiniteVolumeTopology {
  if (!Number.isFinite(mesh.metersPerNativeUnit) || mesh.metersPerNativeUnit <= 0) throw new Error('Finite-volume topology requires an SI-converted mesh.');
  if (mesh.connectedComponents !== 1 || mesh.tetrahedra.length === 0) throw new Error('Finite-volume topology requires one non-empty connected fluid volume.');
  const nodeById = new Map(mesh.nodes.map(node => [node.id, node]));
  const boundaryByKey = new Map(mesh.boundaryFaces.map(face => [keyForFace(face.nodeIds), face]));
  const ownersByKey = new Map<string, { cell: number; oriented: [number, number, number] }[]>();
  const cellFaceIndices = mesh.tetrahedra.map(() => [] as number[]);
  const cellFaceOrientations = mesh.tetrahedra.map(() => [] as number[]);
  const faceRecords: GmshFiniteVolumeFace[] = [];
  const cellFaces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]] as const;
  for (let cellIndex = 0; cellIndex < mesh.tetrahedra.length; cellIndex++) {
    const ids = mesh.tetrahedra[cellIndex].nodeIds;
    const [a, b, c, d] = ids.map(id => nodeById.get(id)!);
    const signed6 = determinant(vector(a, b), vector(a, c), vector(a, d));
    if (!Number.isFinite(signed6) || Math.abs(signed6) <= 0) throw new Error('Invalid tetrahedron orientation while constructing face topology.');
    for (const localFace of cellFaces) {
      let oriented = localFace.map(index => ids[index]) as [number, number, number];
      if (signed6 < 0) oriented = [oriented[0], oriented[2], oriented[1]];
      const key = keyForFace(oriented);
      const owners = ownersByKey.get(key) ?? [];
      owners.push({ cell: cellIndex, oriented });
      ownersByKey.set(key, owners);
    }
  }
  for (const [key, owners] of ownersByKey) {
    if (owners.length > 2) throw new Error('Non-manifold face encountered while constructing finite-volume topology.');
    const owner = owners[0];
    const boundary = boundaryByKey.get(key);
    if (owners.length === 1 && !boundary) throw new Error('An exterior finite-volume face has no named boundary condition.');
    if (owners.length === 2 && boundary) throw new Error('An interior finite-volume face is incorrectly tagged as a boundary.');
    const p0 = nodeById.get(owner.oriented[0])!;
    const p1 = nodeById.get(owner.oriented[1])!;
    const p2 = nodeById.get(owner.oriented[2])!;
    const u = vector(p0, p1);
    const v = vector(p0, p2);
    const areaVector: [number, number, number] = [
      0.5 * (u[1] * v[2] - u[2] * v[1]),
      0.5 * (u[2] * v[0] - u[0] * v[2]),
      0.5 * (u[0] * v[1] - u[1] * v[0]),
    ];
    const areaM2 = Math.hypot(...areaVector);
    if (!Number.isFinite(areaM2) || areaM2 <= 0) throw new Error('Degenerate face area detected.');
    const faceIndex = faceRecords.length;
    faceRecords.push({
      nodeIds: owner.oriented, ownerCell: owner.cell, neighborCell: owners.length === 2 ? owners[1].cell : null,
      boundaryName: boundary?.physicalName ?? null,
      centerM: [(p0.x + p1.x + p2.x) / 3, (p0.y + p1.y + p2.y) / 3, (p0.z + p1.z + p2.z) / 3],
      outwardNormal: [areaVector[0] / areaM2, areaVector[1] / areaM2, areaVector[2] / areaM2], areaM2,
    });
    cellFaceIndices[owner.cell].push(faceIndex);
    cellFaceOrientations[owner.cell].push(1);
    if (owners.length === 2) {
      cellFaceIndices[owners[1].cell].push(faceIndex);
      cellFaceOrientations[owners[1].cell].push(-1);
    }
  }
  const boundaryAreasM2: Record<string, number> = {};
  let interiorFaceCount = 0;
  for (const face of faceRecords) {
    if (face.boundaryName) boundaryAreasM2[face.boundaryName] = (boundaryAreasM2[face.boundaryName] ?? 0) + face.areaM2;
    else interiorFaceCount++;
  }
  // Topology is also used by kernel fixtures and subdomains that intentionally
  // contain only walls or a subset of physical boundary groups. The Gmsh
  // application-import validator enforces the required inlet/outlet/wall
  // groups; this geometry builder must only require that each supplied
  // exterior face is named and has already passed the positive-area check.
  if (!Object.keys(boundaryAreasM2).length) throw new Error('Finite-volume topology requires at least one named exterior boundary group.');
  return { faces: faceRecords, cellFaceIndices, cellFaceOrientations, interiorFaceCount, boundaryFaceCount: faceRecords.length - interiorFaceCount, boundaryAreasM2 };
}
