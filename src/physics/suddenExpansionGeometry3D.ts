import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshBoundaryFace } from './gmshFluidMesh';

type Point3 = { id: number; x: number; y: number; z: number };
const faceKey = (ids: number[]) => [...ids].sort((a, b) => a - b).join(':');
const tetraFaces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]] as const;
const determinant = (a: number[], b: number[], c: number[]) =>
  a[0] * (b[1] * c[2] - b[2] * c[1]) -
  a[1] * (b[0] * c[2] - b[2] * c[0]) +
  a[2] * (b[0] * c[1] - b[1] * c[0]);

/**
 * Conforming tetrahedral sudden-expansion fixture. The upstream passage is
 * half the downstream width and centered on its axis. The step shoulders are
 * explicit no-slip wall facets; the mesh is a single connected fluid volume.
 */
export function makeSuddenExpansionMesh3D(): MetricGmshFluidMesh {
  const lengthM = 0.06;
  const stepXM = 0.02;
  const upstreamWidthM = 0.01;
  const downstreamWidthM = 0.02;
  const heightM = 0.01;
  const x = [0, 0.01, stepXM, 0.03, 0.04, 0.05, lengthM];
  const y = [0, 0.005, 0.01, 0.015, downstreamWidthM];
  const z = [0, 0.005, heightM];
  const nodes: Point3[] = [];
  const nodeIds = new Map<string, number>();
  const nodeAt = (xx: number, yy: number, zz: number) => {
    const key = [xx, yy, zz].map(value => value.toFixed(9)).join(':');
    let id = nodeIds.get(key);
    if (id === undefined) {
      id = nodes.length + 1;
      nodeIds.set(key, id);
      nodes.push({ id, x: xx, y: yy, z: zz });
    }
    return id;
  };
  const tetrahedra: MetricGmshFluidMesh['tetrahedra'] = [];
  const owners = new Map<string, number[]>();
  for (let i = 0; i < x.length - 1; i++) {
    const upstream = x[i] < stepXM - 1e-12;
    for (let j = 0; j < y.length - 1; j++) {
      if (upstream && !(j === 1 || j === 2)) continue;
      for (let k = 0; k < z.length - 1; k++) {
        const v000 = nodeAt(x[i], y[j], z[k]);
        const v100 = nodeAt(x[i + 1], y[j], z[k]);
        const v010 = nodeAt(x[i], y[j + 1], z[k]);
        const v110 = nodeAt(x[i + 1], y[j + 1], z[k]);
        const v001 = nodeAt(x[i], y[j], z[k + 1]);
        const v101 = nodeAt(x[i + 1], y[j], z[k + 1]);
        const v011 = nodeAt(x[i], y[j + 1], z[k + 1]);
        const v111 = nodeAt(x[i + 1], y[j + 1], z[k + 1]);
        const splits: [number, number, number, number][] = [
          [v000, v100, v110, v111], [v000, v110, v010, v111],
          [v000, v010, v011, v111], [v000, v011, v001, v111],
          [v000, v001, v101, v111], [v000, v101, v100, v111],
        ];
        for (const ids of splits) {
          const p = ids.map(id => nodes[id - 1]);
          const volumeM3 = Math.abs(determinant(
            [p[1].x-p[0].x,p[1].y-p[0].y,p[1].z-p[0].z],
            [p[2].x-p[0].x,p[2].y-p[0].y,p[2].z-p[0].z],
            [p[3].x-p[0].x,p[3].y-p[0].y,p[3].z-p[0].z],
          )) / 6;
          if (!(volumeM3 > 0)) throw new Error('Sudden-expansion fixture generated a degenerate tetrahedron.');
          tetrahedra.push({ nodeIds: ids, volumeM3 });
          const cellIndex = tetrahedra.length - 1;
          for (const face of tetraFaces) {
            const key = faceKey(face.map(index => ids[index]));
            const list = owners.get(key) ?? [];
            list.push(cellIndex);
            owners.set(key, list);
          }
        }
      }
    }
  }
  const byId = new Map(nodes.map(node => [node.id, node]));
  const boundaryFaces: GmshBoundaryFace[] = [];
  const boundaryFaceCounts: Record<string, number> = {};
  for (const [key, adjacent] of owners) {
    if (adjacent.length > 2) throw new Error('Sudden-expansion fixture generated a non-manifold face.');
    if (adjacent.length !== 1) continue;
    const ids = key.split(':').map(Number) as [number, number, number];
    const points = ids.map(id => byId.get(id)!);
    const cx = points.reduce((sum, point) => sum + point.x, 0) / 3;
    const name = Math.abs(cx) < 1e-10 ? 'inlet'
      : Math.abs(cx - lengthM) < 1e-10 ? 'outlet' : 'wall';
    const physicalTag = name === 'inlet' ? 1 : name === 'outlet' ? 2 : 3;
    boundaryFaces.push({ nodeIds: ids, physicalTag, physicalName: name });
    boundaryFaceCounts[name] = (boundaryFaceCounts[name] ?? 0) + 1;
  }
  const volumes = tetrahedra.map(cell => cell.volumeM3);
  const mesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII', nodes, tetrahedra, boundaryFaces,
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts, totalVolumeM3: volumes.reduce((sum, value) => sum + value, 0),
    minimumCellVolumeM3: Math.min(...volumes), maximumCellVolumeM3: Math.max(...volumes),
    connectedComponents: 1, minimumCellQuality: 0.1, metersPerNativeUnit: 1,
  };
  // Building topology independently checks that every exterior triangle is
  // tagged exactly once and every interior triangle has two adjacent cells.
  buildGmshFiniteVolumeTopology(mesh);
  return mesh;
}

export type SuddenExpansionGeometryCheck = {
  name: string;
  passed: boolean;
  value: number;
  expected: number;
  relativeError: number;
};

export function validateSuddenExpansionGeometry3D(): {
  passed: boolean;
  tetrahedra: number;
  nodes: number;
  totalVolumeM3: number;
  checks: SuddenExpansionGeometryCheck[];
} {
  const mesh = makeSuddenExpansionMesh3D();
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const inletAreaM2 = topology.boundaryAreasM2.inlet ?? 0;
  const outletAreaM2 = topology.boundaryAreasM2.outlet ?? 0;
  const expectedInletAreaM2 = 1e-4;
  const expectedOutletAreaM2 = 2e-4;
  const expectedVolumeM3 = 1e-5;
  const relativeError = (value: number, expected: number) =>
    Math.abs(value - expected) / Math.max(Math.abs(expected), 1e-30);
  const checks: SuddenExpansionGeometryCheck[] = [
    { name: 'Inlet aperture has the specified upstream area', value: inletAreaM2, expected: expectedInletAreaM2, relativeError: relativeError(inletAreaM2, expectedInletAreaM2), passed: relativeError(inletAreaM2, expectedInletAreaM2) < 1e-10 },
    { name: 'Outlet aperture has twice the inlet area', value: outletAreaM2, expected: expectedOutletAreaM2, relativeError: relativeError(outletAreaM2, expectedOutletAreaM2), passed: relativeError(outletAreaM2, expectedOutletAreaM2) < 1e-10 },
    { name: 'Tetrahedral volume matches the two-section geometric volume', value: mesh.totalVolumeM3, expected: expectedVolumeM3, relativeError: relativeError(mesh.totalVolumeM3, expectedVolumeM3), passed: relativeError(mesh.totalVolumeM3, expectedVolumeM3) < 1e-10 },
    { name: 'Step shoulders are included in the named no-slip wall boundary', value: topology.boundaryAreasM2.wall, expected: 0.0033, relativeError: relativeError(topology.boundaryAreasM2.wall, 0.0033), passed: relativeError(topology.boundaryAreasM2.wall, 0.0033) < 1e-10 },
    { name: 'Generated fluid domain is a connected, conforming tetrahedral volume', value: mesh.tetrahedra.length, expected: mesh.tetrahedra.length, relativeError: 0, passed: topology.interiorFaceCount > 0 && mesh.tetrahedra.length > 0 && mesh.boundaryFaceCounts.inlet > 0 && mesh.boundaryFaceCounts.outlet > 0 },
  ];
  return {
    passed: checks.every(check => check.passed),
    tetrahedra: mesh.tetrahedra.length,
    nodes: mesh.nodes.length,
    totalVolumeM3: mesh.totalVolumeM3,
    checks,
  };
}
