import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshBoundaryFace } from './gmshFluidMesh';
import { solveTransientTetraEuler } from './transientTetraEuler';
import type { EulerPrimitive3D } from './tetraEuler';

type Point = { id: number; x: number; y: number; z: number };
const faceKey = (ids: number[]) => [...ids].sort((a, b) => a - b).join(':');
const tetraFaces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]] as const;
const determinant = (a: number[], b: number[], c: number[]) =>
  a[0] * (b[1] * c[2] - b[2] * c[1]) -
  a[1] * (b[0] * c[2] - b[2] * c[0]) +
  a[2] * (b[0] * c[1] - b[1] * c[0]);

function makeCouetteMesh(nx: number, ny: number, nz: number): MetricGmshFluidMesh {
  const length = 1;
  const height = 0.1;
  const width = 0.1;
  const nodes: Point[] = [];
  const nodeId = (i: number, j: number, k: number) => 1 + i + (nx + 1) * (j + (ny + 1) * k);
  for (let k = 0; k <= nz; k++) for (let j = 0; j <= ny; j++) for (let i = 0; i <= nx; i++) {
    nodes.push({ id: nodeId(i, j, k), x: length * i / nx, y: height * j / ny, z: width * k / nz });
  }
  const tetrahedra: MetricGmshFluidMesh['tetrahedra'] = [];
  const owners = new Map<string, number[]>();
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const v000 = nodeId(i, j, k), v100 = nodeId(i + 1, j, k);
    const v010 = nodeId(i, j + 1, k), v110 = nodeId(i + 1, j + 1, k);
    const v001 = nodeId(i, j, k + 1), v101 = nodeId(i + 1, j, k + 1);
    const v011 = nodeId(i, j + 1, k + 1), v111 = nodeId(i + 1, j + 1, k + 1);
    const splits: [number, number, number, number][] = [
      [v000, v100, v110, v111], [v000, v110, v010, v111],
      [v000, v010, v011, v111], [v000, v011, v001, v111],
      [v000, v001, v101, v111], [v000, v101, v100, v111],
    ];
    for (const ids of splits) {
      const p = ids.map(id => nodes[id - 1]);
      const volume = Math.abs(determinant(
        [p[1].x-p[0].x,p[1].y-p[0].y,p[1].z-p[0].z],
        [p[2].x-p[0].x,p[2].y-p[0].y,p[2].z-p[0].z],
        [p[3].x-p[0].x,p[3].y-p[0].y,p[3].z-p[0].z],
      )) / 6;
      tetrahedra.push({ nodeIds: ids, volumeM3: volume });
      const cell = tetrahedra.length - 1;
      for (const face of tetraFaces) {
        const key = faceKey(face.map(index => ids[index]));
        const list = owners.get(key) ?? [];
        list.push(cell);
        owners.set(key, list);
      }
    }
  }
  const boundaryFaces: GmshBoundaryFace[] = [];
  const counts: Record<string, number> = {};
  const byId = new Map(nodes.map(node => [node.id, node]));
  for (const [key, cells] of owners) {
    if (cells.length > 2) throw new Error('Manufactured Couette mesh contains a non-manifold face.');
    if (cells.length !== 1) continue;
    const ids = key.split(':').map(Number) as [number, number, number];
    const points = ids.map(id => byId.get(id)!);
    const x = points.reduce((sum, p) => sum + p.x, 0) / 3;
    const y = points.reduce((sum, p) => sum + p.y, 0) / 3;
    const z = points.reduce((sum, p) => sum + p.z, 0) / 3;
    const tolerance = 1e-10;
    const name = Math.abs(x) < tolerance ? 'inlet'
      : Math.abs(x - length) < tolerance ? 'outlet'
      : Math.abs(y) < tolerance ? 'wall'
      : Math.abs(y - height) < tolerance ? 'movingWall'
      : 'side';
    const physicalTag = name === 'inlet' ? 1 : name === 'outlet' ? 2 : name === 'wall' ? 3 : name === 'side' ? 4 : 5;
    boundaryFaces.push({ nodeIds: ids, physicalTag, physicalName: name });
    counts[name] = (counts[name] ?? 0) + 1;
    void z;
  }
  const totalVolumeM3 = tetrahedra.reduce((sum, cell) => sum + cell.volumeM3, 0);
  return {
    format: 'Gmsh 2.2 ASCII', nodes, tetrahedra, boundaryFaces,
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3], ['side', 4], ['movingWall', 5]]),
    boundaryFaceCounts: counts, totalVolumeM3,
    minimumCellVolumeM3: Math.min(...tetrahedra.map(cell => cell.volumeM3)),
    maximumCellVolumeM3: Math.max(...tetrahedra.map(cell => cell.volumeM3)),
    connectedComponents: 1, minimumCellQuality: 0.1, metersPerNativeUnit: 1,
  };
}

/**
 * Manufactured 3D planar-Couette wall-traction check. The exact solution is
 * u_x=U*y/H, giving |tau_xy|=mu*U/H on both plates. It runs the actual
 * tetrahedral gradient, wall-ghost, viscous-flux and transient diagnostic path.
 */
export function validateTetraCouetteWallShear3D(): {
  passed: boolean;
  expectedShearPa: number;
  measuredMeanShearPa: number;
  relativeError: number;
  faceCount: number;
  meshRuns: { cellsPerAxis: number; tetrahedra: number; measuredShearPa: number; lowerWallShearPa: number; upperWallShearPa: number; relativeError: number }[];
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const wallSpeedMps = 1;
  const viscosityPaS = 0.01;
  const heightM = 0.1;
  const densityKgM3 = 1.2;
  const pressurePa = 101325;
  const expectedShearPa = viscosityPaS * wallSpeedMps / heightM;
  const meshRuns = [2, 3, 4].map(cellsPerAxis => {
    const mesh = makeCouetteMesh(cellsPerAxis, cellsPerAxis, cellsPerAxis);
    const topology = buildGmshFiniteVolumeTopology(mesh);
    const initial: EulerPrimitive3D[] = mesh.tetrahedra.map(cell => {
      const y = cell.nodeIds.reduce((sum, id) => sum + mesh.nodes[id - 1].y, 0) / 4;
      return {
        densityKgM3,
        pressurePa,
        velocityMps: [wallSpeedMps * y / heightM, 0, 0],
      };
    });
    const result = solveTransientTetraEuler(mesh, topology, initial, {
      finalTimeS: 1e-12,
      cfl: 0.1,
      maximumSteps: 10,
      boundaryModes: { inlet: 'transmissive', outlet: 'transmissive', side: 'transmissive', wall: 'slip-wall', movingWall: 'slip-wall' },
      viscousTransport: { dynamicViscosityPaS: viscosityPaS, thermalConductivityWPerMK: 0 },
      viscousWallOptions: {
        wallBoundaryNames: ['wall', 'movingWall'],
        wallVelocityMps: [0, 0, 0],
        wallVelocityByBoundaryNameMps: { movingWall: [wallSpeedMps, 0, 0] },
        zeroGradientBoundaryNames: ['inlet', 'outlet', 'side'],
        thermalBoundary: { mode: 'adiabatic' },
      },
    });
    const measured = result.boundaryWallShearPa?.wall;
    const movingMeasured = result.boundaryWallShearPa?.movingWall;
    if (!measured || !movingMeasured) throw new Error('Manufactured Couette benchmark did not report both stationary- and moving-wall shear.');
    const relativeError = Math.max(
      Math.abs(measured.areaWeightedMeanPa - expectedShearPa) / expectedShearPa,
      Math.abs(movingMeasured.areaWeightedMeanPa - expectedShearPa) / expectedShearPa,
    );
    return {
      cellsPerAxis,
      tetrahedra: mesh.tetrahedra.length,
      measuredShearPa: 0.5 * (measured.areaWeightedMeanPa + movingMeasured.areaWeightedMeanPa),
      lowerWallShearPa: measured.areaWeightedMeanPa,
      upperWallShearPa: movingMeasured.areaWeightedMeanPa,
      relativeError,
      faceCount: measured.faceCount + movingMeasured.faceCount,
    };
  });
  const finest = meshRuns[meshRuns.length - 1];
  const maximumRelativeError = Math.max(...meshRuns.map(run => run.relativeError));
  const refinementDifference = Math.abs(meshRuns[2].measuredShearPa - meshRuns[0].measuredShearPa) / expectedShearPa;
  const checks = [
    { name: 'Both stationary and moving no-slip plates report finite positive wall shear on all meshes', passed: meshRuns.every(run => Number.isFinite(run.measuredShearPa) && run.measuredShearPa > 0 && run.lowerWallShearPa > 0 && run.upperWallShearPa > 0 && run.faceCount > 0), value: meshRuns.reduce((sum, run) => sum + run.faceCount, 0), limit: 1 },
    { name: '3D solver wall shear matches exact planar-Couette traction on every mesh', passed: maximumRelativeError < 0.03, value: maximumRelativeError, limit: 0.03 },
    { name: 'Wall-shear result is stable from coarse to fine tetrahedral mesh', passed: refinementDifference < 1e-6, value: refinementDifference, limit: 1e-6 },
  ];
  return {
    passed: checks.every(check => check.passed),
    expectedShearPa,
    measuredMeanShearPa: finest.measuredShearPa,
    relativeError: finest.relativeError,
    faceCount: finest.faceCount,
    meshRuns: meshRuns.map(({ cellsPerAxis, tetrahedra, measuredShearPa, lowerWallShearPa, upperWallShearPa, relativeError }) =>
      ({ cellsPerAxis, tetrahedra, measuredShearPa, lowerWallShearPa, upperWallShearPa, relativeError })),
    checks,
  };
}
