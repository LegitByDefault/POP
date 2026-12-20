import type { MetricGmshFluidMesh, GmshFiniteVolumeTopology } from './gmshFluidMesh';
import { solveCsrPcg3D, type CsrMatrix3D, type PcgOptions3D, type PcgResult3D } from './sparseLinearSolver3D';

export type TetraPressureBoundaryValues3D = {
  /** Prescribed static pressure in Pa for named Dirichlet boundaries. */
  pressurePa: Record<string, number>;
  /** Named boundaries treated as zero-normal-gradient (impermeable) walls. */
  zeroGradientNames?: string[];
  /** Maximum permitted tangential/normal center-line ratio for TPFA. */
  maximumNonOrthogonality?: number;
};

export type TetraPressureSystem3D = {
  matrix: CsrMatrix3D;
  rightHandSide: Float64Array;
  cellCentersM: [number, number, number][];
  interiorFaceCount: number;
  pressureBoundaryFaceCount: number;
  zeroGradientBoundaryFaceCount: number;
  maximumNonOrthogonality: number;
};

/**
 * Assemble a cell-centred two-point finite-volume pressure Laplacian on a
 * tetrahedral mesh. The method is intentionally restricted to orthogonal
 * center-to-center connections: meshes exceeding the configured
 * non-orthogonality limit are rejected rather than silently receiving an
 * inconsistent TPFA pressure gradient. Prescribed pressure boundaries are
 * Dirichlet; named wall boundaries are homogeneous Neumann.
 *
 * This is the scalar pressure operator only. It does not by itself provide
 * momentum prediction, velocity correction, or a Navier–Stokes solution.
 */
export function assembleTetraPressurePoisson3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  boundaries: TetraPressureBoundaryValues3D,
): TetraPressureSystem3D {
  const count = mesh.tetrahedra.length;
  if (!count || topology.cellFaceIndices.length !== count ||
      topology.cellFaceOrientations.length !== count) {
    throw new RangeError('Pressure assembly requires matching non-empty tetrahedral cells and finite-volume topology.');
  }
  const maximumNonOrthogonality = boundaries.maximumNonOrthogonality ?? 0.15;
  if (!Number.isFinite(maximumNonOrthogonality) || maximumNonOrthogonality < 0 || maximumNonOrthogonality >= 1) {
    throw new RangeError('Maximum pressure-operator non-orthogonality must be in [0, 1).');
  }
  const pressureValues = boundaries.pressurePa ?? {};
  for (const [name, value] of Object.entries(pressureValues)) {
    if (!name || !Number.isFinite(value) || value <= 0) throw new RangeError('Prescribed pressure boundaries require non-empty names and positive finite absolute pressures.');
  }
  const zeroGradient = new Set(boundaries.zeroGradientNames ?? ['wall']);
  for (const name of zeroGradient) {
    if (Object.prototype.hasOwnProperty.call(pressureValues, name)) throw new Error('Boundary "' + name + '" cannot be both prescribed-pressure and zero-gradient.');
  }
  const nodeById = new Map(mesh.nodes.map(node => [node.id, node]));
  const centers = mesh.tetrahedra.map(cell => {
    const points = cell.nodeIds.map(id => nodeById.get(id));
    if (points.some(point => !point)) throw new Error('Pressure assembly found a tetrahedron with a missing node.');
    return [0, 1, 2].map(axis => points.reduce((sum, point) => sum + (axis === 0 ? point!.x : axis === 1 ? point!.y : point!.z), 0) / 4) as [number, number, number];
  });
  const rows = Array.from({ length: count }, () => new Map<number, number>());
  const rhs = new Float64Array(count);
  let interiorFaceCount = 0;
  let pressureBoundaryFaceCount = 0;
  let zeroGradientBoundaryFaceCount = 0;
  let observedMaximumNonOrthogonality = 0;
  const add = (row: number, column: number, value: number) => {
    rows[row].set(column, (rows[row].get(column) ?? 0) + value);
  };
  const geometryCoefficient = (
    delta: [number, number, number],
    normal: [number, number, number],
    area: number,
    description: string,
  ) => {
    const distance = Math.hypot(...delta);
    const normalDistance = delta[0] * normal[0] + delta[1] * normal[1] + delta[2] * normal[2];
    if (!(distance > 0) || !(normalDistance > 0) || !(area > 0) ||
        !Number.isFinite(distance + normalDistance + area)) {
      throw new Error(description + ' has invalid or reversed pressure-center geometry.');
    }
    const tangentialRatio = Math.sqrt(Math.max(0, distance * distance - normalDistance * normalDistance)) / normalDistance;
    observedMaximumNonOrthogonality = Math.max(observedMaximumNonOrthogonality, tangentialRatio);
    if (tangentialRatio > maximumNonOrthogonality) {
      throw new Error(description + ' exceeds the TPFA orthogonality limit (' + tangentialRatio.toPrecision(4) + ' > ' + maximumNonOrthogonality + '); a non-orthogonal correction scheme is required.');
    }
    const coefficient = area / normalDistance;
    if (!(coefficient > 0) || !Number.isFinite(coefficient)) throw new Error(description + ' produced an invalid pressure transmissibility.');
    return coefficient;
  };

  for (const face of topology.faces) {
    if (!Number.isInteger(face.ownerCell) || face.ownerCell < 0 || face.ownerCell >= count ||
        (face.neighborCell !== null && (!Number.isInteger(face.neighborCell) || face.neighborCell < 0 || face.neighborCell >= count || face.neighborCell === face.ownerCell)) ||
        !Number.isFinite(face.areaM2) || face.areaM2 <= 0 ||
        !face.centerM.every(Number.isFinite) || !face.outwardNormal.every(Number.isFinite) ||
        Math.abs(Math.hypot(...face.outwardNormal) - 1) > 1e-8) {
      throw new RangeError('Pressure assembly received invalid finite-volume face geometry or cell indices.');
    }
    const ownerCenter = centers[face.ownerCell];
    if (!ownerCenter) throw new Error('Pressure face owner cell is out of range.');
    if (face.neighborCell !== null) {
      const neighborCenter = centers[face.neighborCell];
      if (!neighborCenter) throw new Error('Pressure face neighbor cell is out of range.');
      const delta = neighborCenter.map((value, axis) => value - ownerCenter[axis]) as [number, number, number];
      const coefficient = geometryCoefficient(delta, face.outwardNormal, face.areaM2, 'Interior face');
      add(face.ownerCell, face.ownerCell, coefficient);
      add(face.ownerCell, face.neighborCell, -coefficient);
      add(face.neighborCell, face.neighborCell, coefficient);
      add(face.neighborCell, face.ownerCell, -coefficient);
      interiorFaceCount++;
      continue;
    }
    const name = face.boundaryName;
    if (!name) throw new Error('Pressure boundary face has no physical name.');
    if (zeroGradient.has(name)) {
      zeroGradientBoundaryFaceCount++;
      continue;
    }
    const prescribed = pressureValues[name];
    if (prescribed === undefined) throw new Error('Pressure boundary "' + name + '" is neither prescribed nor declared zero-gradient.');
    const delta = face.centerM.map((value, axis) => value - ownerCenter[axis]) as [number, number, number];
    const coefficient = geometryCoefficient(delta, face.outwardNormal, face.areaM2, 'Pressure boundary "' + name + '"');
    add(face.ownerCell, face.ownerCell, coefficient);
    rhs[face.ownerCell] += coefficient * prescribed;
    pressureBoundaryFaceCount++;
  }

  if (!pressureBoundaryFaceCount) throw new Error('Pressure Poisson system has no prescribed-pressure boundary and retains a constant-pressure nullspace.');
  const rowOffsets = new Int32Array(count + 1);
  const columns: number[] = [];
  const values: number[] = [];
  for (let row = 0; row < count; row++) {
    const entries = [...rows[row].entries()].sort((a, b) => a[0] - b[0]);
    if (!(rows[row].get(row)! > 0)) throw new Error('Pressure cell ' + row + ' has no positive diagonal coupling.');
    for (const [column, value] of entries) {
      if (!Number.isFinite(value)) throw new Error('Pressure matrix contains a non-finite coefficient.');
      columns.push(column);
      values.push(value);
    }
    rowOffsets[row + 1] = columns.length;
  }
  return {
    matrix: { size: count, rowOffsets, columnIndices: Int32Array.from(columns), values: Float64Array.from(values) },
    rightHandSide: rhs,
    cellCentersM: centers,
    interiorFaceCount,
    pressureBoundaryFaceCount,
    zeroGradientBoundaryFaceCount,
    maximumNonOrthogonality: observedMaximumNonOrthogonality,
  };
}

export type TetraPressureSolveResult3D = TetraPressureSystem3D & { linearSolve: PcgResult3D };

/** Assemble and solve the restricted orthogonal-mesh pressure Laplacian. */
export function solveTetraPressurePoisson3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  boundaries: TetraPressureBoundaryValues3D,
  options: PcgOptions3D = {},
): TetraPressureSolveResult3D {
  const system = assembleTetraPressurePoisson3D(mesh, topology, boundaries);
  return { ...system, linearSolve: solveCsrPcg3D(system.matrix, system.rightHandSide, options) };
}
