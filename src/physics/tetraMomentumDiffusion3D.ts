import { buildGmshFiniteVolumeTopology, type MetricGmshFluidMesh, type GmshFiniteVolumeTopology } from './gmshFluidMesh';
import { solveCsrPcg3D, type CsrMatrix3D, type PcgOptions3D, type PcgResult3D } from './sparseLinearSolver3D';
import { reconstructTetraCellScalarGradientsFromTopology3D, reconstructTetraFaceFluxDivergenceGradientFromTopology3D, reconstructTetraVelocityDivergenceGradientFromTopology3D } from './tetraScalarGradient3D';

export type TetraMomentumDiffusionOptions3D = {
  densityKgM3: number;
  dynamicViscosityPaS: number;
  timeStepS: number;
  /** Velocity at the start of the physical time step; held fixed during pressure-coupling corrector iterations. */
  transientVelocityMps?: [number, number, number][];
  /** Prescribed velocity on no-slip Dirichlet boundaries, keyed by physical name. */
  wallVelocityByBoundaryNameMps: Record<string, [number, number, number]>;
  /** Exterior boundaries with zero normal diffusive gradient, such as open faces. */
  zeroGradientBoundaryNames?: string[];
  /** Cell-centred pressure gradients in Pa/m; contributes -V grad(p) to momentum RHS. */
  pressureGradientPaPerM?: [number, number, number][];
  /** Cell-centred velocity divergence, ∇·u, in 1/s. Its gradient is reconstructed from mesh topology when supplied. */
  velocityDivergencePerS?: number[];
  /** Reconstruct ∇(∇·u) from the conservative projected face-volume-flux field. */
  faceVolumeFluxM3PerS?: number[];
  /** Reconstruct ∇(∇·u) directly from previousVelocityMps using two face-connected neighbor rings. */
  reconstructVelocityDivergenceGradientFromVelocity?: boolean;
  /** Explicit gradient of velocity divergence, ∇(∇·u), in 1/(m·s); mutually exclusive with velocityDivergencePerS. */
  velocityDivergenceGradientPerMpsM?: [number, number, number][];
  /** Oriented face mass flow in kg/s, positive out of each face's owner cell. */
  faceMassFlowKgPerS?: number[];
  /** Velocity prescribed only on boundary faces with negative (inflow) mass flow. */
  inletVelocityByBoundaryNameMps?: Record<string, [number, number, number]>;
  maximumNonOrthogonality?: number;
  /** Relative per-cell mass-flow imbalance tolerance for supplied incompressible face fluxes. */
  massFlowContinuityRelativeTolerance?: number;
};

export type TetraMomentumDiffusionResult3D = {
  matrix: CsrMatrix3D;
  velocityMps: [number, number, number][];
  linearSolves: [PcgResult3D, PcgResult3D, PcgResult3D];
  maximumNonOrthogonality: number;
};

/**
 * Backward-Euler implicit viscous-diffusion predictor for the three velocity
 * components on a tetrahedral cell-centred finite-volume mesh:
 *   (rho V/dt) u_new - div(mu grad(u_new)) = (rho V/dt) u_old - V grad(p).
 *
 * This is deliberately only the transient diffusion part of a momentum
 * predictor. A supplied cell-centred pressure gradient is included as an
 * explicit momentum source and an optional conservative first-order upwind
 * convective flux from supplied face mass flows. It omits implicit convection
 * linearization and the vector div(tau) cross-component correction; it is not
 * a Navier–Stokes solver.
 * Orthogonal two-point face diffusion is used and non-orthogonal meshes are
 * rejected rather than silently receiving an inconsistent correction.
 */
export function solveTetraImplicitMomentumDiffusion3D(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  previousVelocityMps: [number, number, number][],
  options: TetraMomentumDiffusionOptions3D,
  pcgOptions: PcgOptions3D = {},
): TetraMomentumDiffusionResult3D {
  const count = mesh.tetrahedra.length;
  const rho = options.densityKgM3;
  const mu = options.dynamicViscosityPaS;
  const dt = options.timeStepS;
  const wall = options.wallVelocityByBoundaryNameMps;
  const zeroNames = options.zeroGradientBoundaryNames ?? ['inlet', 'outlet'];
  const maximumNonOrthogonality = options.maximumNonOrthogonality ?? 0.15;
  const massFlowContinuityRelativeTolerance = options.massFlowContinuityRelativeTolerance ?? 1e-8;
  if (!count || previousVelocityMps.length !== count ||
      topology.cellFaceIndices.length !== count || topology.cellFaceOrientations.length !== count ||
      topology.faces.length !== count * 4 - topology.interiorFaceCount ||
      !Number.isFinite(rho) || rho <= 0 || !Number.isFinite(mu) || mu < 0 ||
      !Number.isFinite(dt) || dt <= 0 ||
      !Number.isFinite(maximumNonOrthogonality) || maximumNonOrthogonality < 0 || maximumNonOrthogonality >= 1 ||
      !Number.isFinite(massFlowContinuityRelativeTolerance) || massFlowContinuityRelativeTolerance < 0 || massFlowContinuityRelativeTolerance >= 1 ||
      !wall || Object.entries(wall).some(([name, velocity]) =>
        !name || !Array.isArray(velocity) || velocity.length !== 3 || !velocity.every(Number.isFinite)) ||
      !Array.isArray(zeroNames) || zeroNames.some(name => typeof name !== 'string' || !name) ||
      new Set(zeroNames).size !== zeroNames.length ||
      previousVelocityMps.some(velocity => !Array.isArray(velocity) || velocity.length !== 3 || !velocity.every(Number.isFinite)) ||
      (options.transientVelocityMps !== undefined &&
        (options.transientVelocityMps.length !== count || options.transientVelocityMps.some(velocity =>
          !Array.isArray(velocity) || velocity.length !== 3 || !velocity.every(Number.isFinite)))) ||
      (options.pressureGradientPaPerM !== undefined &&
        (options.pressureGradientPaPerM.length !== count ||
         options.pressureGradientPaPerM.some(gradient => !Array.isArray(gradient) || gradient.length !== 3 || !gradient.every(Number.isFinite)))) ||
      (options.velocityDivergenceGradientPerMpsM !== undefined &&
        (options.velocityDivergenceGradientPerMpsM.length !== count ||
         options.velocityDivergenceGradientPerMpsM.some(gradient => !Array.isArray(gradient) || gradient.length !== 3 || !gradient.every(Number.isFinite)))) ||
      (options.velocityDivergencePerS !== undefined &&
        (options.velocityDivergencePerS.length !== count || !options.velocityDivergencePerS.every(Number.isFinite))) ||
      (options.velocityDivergencePerS !== undefined && options.velocityDivergenceGradientPerMpsM !== undefined) ||
      (options.reconstructVelocityDivergenceGradientFromVelocity === true &&
        (options.velocityDivergencePerS !== undefined || options.velocityDivergenceGradientPerMpsM !== undefined || options.faceVolumeFluxM3PerS !== undefined)) ||
      (options.faceVolumeFluxM3PerS !== undefined &&
        (options.faceVolumeFluxM3PerS.length !== topology.faces.length || !options.faceVolumeFluxM3PerS.every(Number.isFinite) ||
         options.velocityDivergencePerS !== undefined || options.velocityDivergenceGradientPerMpsM !== undefined)) ||
      (options.faceMassFlowKgPerS !== undefined &&
        (options.faceMassFlowKgPerS.length !== topology.faces.length || !options.faceMassFlowKgPerS.every(Number.isFinite))) ||
      (options.inletVelocityByBoundaryNameMps !== undefined &&
        Object.entries(options.inletVelocityByBoundaryNameMps).some(([name, velocity]) =>
          !name || !Array.isArray(velocity) || velocity.length !== 3 || !velocity.every(Number.isFinite)))) {
    throw new RangeError('Implicit momentum diffusion requires a valid mesh, finite velocity field, positive density and time step, and non-negative viscosity, and explicit boundary conditions.');
  }
  if (options.faceVolumeFluxM3PerS !== undefined && options.faceMassFlowKgPerS !== undefined) {
    for (let face = 0; face < topology.faces.length; face++) {
      const expectedMassFlow = rho * options.faceVolumeFluxM3PerS[face];
      const suppliedMassFlow = options.faceMassFlowKgPerS[face];
      const tolerance = Math.max(1e-12,
        massFlowContinuityRelativeTolerance * Math.max(Math.abs(expectedMassFlow), Math.abs(suppliedMassFlow)));
      if (Math.abs(expectedMassFlow - suppliedMassFlow) > tolerance) {
        throw new Error('Momentum mass flow and projected volume flux disagree on face ' + face +
          '; constant-density flux consistency is required.');
      }
    }
  }
  const zero = new Set(zeroNames);
  for (const name of Object.keys(wall)) if (zero.has(name)) {
    throw new Error('Momentum boundary "' + name + '" has conflicting wall and zero-gradient conditions.');
  }

  const nodeById = new Map(mesh.nodes.map(node => [node.id, node]));
  if (nodeById.size !== mesh.nodes.length || mesh.nodes.some(node =>
    !Number.isInteger(node.id) || !Number.isFinite(node.x + node.y + node.z))) {
    throw new Error('Momentum diffusion requires unique finite mesh nodes.');
  }
  const centers = mesh.tetrahedra.map(cell => {
    if (cell.nodeIds.length !== 4 || new Set(cell.nodeIds).size !== 4 ||
        !Number.isFinite(cell.volumeM3) || cell.volumeM3 <= 0) {
      throw new Error('Momentum diffusion requires four distinct vertices and positive cell volume.');
    }
    const points = cell.nodeIds.map(id => nodeById.get(id));
    if (points.some(point => !point)) throw new Error('Momentum diffusion found a cell with a missing mesh node.');
    return [0, 1, 2].map(axis => points.reduce((sum, point) =>
      sum + (axis === 0 ? point!.x : axis === 1 ? point!.y : point!.z), 0) / 4) as [number, number, number];
  });

  const incidence = topology.faces.map(() => new Map<number, number>());
  for (let cell = 0; cell < count; cell++) {
    const faceIds = topology.cellFaceIndices[cell];
    const signs = topology.cellFaceOrientations[cell];
    if (!Array.isArray(faceIds) || !Array.isArray(signs) || faceIds.length !== 4 ||
        signs.length !== 4 || new Set(faceIds).size !== 4) {
      throw new Error('Momentum diffusion requires four distinct oriented faces per tetrahedron.');
    }
    for (let local = 0; local < 4; local++) {
      const faceIndex = faceIds[local];
      if (!Number.isInteger(faceIndex) || faceIndex < 0 || faceIndex >= topology.faces.length ||
          (signs[local] !== 1 && signs[local] !== -1) || incidence[faceIndex].has(cell)) {
        throw new Error('Momentum diffusion found invalid cell-face incidence.');
      }
      incidence[faceIndex].set(cell, signs[local]);
    }
  }
  for (let index = 0; index < topology.faces.length; index++) {
    const face = topology.faces[index];
    if (!Number.isInteger(face.ownerCell) || incidence[index].get(face.ownerCell) !== 1 ||
        (face.neighborCell === null ? incidence[index].size !== 1 :
          !Number.isInteger(face.neighborCell) || incidence[index].get(face.neighborCell) !== -1 ||
          incidence[index].size !== 2) ||
        !Array.isArray(face.nodeIds) || face.nodeIds.length !== 3 ||
        new Set(face.nodeIds).size !== 3 ||
        face.nodeIds.some(nodeId => !Number.isInteger(nodeId))) {
      throw new Error('Momentum diffusion found malformed face connectivity or orientation.');
    }
    const adjacent = face.neighborCell === null ? [face.ownerCell] : [face.ownerCell, face.neighborCell];
    for (const cellIndex of adjacent) {
      const nodes = new Set(mesh.tetrahedra[cellIndex].nodeIds);
      if (face.nodeIds.some(nodeId => !nodes.has(nodeId))) {
        throw new Error('Momentum diffusion face references a node outside an adjacent tetrahedron.');
      }
    }
  }

  if (options.faceMassFlowKgPerS !== undefined) {
    for (let cell = 0; cell < count; cell++) {
      let netOutflow = 0;
      let absoluteFlow = 0;
      for (let local = 0; local < 4; local++) {
        const faceIndex = topology.cellFaceIndices[cell][local];
        const orientedFlow = topology.cellFaceOrientations[cell][local] * options.faceMassFlowKgPerS[faceIndex];
        netOutflow += orientedFlow;
        absoluteFlow += Math.abs(orientedFlow);
      }
      const allowedImbalance = Math.max(1e-12, massFlowContinuityRelativeTolerance * absoluteFlow);
      if (!Number.isFinite(netOutflow) || Math.abs(netOutflow) > allowedImbalance) {
        throw new Error('Momentum predictor face mass flows violate cell continuity in tetrahedron ' +
          cell + ' (' + netOutflow.toPrecision(5) + ' kg/s net; tolerance ' +
          allowedImbalance.toPrecision(5) + ' kg/s).');
      }
    }
  }

  if (options.faceMassFlowKgPerS !== undefined) {
    for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
      const face = topology.faces[faceIndex];
      if (face.neighborCell !== null || !face.boundaryName || wall[face.boundaryName] === undefined) continue;
      const wallVelocity = wall[face.boundaryName];
      const expectedWallMassFlow = rho * face.areaM2 *
        wallVelocity.reduce((sum, component, axis) => sum + component * face.outwardNormal[axis], 0);
      const actualMassFlow = options.faceMassFlowKgPerS[faceIndex];
      const tolerance = Math.max(1e-12, massFlowContinuityRelativeTolerance *
        Math.max(Math.abs(expectedWallMassFlow), Math.abs(actualMassFlow)));
      if (Math.abs(actualMassFlow - expectedWallMassFlow) > tolerance) {
        throw new Error('Momentum face mass flow on no-slip wall "' + face.boundaryName +
          '" is inconsistent with its prescribed wall-normal velocity.');
      }
    }
  }

  const reconstructedDivergenceGradient = options.velocityDivergencePerS !== undefined ?
    reconstructTetraCellScalarGradientsFromTopology3D(mesh, topology, options.velocityDivergencePerS).gradientsPerM :
    options.faceVolumeFluxM3PerS !== undefined ?
      reconstructTetraFaceFluxDivergenceGradientFromTopology3D(mesh, topology, options.faceVolumeFluxM3PerS).divergenceGradientPerMpsM :
    options.reconstructVelocityDivergenceGradientFromVelocity === true ?
      reconstructTetraVelocityDivergenceGradientFromTopology3D(mesh, topology, previousVelocityMps).divergenceGradientPerMpsM : undefined;

  const rows = Array.from({ length: count }, () => new Map<number, number>());
  const rhs = [new Float64Array(count), new Float64Array(count), new Float64Array(count)];
  const add = (row: number, column: number, value: number) =>
    rows[row].set(column, (rows[row].get(column) ?? 0) + value);
  const transientVelocity = options.transientVelocityMps ?? previousVelocityMps;
  for (let cell = 0; cell < count; cell++) {
    const transient = rho * mesh.tetrahedra[cell].volumeM3 / dt;
    if (!Number.isFinite(transient) || transient <= 0) throw new Error('Momentum transient coefficient is invalid.');
    add(cell, cell, transient);
    for (let axis = 0; axis < 3; axis++) {
      const pressureGradient = options.pressureGradientPaPerM?.[cell][axis] ?? 0;
      const divergenceGradient = options.velocityDivergenceGradientPerMpsM?.[cell][axis] ?? reconstructedDivergenceGradient?.[cell][axis] ?? 0;
      rhs[axis][cell] = transient * transientVelocity[cell][axis] -
        mesh.tetrahedra[cell].volumeM3 * pressureGradient +
        mesh.tetrahedra[cell].volumeM3 * (mu / 3) * divergenceGradient;
    }
  }

  const convectiveResidual = Array.from({ length: count }, () => [0, 0, 0] as [number, number, number]);
  const inletVelocities = options.inletVelocityByBoundaryNameMps ?? {};
  for (let faceIndex = 0; faceIndex < topology.faces.length; faceIndex++) {
    const face = topology.faces[faceIndex];
    const massFlow = options.faceMassFlowKgPerS?.[faceIndex] ?? 0;
    if (face.neighborCell === null && massFlow < 0) {
      const inletVelocity = inletVelocities[face.boundaryName ?? ''];
      if (!inletVelocity) {
        throw new Error('Momentum inflow face "' + (face.boundaryName ?? 'unnamed') + '" requires a prescribed inlet velocity.');
      }
      for (let axis = 0; axis < 3; axis++) {
        convectiveResidual[face.ownerCell][axis] += massFlow * inletVelocity[axis];
      }
    } else {
      const upwindCell = massFlow >= 0 || face.neighborCell === null ? face.ownerCell : face.neighborCell;
      const upwindVelocity = previousVelocityMps[upwindCell];
      for (let axis = 0; axis < 3; axis++) {
        convectiveResidual[face.ownerCell][axis] += massFlow * upwindVelocity[axis];
        if (face.neighborCell !== null) {
          convectiveResidual[face.neighborCell][axis] -= massFlow * upwindVelocity[axis];
        }
      }
    }
  }
  for (let cell = 0; cell < count; cell++) {
    for (let axis = 0; axis < 3; axis++) rhs[axis][cell] -= convectiveResidual[cell][axis];
  }

  let observedNonOrthogonality = 0;
  const seenBoundaryNames = new Set<string>();
  for (const face of topology.faces) {
    const owner = face.ownerCell;
    if (!Number.isInteger(owner) || owner < 0 || owner >= count ||
        !Number.isFinite(face.areaM2) || face.areaM2 <= 0 ||
        !Array.isArray(face.centerM) || !face.centerM.every(Number.isFinite) ||
        !Array.isArray(face.outwardNormal) || !face.outwardNormal.every(Number.isFinite) ||
        Math.abs(Math.hypot(...face.outwardNormal) - 1) > 1e-8) {
      throw new Error('Momentum diffusion found invalid face geometry or owner-cell index.');
    }
    if (face.neighborCell !== null) {
      const neighbor = face.neighborCell;
      if (!Number.isInteger(neighbor) || neighbor < 0 || neighbor >= count || neighbor === owner) {
        throw new Error('Momentum diffusion found an invalid interior-face neighbor.');
      }
      const delta = centers[neighbor].map((value, axis) => value - centers[owner][axis]);
      const distance = Math.hypot(...delta);
      const normalDistance = delta.reduce((sum, value, axis) => sum + value * face.outwardNormal[axis], 0);
      if (!(normalDistance > 0) || !Number.isFinite(distance + normalDistance)) {
        throw new Error('Momentum diffusion found reversed or invalid interior-face geometry.');
      }
      const nonOrthogonality = Math.sqrt(Math.max(0, distance * distance - normalDistance * normalDistance)) / normalDistance;
      observedNonOrthogonality = Math.max(observedNonOrthogonality, nonOrthogonality);
      if (nonOrthogonality > maximumNonOrthogonality) {
        throw new Error('Momentum diffusion TPFA non-orthogonality limit exceeded; a non-orthogonal correction is required.');
      }
      const conductance = mu * face.areaM2 / normalDistance;
      add(owner, owner, conductance);
      add(owner, neighbor, -conductance);
      add(neighbor, neighbor, conductance);
      add(neighbor, owner, -conductance);
    } else {
      const name = face.boundaryName;
      if (!name) throw new Error('Momentum diffusion boundary face has no physical name.');
      seenBoundaryNames.add(name);
      const wallVelocity = wall[name];
      if (wallVelocity) {
        const delta = face.centerM.map((value, axis) => value - centers[owner][axis]);
        const distance = Math.abs(delta.reduce((sum, value, axis) => sum + value * face.outwardNormal[axis], 0));
        if (!(distance > 0) || !Number.isFinite(distance)) {
          throw new Error('Momentum wall face has invalid centroid-to-face distance.');
        }
        const conductance = mu * face.areaM2 / distance;
        add(owner, owner, conductance);
        for (let axis = 0; axis < 3; axis++) rhs[axis][owner] += conductance * wallVelocity[axis];
      } else if (!zero.has(name)) {
        throw new Error('Momentum boundary "' + name + '" has no declared wall or zero-gradient condition.');
      }
    }
  }
  for (const name of [...Object.keys(wall), ...zero]) {
    if (!seenBoundaryNames.has(name)) throw new Error('Momentum boundary "' + name + '" does not exist in the mesh.');
  }

  const rowOffsets = new Int32Array(count + 1);
  const columns: number[] = [];
  const values: number[] = [];
  for (let row = 0; row < count; row++) {
    const entries = [...rows[row].entries()].sort((a, b) => a[0] - b[0]);
    if (!(rows[row].get(row)! > 0)) throw new Error('Momentum diffusion matrix has a non-positive diagonal.');
    for (const [column, value] of entries) {
      columns.push(column);
      values.push(value);
    }
    rowOffsets[row + 1] = columns.length;
  }
  const matrix: CsrMatrix3D = {
    size: count, rowOffsets,
    columnIndices: Int32Array.from(columns), values: Float64Array.from(values),
  };
  const linearSolves = [0, 1, 2].map(axis => solveCsrPcg3D(matrix, rhs[axis], pcgOptions)) as
    [PcgResult3D, PcgResult3D, PcgResult3D];
  if (linearSolves.some(solve => !solve.converged)) {
    throw new Error('Implicit momentum diffusion PCG failed to converge; velocity update was not accepted.');
  }
  const velocityMps = mesh.tetrahedra.map((_, cell) =>
    [0, 1, 2].map(axis => linearSolves[axis].solution[cell]) as [number, number, number]);
  if (velocityMps.some(velocity => !velocity.every(Number.isFinite))) {
    throw new Error('Implicit momentum diffusion produced a non-finite velocity.');
  }
  return { matrix, velocityMps, linearSolves, maximumNonOrthogonality: observedNonOrthogonality };
}

/** One-cell tetrahedron checks for exact constant preservation and implicit wall damping. */
export function validateTetraImplicitMomentumDiffusion3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const mesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0.5, y: Math.sqrt(3) / 2, z: 0 },
      { id: 4, x: 0.5, y: Math.sqrt(3) / 6, z: Math.sqrt(2 / 3) },
    ],
    tetrahedra: [{ nodeIds: [1, 2, 3, 4], volumeM3: Math.sqrt(2) / 12 }],
    boundaryFaces: [
      { nodeIds: [1, 2, 3], physicalTag: 1, physicalName: 'wall' },
      { nodeIds: [1, 2, 4], physicalTag: 1, physicalName: 'wall' },
      { nodeIds: [2, 3, 4], physicalTag: 1, physicalName: 'wall' },
      { nodeIds: [3, 1, 4], physicalTag: 1, physicalName: 'wall' },
    ],
    physicalNames: new Map([['wall', 1]]), boundaryFaceCounts: { wall: 4 },
    totalVolumeM3: Math.sqrt(2) / 12, minimumCellVolumeM3: Math.sqrt(2) / 12,
    maximumCellVolumeM3: Math.sqrt(2) / 12, connectedComponents: 1,
    minimumCellQuality: 1, metersPerNativeUnit: 1,
  };
  const topology = buildGmshFiniteVolumeTopology(mesh);
  const initial: [number, number, number][] = [[0.8, -0.4, 0.2]];
  const preserved = solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
    densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
    wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
  });
  const preservationError = Math.hypot(...preserved.velocityMps[0].map((value, axis) => value - initial[0][axis]));
  const damped = solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
    densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
    wallVelocityByBoundaryNameMps: { wall: [0, 0, 0] }, zeroGradientBoundaryNames: [],
  });
  const volume = mesh.tetrahedra[0].volumeM3;
  const transient = volume / 0.1;
  const wallConductance = 0.01 * topology.faces.reduce((sum, face) => {
    const center = [0.5, Math.sqrt(3) / 6, Math.sqrt(2 / 3) / 4];
    const distance = Math.abs(face.centerM.reduce((value, coordinate, axis) =>
      value + (coordinate - center[axis]) * face.outwardNormal[axis], 0));
    return sum + face.areaM2 / distance;
  }, 0);
  const expectedFactor = transient / (transient + wallConductance);
  const dampingError = Math.hypot(...damped.velocityMps[0].map((value, axis) =>
    value - initial[0][axis] * expectedFactor));
  const convectiveUniform = solveTetraImplicitMomentumDiffusion3D(mesh, topology, [[0.7, -0.2, 0.1]], {
    densityKgM3: 1.2, dynamicViscosityPaS: 0.01, timeStepS: 0.05,
    wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
    faceMassFlowKgPerS: [1, -1, 0, 0],
    inletVelocityByBoundaryNameMps: { wall: [0.7, -0.2, 0.1] },
  });
  const convectiveUniformError = Math.hypot(...convectiveUniform.velocityMps[0].map((value, axis) => value - [0.7, -0.2, 0.1][axis]));
  const unbalancedMassFlowRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
        faceMassFlowKgPerS: [1, 0, 0, 0],
      });
      return false;
    } catch { return true; }
  })();
  const stationaryWallLeakRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: { wall: [0, 0, 0] }, zeroGradientBoundaryNames: [],
        faceMassFlowKgPerS: [1, -1, 0, 0],
      });
      return false;
    } catch { return true; }
  })();
  const missingInletRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
        faceMassFlowKgPerS: [0, -1, 0, 0],
      });
      return false;
    } catch { return true; }
  })();
  const inconsistentMassAndVolumeFluxRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
        faceVolumeFluxM3PerS: [0, 0, 0, 0],
        faceMassFlowKgPerS: [1, -1, 0, 0],
      });
      return false;
    } catch { return true; }
  })();
  const faceFluxDivergenceGradientFinite = (() => {
    try {
      const result = solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
        faceVolumeFluxM3PerS: [0, 0, 0, 0],
      });
      return result.velocityMps.every(velocity => velocity.every(Number.isFinite));
    } catch { return false; }
  })();
  const topologyVelocityDivergenceStencilRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
        reconstructVelocityDivergenceGradientFromVelocity: true,
      });
      return false;
    } catch { return true; }
  })();
  const conflictingVelocityDivergenceModeRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
        reconstructVelocityDivergenceGradientFromVelocity: true,
        velocityDivergenceGradientPerMpsM: [[0, 0, 0]],
      });
      return false;
    } catch { return true; }
  })();
  const insufficientDivergenceStencilRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
        velocityDivergencePerS: [0],
      });
      return false;
    } catch { return true; }
  })();
  const conflictingDivergenceInputsRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
        velocityDivergencePerS: [0],
        velocityDivergenceGradientPerMpsM: [[0, 0, 0]],
      });
      return false;
    } catch { return true; }
  })();
  const pressureForced = solveTetraImplicitMomentumDiffusion3D(mesh, topology, [[0, 0, 0]], {
    densityKgM3: 1.2, dynamicViscosityPaS: 0.01, timeStepS: 0.05,
    wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
    pressureGradientPaPerM: [[12, -6, 3]],
  });
  const pressureExpected = [-0.05 / 1.2 * 12, -0.05 / 1.2 * -6, -0.05 / 1.2 * 3];
  const pressureSourceError = Math.hypot(...pressureForced.velocityMps[0].map((value, axis) => value - pressureExpected[axis]));
  // The zero-viscosity limit is a valid inviscid momentum predictor: the
  // transient and pressure-source terms remain well-defined while diffusion
  // vanishes. This also keeps the predictor consistent with the coupling API,
  // which permits non-negative dynamic viscosity.
  const inviscidLimit = solveTetraImplicitMomentumDiffusion3D(mesh, topology, [[0, 0, 0]], {
    densityKgM3: 1.2, dynamicViscosityPaS: 0, timeStepS: 0.05,
    wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
    pressureGradientPaPerM: [[12, -6, 3]],
  });
  const inviscidLimitError = Math.hypot(...inviscidLimit.velocityMps[0].map((value, axis) =>
    value - pressureExpected[axis]));
  const fixedTransientReference = solveTetraImplicitMomentumDiffusion3D(mesh, topology, [[0.8, -0.4, 0.2]], {
    densityKgM3: 1.2, dynamicViscosityPaS: 0, timeStepS: 0.05,
    transientVelocityMps: [[0, 0, 0]],
    wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
  });
  const fixedTransientReferenceError = Math.hypot(...fixedTransientReference.velocityMps[0]);
  const rejectsTransientReference = (transientVelocityMps: [number, number, number][]): boolean => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1.2, dynamicViscosityPaS: 0, timeStepS: 0.05,
        transientVelocityMps,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
      });
      return false;
    } catch { return true; }
  };
  const wrongTransientCellCountRejected = rejectsTransientReference([]);
  const nonFiniteTransientReferenceRejected = rejectsTransientReference([[0, Number.NaN, 0]]);

  const stressCorrected = solveTetraImplicitMomentumDiffusion3D(mesh, topology, [[0, 0, 0]], {
    densityKgM3: 1.2, dynamicViscosityPaS: 0.01, timeStepS: 0.05,
    wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall'],
    velocityDivergenceGradientPerMpsM: [[3, -6, 9]],
  });
  const stressCorrectionExpected = [0.05 / 1.2 * 0.01 / 3 * 3,
    0.05 / 1.2 * 0.01 / 3 * -6, 0.05 / 1.2 * 0.01 / 3 * 9];
  const stressCorrectionError = Math.hypot(...stressCorrected.velocityMps[0].map((value, axis) =>
    value - stressCorrectionExpected[axis]));
  const badOrientationRejected = (() => {
    try {
      const badTopology = {
        ...topology,
        cellFaceOrientations: [topology.cellFaceOrientations[0].map((sign, index) => index === 0 ? -sign : sign)],
      };
      solveTetraImplicitMomentumDiffusion3D(mesh, badTopology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: { wall: [0, 0, 0] }, zeroGradientBoundaryNames: [],
      });
      return false;
    } catch { return true; }
  })();
  const undeclaredBoundaryRejected = (() => {
    try {
      solveTetraImplicitMomentumDiffusion3D(mesh, topology, initial, {
        densityKgM3: 1, dynamicViscosityPaS: 0.01, timeStepS: 0.1,
        wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: [],
      });
      return false;
    } catch { return true; }
  })();
  // Two-cell bipyramid fixture: a shared-face flux must enter one cell and
  // leave its neighbor with exactly opposite residual contributions.
  const bipyramidHeight = Math.sqrt(2 / 3);
  const twoCellMesh: MetricGmshFluidMesh = {
    format: 'Gmsh 2.2 ASCII',
    nodes: [
      { id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 },
      { id: 3, x: 0.5, y: Math.sqrt(3) / 2, z: 0 },
      { id: 4, x: 0.5, y: Math.sqrt(3) / 6, z: bipyramidHeight },
      { id: 5, x: 0.5, y: Math.sqrt(3) / 6, z: -bipyramidHeight },
    ],
    tetrahedra: [
      { nodeIds: [1, 2, 3, 4], volumeM3: Math.sqrt(2) / 12 },
      { nodeIds: [1, 3, 2, 5], volumeM3: Math.sqrt(2) / 12 },
    ],
    boundaryFaces: [
      { nodeIds: [1, 2, 4], physicalTag: 1, physicalName: 'inlet' },
      { nodeIds: [1, 3, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [2, 3, 4], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [1, 2, 5], physicalTag: 2, physicalName: 'outlet' },
      { nodeIds: [1, 3, 5], physicalTag: 3, physicalName: 'wall' },
      { nodeIds: [2, 3, 5], physicalTag: 3, physicalName: 'wall' },
    ],
    physicalNames: new Map([['inlet', 1], ['outlet', 2], ['wall', 3]]),
    boundaryFaceCounts: { inlet: 1, outlet: 1, wall: 4 },
    totalVolumeM3: Math.sqrt(2) / 6,
    minimumCellVolumeM3: Math.sqrt(2) / 12,
    maximumCellVolumeM3: Math.sqrt(2) / 12,
    connectedComponents: 1,
    minimumCellQuality: 1,
    metersPerNativeUnit: 1,
  };
  const twoCellTopology = buildGmshFiniteVolumeTopology(twoCellMesh);
  const sharedFaceIndex = twoCellTopology.faces.findIndex(face => face.neighborCell !== null);
  const sharedFace = twoCellTopology.faces[sharedFaceIndex];
  const twoCellMassFlows = new Float64Array(twoCellTopology.faces.length);
  const inletFaceIndex = twoCellTopology.faces.findIndex(face => face.boundaryName === 'inlet');
  const outletFaceIndex = twoCellTopology.faces.findIndex(face => face.boundaryName === 'outlet');
  // The internal face is oriented outward from its owner. Match the inlet to
  // that owner and the outlet to its neighbor to form a balanced serial path.
  const inletIsOwner = twoCellTopology.faces[inletFaceIndex].ownerCell === sharedFace.ownerCell;
  if (!inletIsOwner || twoCellTopology.faces[outletFaceIndex].ownerCell !== sharedFace.neighborCell) {
    throw new Error('Two-cell momentum fixture did not preserve its expected inlet/internal/outlet orientation.');
  }
  twoCellMassFlows[inletFaceIndex] = -1;
  twoCellMassFlows[sharedFaceIndex] = 1;
  twoCellMassFlows[outletFaceIndex] = 1;
  const twoCellUniformVelocity: [number, number, number] = [0.7, -0.2, 0.1];
  const twoCellConvection = solveTetraImplicitMomentumDiffusion3D(
    twoCellMesh, twoCellTopology,
    [twoCellUniformVelocity, twoCellUniformVelocity],
    {
      densityKgM3: 1.2, dynamicViscosityPaS: 0.01, timeStepS: 0.05,
      wallVelocityByBoundaryNameMps: {}, zeroGradientBoundaryNames: ['wall', 'inlet', 'outlet'],
      faceMassFlowKgPerS: Array.from(twoCellMassFlows),
      inletVelocityByBoundaryNameMps: { inlet: twoCellUniformVelocity },
      maximumNonOrthogonality: 1e-10,
    },
  );
  const twoCellConvectionError = Math.max(...twoCellConvection.velocityMps.map(velocity =>
    Math.hypot(...velocity.map((value, axis) => value - twoCellUniformVelocity[axis]))));
  const checks = [
    { name: 'Zero-gradient boundaries preserve a uniform velocity field', passed: preservationError < 1e-10, value: preservationError, limit: 1e-10 },
    { name: 'Cell pressure-gradient source produces the analytical acceleration', passed: pressureSourceError < 1e-10, value: pressureSourceError, limit: 1e-10 },
    { name: 'Zero-viscosity limit retains the analytical transient pressure acceleration', passed: inviscidLimitError < 1e-10 && inviscidLimit.linearSolves.every(solve => solve.converged), value: inviscidLimitError, limit: 1e-10 },
    { name: 'Momentum corrector can hold the physical time-level velocity fixed', passed: fixedTransientReferenceError < 1e-10, value: fixedTransientReferenceError, limit: 1e-10 },
    { name: 'Transient time-level velocity requires exactly one finite vector per cell', passed: wrongTransientCellCountRejected && nonFiniteTransientReferenceRejected, value: wrongTransientCellCountRejected && nonFiniteTransientReferenceRejected ? 0 : 1, limit: 0 },
    { name: 'Constant-viscosity Newtonian stress divergence correction produces analytical acceleration', passed: stressCorrectionError < 1e-10, value: stressCorrectionError, limit: 1e-10 },
    { name: 'Conservative upwind convection preserves uniform velocity at balanced mass flux', passed: convectiveUniformError < 1e-10, value: convectiveUniformError, limit: 1e-10 },
    { name: 'Internal-face upwind flux is conservative across two tetrahedral cells', passed: twoCellConvectionError < 1e-10, value: twoCellConvectionError, limit: 1e-10 },
    { name: 'Cell mass-flow imbalance is rejected before momentum update', passed: unbalancedMassFlowRejected, value: unbalancedMassFlowRejected ? 0 : 1, limit: 0 },
    { name: 'Mass leakage through a stationary no-slip wall is rejected', passed: stationaryWallLeakRejected, value: stationaryWallLeakRejected ? 0 : 1, limit: 0 },
    { name: 'Boundary inflow without prescribed velocity is rejected', passed: missingInletRejected, value: missingInletRejected ? 0 : 1, limit: 0 },
    { name: 'Momentum mass flow must match constant-density projected volume flux', passed: inconsistentMassAndVolumeFluxRejected, value: inconsistentMassAndVolumeFluxRejected ? 0 : 1, limit: 0 },
    { name: 'Projected face-flux divergence reconstructs finite gradients at boundary cells', passed: faceFluxDivergenceGradientFinite, value: faceFluxDivergenceGradientFinite ? 0 : 1, limit: 0 },
    { name: 'Topology-derived divergence gradients reject insufficient neighbor stencils', passed: insufficientDivergenceStencilRejected, value: insufficientDivergenceStencilRejected ? 0 : 1, limit: 0 },
    { name: 'Velocity-derived divergence reconstruction rejects insufficient mesh stencils', passed: topologyVelocityDivergenceStencilRejected, value: topologyVelocityDivergenceStencilRejected ? 0 : 1, limit: 0 },
    { name: 'Velocity-derived divergence mode rejects conflicting explicit gradient input', passed: conflictingVelocityDivergenceModeRejected, value: conflictingVelocityDivergenceModeRejected ? 0 : 1, limit: 0 },
    { name: 'Conflicting supplied divergence and divergence-gradient inputs are rejected', passed: conflictingDivergenceInputsRejected, value: conflictingDivergenceInputsRejected ? 0 : 1, limit: 0 },
    { name: 'Inconsistent tetrahedral face orientation is rejected', passed: badOrientationRejected, value: badOrientationRejected ? 0 : 1, limit: 0 },
    { name: 'Unspecified momentum boundary conditions are rejected', passed: undeclaredBoundaryRejected, value: undeclaredBoundaryRejected ? 0 : 1, limit: 0 },
    { name: 'Implicit no-slip wall diffusion matches the one-cell analytical update', passed: dampingError < 1e-10, value: dampingError, limit: 1e-10 },
    { name: 'All three component linear systems converge', passed: damped.linearSolves.every(solve => solve.converged), value: Math.max(...damped.linearSolves.map(solve => solve.residualNorm)), limit: 1e-10 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
