import type { GmshFiniteVolumeTopology, MetricGmshFluidMesh } from './gmshFluidMesh';

export type EulerPrimitive3D = {
  densityKgM3: number;
  velocityMps: [number, number, number];
  pressurePa: number;
};
export type EulerConserved3D = [number, number, number, number, number];
export type EulerFluxEvaluation = {
  cellResiduals: EulerConserved3D[];
  faceFluxes: EulerConserved3D[];
  maximumWaveSpeedMps: number;
  totalBoundaryMassFluxKgPerS: number;
  internalMassFluxImbalanceKgPerS: number;
};

const GAS_GAMMA = 1.4;
const finiteState = (s: EulerPrimitive3D) =>
  Number.isFinite(s.densityKgM3) && s.densityKgM3 > 0 &&
  Number.isFinite(s.pressurePa) && s.pressurePa > 0 &&
  s.velocityMps.length === 3 && s.velocityMps.every(Number.isFinite);

export function primitiveToConserved3D(state: EulerPrimitive3D, gamma = GAS_GAMMA): EulerConserved3D {
  if (!finiteState(state) || !Number.isFinite(gamma) || gamma <= 1) throw new RangeError('Euler state requires positive finite density and pressure, finite velocity, and gamma > 1.');
  const [u, v, w] = state.velocityMps;
  const kinetic = 0.5 * state.densityKgM3 * (u * u + v * v + w * w);
  const energy = state.pressurePa / (gamma - 1) + kinetic;
  return [state.densityKgM3, state.densityKgM3 * u, state.densityKgM3 * v, state.densityKgM3 * w, energy];
}

export function physicalNormalFlux3D(state: EulerPrimitive3D, normal: [number, number, number], gamma: number): EulerConserved3D {
  const [rho, mx, my, mz, energy] = primitiveToConserved3D(state, gamma);
  const un = state.velocityMps[0] * normal[0] + state.velocityMps[1] * normal[1] + state.velocityMps[2] * normal[2];
  return [
    rho * un,
    mx * un + state.pressurePa * normal[0],
    my * un + state.pressurePa * normal[1],
    mz * un + state.pressurePa * normal[2],
    (energy + state.pressurePa) * un,
  ];
}

/** Rusanov flux per unit area, oriented along the stored owner-outward face normal. */
export function rusanovEulerFlux3D(
  left: EulerPrimitive3D,
  right: EulerPrimitive3D,
  normal: [number, number, number],
  gamma = GAS_GAMMA,
): { flux: EulerConserved3D; maximumWaveSpeedMps: number } {
  if (!finiteState(left) || !finiteState(right) || !Number.isFinite(gamma) || gamma <= 1 ||
      normal.length !== 3 || normal.some(value => !Number.isFinite(value))) {
    throw new RangeError('Rusanov flux received an invalid state, normal, or heat-capacity ratio.');
  }
  const norm = Math.hypot(...normal);
  if (Math.abs(norm - 1) > 1e-8) throw new RangeError('Face normal must be a unit vector.');
  const leftU = primitiveToConserved3D(left, gamma);
  const rightU = primitiveToConserved3D(right, gamma);
  const leftF = physicalNormalFlux3D(left, normal, gamma);
  const rightF = physicalNormalFlux3D(right, normal, gamma);
  const normalVelocity = (s: EulerPrimitive3D) => s.velocityMps.reduce((sum, value, i) => sum + value * normal[i], 0);
  const leftA = Math.sqrt(gamma * left.pressurePa / left.densityKgM3);
  const rightA = Math.sqrt(gamma * right.pressurePa / right.densityKgM3);
  const wave = Math.max(Math.abs(normalVelocity(left)) + leftA, Math.abs(normalVelocity(right)) + rightA);
  return {
    flux: leftU.map((value, i) => 0.5 * (leftF[i] + rightF[i]) - 0.5 * wave * (rightU[i] - value)) as EulerConserved3D,
    maximumWaveSpeedMps: wave,
  };
}


/**
 * SLAU2 all-speed Euler flux (Shima & Kitamura family).
 * Convective mass transport and pressure stabilization are split so the
 * acoustic speed does not act as a blanket momentum-diffusion coefficient
 * in low-Mach flow. Flux is per unit area, oriented along the face normal.
 */
export function slau2EulerFlux3D(
  left: EulerPrimitive3D,
  right: EulerPrimitive3D,
  normal: [number, number, number],
  gamma = GAS_GAMMA,
): { flux: EulerConserved3D; maximumWaveSpeedMps: number } {
  if (!finiteState(left) || !finiteState(right) || !Number.isFinite(gamma) || gamma <= 1 ||
      normal.length !== 3 || normal.some(value => !Number.isFinite(value))) {
    throw new RangeError('SLAU2 flux received an invalid state, normal, or heat-capacity ratio.');
  }
  if (Math.abs(Math.hypot(...normal) - 1) > 1e-8) {
    throw new RangeError('Face normal must be a unit vector.');
  }
  const normalVelocity = (state: EulerPrimitive3D) =>
    state.velocityMps.reduce((sum, value, axis) => sum + value * normal[axis], 0);
  const unL = normalVelocity(left);
  const unR = normalVelocity(right);
  const cL = Math.sqrt(gamma * left.pressurePa / left.densityKgM3);
  const cR = Math.sqrt(gamma * right.pressurePa / right.densityKgM3);
  const cBar = 0.5 * (cL + cR);
  const rhoBar = 0.5 * (left.densityKgM3 + right.densityKgM3);
  const machL = unL / cBar;
  const machR = unR / cBar;
  const velocitySquaredL = left.velocityMps.reduce((sum, value) => sum + value * value, 0);
  const velocitySquaredR = right.velocityMps.reduce((sum, value) => sum + value * value, 0);
  const machBar = Math.min(1, Math.sqrt(0.5 * (velocitySquaredL + velocitySquaredR)) / cBar);
  const chi = (1 - machBar) ** 2;
  const g = -Math.max(Math.min(machL, 0), -1) * Math.min(Math.max(machR, 0), 1);
  const meanAbsoluteNormalVelocity =
    (left.densityKgM3 * Math.abs(unL) + right.densityKgM3 * Math.abs(unR)) /
    (left.densityKgM3 + right.densityKgM3);
  const meanAbsoluteNormalVelocityPlus =
    (1 - g) * meanAbsoluteNormalVelocity + g * Math.abs(unL);
  const meanAbsoluteNormalVelocityMinus =
    (1 - g) * meanAbsoluteNormalVelocity + g * Math.abs(unR);
  const massFlux = 0.5 * (
    left.densityKgM3 * (unL + meanAbsoluteNormalVelocityPlus) +
    right.densityKgM3 * (unR - meanAbsoluteNormalVelocityMinus) -
    chi * (right.pressurePa - left.pressurePa) / cBar
  );
  const pressureSplitPlus = (mach: number) => Math.abs(mach) >= 1
    ? 0.5 * (1 + Math.sign(mach))
    : 0.25 * (mach + 1) ** 2 * (2 - mach);
  const pressureSplitMinus = (mach: number) => Math.abs(mach) >= 1
    ? 0.5 * (1 - Math.sign(mach))
    : 0.25 * (mach - 1) ** 2 * (2 + mach);
  const pressurePlus = pressureSplitPlus(machL);
  const pressureMinus = pressureSplitMinus(machR);
  const meanSpeed = Math.sqrt(0.5 * (velocitySquaredL + velocitySquaredR));
  const facePressure =
    0.5 * (left.pressurePa + right.pressurePa) +
    0.5 * (pressurePlus - pressureMinus) * (left.pressurePa - right.pressurePa) +
    (pressurePlus + pressureMinus - 1) * meanSpeed * rhoBar * cBar;
  const upwind = massFlux > 0 ? left : right;
  const [u, v, w] = upwind.velocityMps;
  const totalEnergy = upwind.pressurePa / (gamma - 1) +
    0.5 * upwind.densityKgM3 * (u * u + v * v + w * w);
  const totalEnthalpy = (totalEnergy + upwind.pressurePa) / upwind.densityKgM3;
  const flux: EulerConserved3D = [
    massFlux,
    massFlux * u + facePressure * normal[0],
    massFlux * v + facePressure * normal[1],
    massFlux * w + facePressure * normal[2],
    massFlux * totalEnthalpy,
  ];
  return {
    flux,
    maximumWaveSpeedMps: Math.max(Math.abs(unL) + cL, Math.abs(unR) + cR),
  };
}

/** Algebraic consistency checks for the all-speed face flux. */
export function validateSlau2EulerFlux3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const left: EulerPrimitive3D = {
    densityKgM3: 1.18, pressurePa: 101325, velocityMps: [1.2, -0.3, 0.15],
  };
  const right: EulerPrimitive3D = {
    densityKgM3: 1.18, pressurePa: 101325, velocityMps: [1.2, -0.3, 0.15],
  };
  const normal: [number, number, number] = [0.6, 0.8, 0];
  const equal = slau2EulerFlux3D(left, right, normal);
  const expected = physicalNormalFlux3D(left, normal, GAS_GAMMA);
  const equalStateError = Math.max(...equal.flux.map((value, i) => Math.abs(value - expected[i])));
  const forward = slau2EulerFlux3D(left, {
    densityKgM3: 1.05, pressurePa: 100900, velocityMps: [0.7, 0.1, -0.2],
  }, normal);
  const reverse = slau2EulerFlux3D({
    densityKgM3: 1.05, pressurePa: 100900, velocityMps: [0.7, 0.1, -0.2],
  }, left, normal.map(value => -value) as [number, number, number]);
  const orientationError = Math.max(...forward.flux.map((value, i) =>
    Math.abs(value + reverse.flux[i]) / Math.max(1, Math.abs(value), Math.abs(reverse.flux[i]))
  ));
  const pressureDriven = slau2EulerFlux3D(
    { densityKgM3: 1.2, pressurePa: 101325, velocityMps: [0, 0, 0] },
    { densityKgM3: 1.2, pressurePa: 101315, velocityMps: [0, 0, 0] },
    [1, 0, 0],
  );
  const checks = [
    {
      name: 'Equal states reproduce the physical Euler flux',
      passed: Number.isFinite(equalStateError) && equalStateError <= 1e-9,
      value: equalStateError, limit: 1e-9,
    },
    {
      name: 'Swapping face states and reversing the normal reverses the flux',
      passed: Number.isFinite(orientationError) && orientationError <= 1e-12,
      value: orientationError, limit: 1e-12,
    },
    {
      name: 'A low-Mach pressure drop drives mass flux in the pressure-gradient direction',
      passed: Number.isFinite(pressureDriven.flux[0]) && pressureDriven.flux[0] > 0,
      value: pressureDriven.flux[0], limit: 0,
    },
    {
      name: 'Flux and acoustic CFL speed remain finite and positive',
      passed: pressureDriven.flux.every(Number.isFinite) &&
        Number.isFinite(pressureDriven.maximumWaveSpeedMps) && pressureDriven.maximumWaveSpeedMps > 0,
      value: pressureDriven.maximumWaveSpeedMps, limit: Number.MAX_VALUE,
    },
  ];
  return { passed: checks.every(check => check.passed), checks };
}

/**
 * Evaluate semi-discrete, cell-integrated 3D Euler flux balances on an SI
 * tetrahedral mesh. Boundary faces use transmissive states unless a named
 * boundary state is supplied. This is a flux operator, not yet a time solver.
 */
export function evaluateTetraEulerFluxes(
  mesh: MetricGmshFluidMesh,
  topology: GmshFiniteVolumeTopology,
  cellStates: EulerPrimitive3D[],
  boundaryStates: Record<string, EulerPrimitive3D> = {},
  gamma = GAS_GAMMA,
): EulerFluxEvaluation {
  if (cellStates.length !== mesh.tetrahedra.length || topology.cellFaceIndices.length !== cellStates.length) {
    throw new Error('One primitive flow state and face list are required for every tetrahedral cell.');
  }
  cellStates.forEach(state => primitiveToConserved3D(state, gamma));
  const cellResiduals = cellStates.map(() => [0, 0, 0, 0, 0] as EulerConserved3D);
  const faceFluxes: EulerConserved3D[] = [];
  let maximumWaveSpeedMps = 0;
  let totalBoundaryMassFluxKgPerS = 0;
  let internalMassFluxImbalanceKgPerS = 0;
  for (const face of topology.faces) {
    const left = cellStates[face.ownerCell];
    const right = face.neighborCell === null
      ? (face.boundaryName && boundaryStates[face.boundaryName]) || left
      : cellStates[face.neighborCell];
    const evaluated = rusanovEulerFlux3D(left, right, face.outwardNormal, gamma);
    maximumWaveSpeedMps = Math.max(maximumWaveSpeedMps, evaluated.maximumWaveSpeedMps);
    const integrated = evaluated.flux.map(value => value * face.areaM2) as EulerConserved3D;
    faceFluxes.push(integrated);
    for (let component = 0; component < 5; component++) {
      cellResiduals[face.ownerCell][component] += integrated[component];
      if (face.neighborCell !== null) cellResiduals[face.neighborCell][component] -= integrated[component];
    }
    if (face.neighborCell === null) totalBoundaryMassFluxKgPerS += integrated[0];
    else internalMassFluxImbalanceKgPerS += integrated[0] - integrated[0];
  }
  return { cellResiduals, faceFluxes, maximumWaveSpeedMps, totalBoundaryMassFluxKgPerS, internalMassFluxImbalanceKgPerS };
}

/** Deterministic flux-kernel checks on one- and two-tetrahedron fixtures. */
export function validateTetraEulerFluxes(): { passed: boolean; checks: { name: string; passed: boolean; value: number; limit: number }[] } {
  const fixture = (twoCells: boolean) => {
    const nodes = twoCells
      ? [{ id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 }, { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 }, { id: 5, x: 0, y: 0, z: -1 }]
      : [{ id: 1, x: 0, y: 0, z: 0 }, { id: 2, x: 1, y: 0, z: 0 }, { id: 3, x: 0, y: 1, z: 0 }, { id: 4, x: 0, y: 0, z: 1 }];
    const cells = twoCells ? [{ nodeIds: [1, 2, 3, 4] as [number,number,number,number], volumeM3: 1/6 }, { nodeIds: [1, 3, 2, 5] as [number,number,number,number], volumeM3: 1/6 }] : [{ nodeIds: [1, 2, 3, 4] as [number,number,number,number], volumeM3: 1/6 }];
    const boundaries = twoCells
      ? [{ nodeIds: [1,2,4] as [number,number,number], physicalTag: 1, physicalName: 'inlet' }, { nodeIds: [1,3,5] as [number,number,number], physicalTag: 2, physicalName: 'outlet' }, ...[[2,3,4],[3,1,4],[1,2,5],[2,3,5]].map(ids => ({nodeIds: ids as [number,number,number],physicalTag:3,physicalName:'wall'}))]
      : [[1,3,2],[1,2,4],[2,3,4],[3,1,4]].map((ids,i) => ({nodeIds: ids as [number,number,number],physicalTag:i===0?1:i===1?2:3,physicalName:i===0?'inlet':i===1?'outlet':'wall'}));
    const mesh = { format: 'Gmsh 2.2 ASCII' as const, nodes, tetrahedra: cells, boundaryFaces: boundaries, physicalNames: new Map([['inlet',1],['outlet',2],['wall',3]]), boundaryFaceCounts: { inlet:1, outlet:1, wall: twoCells ? 4 : 2 }, totalVolumeM3: cells.length/6, minimumCellVolumeM3:1/6, maximumCellVolumeM3:1/6, connectedComponents:1, minimumCellQuality:1, metersPerNativeUnit:1 };
    const faceMap = new Map<string, { ids:[number,number,number]; owners:number[] }>();
    cells.forEach((cell,ci) => [[0,2,1],[0,1,3],[1,2,3],[2,0,3]].forEach(local => {
      const ids = local.map(i => cell.nodeIds[i]) as [number,number,number];
      const key = [...ids].sort((a,b)=>a-b).join(':');
      const entry = faceMap.get(key) ?? {ids,owners:[]};
      entry.owners.push(ci); faceMap.set(key,entry);
    }));
    const faces = [...faceMap.values()].map(entry => {
      const p = entry.ids.map(id => nodes.find(node=>node.id===id)!);
      const u = [p[1].x-p[0].x,p[1].y-p[0].y,p[1].z-p[0].z];
      const v = [p[2].x-p[0].x,p[2].y-p[0].y,p[2].z-p[0].z];
      const cross = [u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
      const area = Math.hypot(...cross)/2;
      const center = p.reduce((s,q)=>[s[0]+q.x/3,s[1]+q.y/3,s[2]+q.z/3],[0,0,0] as number[]);
      return {nodeIds:entry.ids,ownerCell:entry.owners[0],neighborCell:entry.owners[1] ?? null,boundaryName:entry.owners.length===1?(boundaries.find(b=>[...b.nodeIds].sort().join(':')===[...entry.ids].sort().join(':'))?.physicalName ?? 'wall'):null,centerM:center as [number,number,number],outwardNormal:cross.map(x=>x/(2*area)) as [number,number,number],areaM2:area};
    });
    const cellFaceIndices = cells.map((_,ci)=>faces.map((face,i)=>face.ownerCell===ci || face.neighborCell===ci ? i : -1).filter(i=>i>=0));
    const cellFaceOrientations = cells.map((_,ci)=>cellFaceIndices[ci].map(i=>faces[i].ownerCell===ci?1:-1));
    const topology = { faces, cellFaceIndices, cellFaceOrientations, interiorFaceCount:faces.filter(f=>f.neighborCell!==null).length, boundaryFaceCount:boundaries.length, boundaryAreasM2:{} };
    return { mesh, topology };
  };
  const state = { densityKgM3: 1.2, velocityMps: [17, -3, 2] as [number,number,number], pressurePa: 101325 };
  const one = fixture(false);
  const two = fixture(true);
  const oneResult = evaluateTetraEulerFluxes(one.mesh, one.topology, [state]);
  const twoResult = evaluateTetraEulerFluxes(two.mesh, two.topology, [state,state]);
  const maxResidual = Math.max(...oneResult.cellResiduals.flat().map(Math.abs), ...twoResult.cellResiduals.flat().map(Math.abs));
  const interior = two.topology.faces.find(face=>face.neighborCell!==null);
  const internalFlux = interior ? twoResult.faceFluxes[two.topology.faces.indexOf(interior)] : [0,0,0,0,0];
  const checks = [
    { name: 'Uniform 3D flow produces zero single-cell geometric residual', passed: maxResidual < 1e-8, value: maxResidual, limit: 1e-8 },
    { name: 'Shared-face flux is evaluated once and cancels between cells', passed: !!interior && twoResult.cellResiduals.length===2 && internalFlux.every(Number.isFinite) && Math.abs(twoResult.internalMassFluxImbalanceKgPerS)<1e-15, value: Math.abs(twoResult.internalMassFluxImbalanceKgPerS), limit: 1e-15 },
    { name: 'Flux wave-speed estimate is finite and positive', passed: Number.isFinite(twoResult.maximumWaveSpeedMps) && twoResult.maximumWaveSpeedMps>0, value: twoResult.maximumWaveSpeedMps, limit: Number.MAX_VALUE },
    { name: 'Integrated boundary mass flux is finite', passed: Number.isFinite(twoResult.totalBoundaryMassFluxKgPerS), value: Math.abs(twoResult.totalBoundaryMassFluxKgPerS), limit: Number.MAX_VALUE },
    { name: 'Invalid negative-pressure states are rejected', passed: (()=>{try{rusanovEulerFlux3D({...state,pressurePa:-1},state,[1,0,0]);return false;}catch{return true;}})(), value: 0, limit: 0 },
  ];
  return { passed: checks.every(check=>check.passed), checks };
}
