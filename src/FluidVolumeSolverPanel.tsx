import { useEffect, useRef, useState } from 'react';
import { invoke } from '@tauri-apps/api/core';
import {
  parseGmsh22FluidMesh,
  validateGmshFluidMesh,
  convertGmshFluidMeshToMeters,
  buildGmshFiniteVolumeTopology,
  type GmshFluidMesh,
  type MetricGmshFluidMesh,
  type GmshFiniteVolumeTopology,
} from './physics/gmshFluidMesh';
import { initializeTetraAir, validateTetraAirInitialization } from './physics/initialAir';
import { solveTransientTetraEuler, validateTransientTetraEuler, type TransientTetraEulerCheckpoint, type TransientTetraEulerResult } from './physics/transientTetraEuler';
import { isValidDuctSolverCheckpoint, readDuctSolverCheckpoint, saveDuctSolverCheckpoint, type StoredDuctSolverCheckpoint } from './ductBenchmarkRecovery';
import { validateNewtonianViscousFlux3D, validateTetraGradientReconstruction3D, validateTetraCellGradientStencils3D, validateTetraWallGradientStencils3D, validateTetraGradientLimiter3D, validateViscousGradientSmoothExtrema3D, validateTetraViscousFaceAssembly3D, validateViscousTimeStepLimit3D } from './physics/tetraNavierStokes';
import { validatePlanarCouetteBenchmark, validatePlanarPoiseuilleBenchmark, type CouetteBenchmarkResult, type PoiseuilleBenchmarkResult } from './physics/laminarBenchmarks';
import { validateRectangularDuctPressureDropReference } from './physics/threeDimensionalBenchmarks';
import { validateTetraCouetteWallShear3D } from './physics/wallShearBenchmarks3D';
import { validateTetraPressurePoisson3D } from './physics/tetraPressurePoisson3D';
import { validateTetraPressureCorrection3D } from './physics/tetraPressureCorrection3D';
import { validateTetraCellVelocityReconstruction3D } from './physics/tetraVelocityReconstruction3D';
import { validateTetraImplicitMomentumDiffusion3D } from './physics/tetraMomentumDiffusion3D';
import { validateTetraCellScalarGradient3D } from './physics/tetraScalarGradient3D';
import { validateTetraPressureVelocityCoupling3D } from './physics/tetraPressureVelocityCoupling3D';
import { validateTetraRectangularDuctPressureDrop3D, type DuctBenchmarkProgress } from './physics/rectangularDuctSolverBenchmark3D';
import { validateSuddenExpansionGeometry3D, type SuddenExpansionProgress, type SuddenExpansionSolverBenchmarkResult } from './physics/suddenExpansionGeometry3D';

type LengthUnit = 'm' | 'cm' | 'mm' | 'in';
const scaleForUnit: Record<LengthUnit, number> = { m: 1, cm: 0.01, mm: 0.001, in: 0.0254 };
const format = (value: number, digits = 5) => value.toLocaleString(undefined, { maximumFractionDigits: digits });
type FlowInletSelection = { center: { x: number; y: number; z: number }; inwardNormal: { x: number; y: number; z: number }; radius: number; boundary?: { x: number; y: number; z: number }[]; sourceCenter?: { x: number; y: number; z: number }; sourceInwardNormal?: { x: number; y: number; z: number }; sourceRadius?: number; sourceBoundary?: { x: number; y: number; z: number }[] };
type ModelUnits = 'in' | 'mm' | 'cm' | 'm' | 'unknown';
type InletBoundaryMatch = { matched: boolean; message: string; offsetM: number; normalAlignment: number; faceCount: number };
function compareSelectedBoundary(mesh: MetricGmshFluidMesh, inlet: FlowInletSelection, modelUnits: ModelUnits, boundaryName: 'inlet'|'outlet'): InletBoundaryMatch {
  if (modelUnits === 'unknown') return { matched: false, message: 'Confirm the imported model units before matching the selected viewport face to the solver mesh.', offsetM: Number.POSITIVE_INFINITY, normalAlignment: 0, faceCount: 0 };
  const metersPerModelUnit: Record<Exclude<ModelUnits, 'unknown'>, number> = { in: 0.0254, mm: 0.001, cm: 0.01, m: 1 };
  const scale = metersPerModelUnit[modelUnits];
  const sourceCenter = inlet.sourceCenter ?? inlet.center;
  const sourceInwardNormal = inlet.sourceInwardNormal ?? inlet.inwardNormal;
  const sourceRadius = inlet.sourceRadius ?? inlet.radius;
  const selectedCenter = [sourceCenter.x * scale, sourceCenter.y * scale, sourceCenter.z * scale];
  const selectedInward = [sourceInwardNormal.x, sourceInwardNormal.y, sourceInwardNormal.z];
  const inwardLength = Math.hypot(...selectedInward);
  if (!Number.isFinite(inwardLength) || inwardLength < 1e-10 || !Number.isFinite(sourceRadius) || sourceRadius <= 0) {
    return { matched: false, message: 'The selected viewport inlet has invalid geometry; select the inlet face again.', offsetM: Number.POSITIVE_INFINITY, normalAlignment: 0, faceCount: 0 };
  }
  for (let axis = 0; axis < 3; axis++) selectedInward[axis] /= inwardLength;
  const expectedOutward = selectedInward.map(value => -value);
  const nodeById = new Map(mesh.nodes.map(node => [node.id, node]));
  const inletFaces = mesh.boundaryFaces.filter(face => face.physicalName.toLowerCase() === boundaryName);
  if (!inletFaces.length) return { matched: false, message: 'The Gmsh mesh has no boundary faces named "' + boundaryName + '".', offsetM: Number.POSITIVE_INFINITY, normalAlignment: 0, faceCount: 0 };
  const centroid = [0, 0, 0];
  const normalSum = [0, 0, 0];
  let totalArea = 0;
  for (const face of inletFaces) {
    const a = nodeById.get(face.nodeIds[0]), b = nodeById.get(face.nodeIds[1]), c = nodeById.get(face.nodeIds[2]);
    if (!a || !b || !c) continue;
    const ab = [b.x - a.x, b.y - a.y, b.z - a.z], ac = [c.x - a.x, c.y - a.y, c.z - a.z];
    let normal = [ab[1] * ac[2] - ab[2] * ac[1], ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
    const twiceArea = Math.hypot(...normal);
    if (!Number.isFinite(twiceArea) || twiceArea < 1e-18) continue;
    const area = twiceArea * 0.5;
    normal = normal.map(value => value / twiceArea);
    if (normal.reduce((sum, value, axis) => sum + value * expectedOutward[axis], 0) < 0) normal = normal.map(value => -value);
    for (let axis = 0; axis < 3; axis++) {
      centroid[axis] += ((a.x + b.x + c.x) / 3) * area;
      normalSum[axis] += normal[axis] * area;
    }
    totalArea += area;
  }
  if (totalArea <= 0) return { matched: false, message: 'The Gmsh ' + boundaryName + ' group contains no usable triangular boundary area.', offsetM: Number.POSITIVE_INFINITY, normalAlignment: 0, faceCount: inletFaces.length };
  for (let axis = 0; axis < 3; axis++) centroid[axis] /= totalArea;
  const normalLength = Math.hypot(...normalSum);
  const normalAlignment = normalLength > 1e-12 ? normalSum.reduce((sum, value, axis) => sum + value / normalLength * expectedOutward[axis], 0) : 0;
  const offsetM = Math.hypot(centroid[0] - selectedCenter[0], centroid[1] - selectedCenter[1], centroid[2] - selectedCenter[2]);
  const bounds = mesh.nodes.reduce((acc, node) => ({
    min: [Math.min(acc.min[0], node.x), Math.min(acc.min[1], node.y), Math.min(acc.min[2], node.z)],
    max: [Math.max(acc.max[0], node.x), Math.max(acc.max[1], node.y), Math.max(acc.max[2], node.z)],
  }), { min: [Infinity, Infinity, Infinity], max: [-Infinity, -Infinity, -Infinity] });
  const diagonal = Math.hypot(bounds.max[0] - bounds.min[0], bounds.max[1] - bounds.min[1], bounds.max[2] - bounds.min[2]);
  const toleranceM = Math.max(sourceRadius * scale * 0.35, diagonal * 1e-5, 1e-6);
  const matched = offsetM <= toleranceM && normalAlignment >= 0.85;
  const message = matched
    ? 'Viewport face matches the Gmsh ' + boundaryName + ' boundary (center offset ' + (offsetM * 1000).toFixed(3) + ' mm; normal alignment ' + normalAlignment.toFixed(3) + ').'
    : 'Viewport face does not match the Gmsh ' + boundaryName + ' boundary (center offset ' + (offsetM * 1000).toFixed(3) + ' mm; allowed ' + (toleranceM * 1000).toFixed(3) + ' mm; normal alignment ' + normalAlignment.toFixed(3) + '). Check model/mesh units and boundary tagging.';
  return { matched, message, offsetM, normalAlignment, faceCount: inletFaces.length };
}

const DUCT_BENCHMARK_STORAGE_KEY = 'pop.duct-benchmark.last-run.v1';
const DUCT_WORKER_BUILD_ID = 'f35d66a0-sample-preserving-resume-v2';
type StoredDuctBenchmarkRun = {
  status: 'running' | 'completed' | 'failed' | 'cancelled' | 'interrupted';
  buildId: string;
  startedAt: string;
  updatedAt: string;
  progress: DuctBenchmarkProgress | null;
  result?: ReturnType<typeof validateTetraRectangularDuctPressureDrop3D>;
  error?: string;
};
function isFiniteNumber(value: unknown): value is number {
  return typeof value === 'number' && Number.isFinite(value);
}
function isStoredDuctBenchmarkResult(value: unknown): value is NonNullable<StoredDuctBenchmarkRun['result']> {
  if (!value || typeof value !== 'object') return false;
  const result = value as NonNullable<StoredDuctBenchmarkRun['result']>;
  if (typeof result.passed !== 'boolean' || !Array.isArray(result.meshRuns) ||
      result.meshRuns.length !== 3 || !Array.isArray(result.timeStepRuns) ||
      result.timeStepRuns.length !== 4 || !Array.isArray(result.checks) ||
      result.checks.length === 0) return false;
  const meshNumbers = [
    'cellsPerAxis', 'tetrahedra', 'timeS', 'steps', 'connectedComponents',
    'minimumCellQuality', 'computedPressureDropPa', 'referencePressureDropPa',
    'velocityProfileRelativeL2Error', 'viscousGradientRelativeL2Error',
    'analyticalStencilGradientRelativeL2Error', 'volumetricFlowM3PerS',
    'timeAveragedVolumetricFlowM3PerS', 'interiorBulkFlowM3PerS',
    'interiorToFinalOutletFlowRatio', 'centroidSampledReferenceFlowM3PerS',
    'interiorToSampledReferenceFlowRatio', 'expectedVolumetricFlowM3PerS',
    'flowRateRelativeError', 'finalToMeanFlowRatio', 'wallShearPa',
    'referenceMeanWallShearPa', 'pressureDropRelativeError',
    'wallShearRelativeError', 'massBalanceRelativeError',
  ] as const;
  const timeStepNumbers = [
    'cfl', 'steps', 'pressureDropPa', 'wallShearPa',
    'volumetricFlowM3PerS', 'combinedRelativeDifference',
    'stateRelativeDifference', 'transientStateChange',
  ] as const;
  if (!result.meshRuns.every(run => run && typeof run === 'object' &&
      meshNumbers.every(key => isFiniteNumber(run[key])) &&
      Array.isArray(run.sampledOutletFlowM3PerS) &&
      run.sampledOutletFlowM3PerS.length === 4 &&
      run.sampledOutletFlowM3PerS.every(sample =>
        sample && isFiniteNumber(sample.timeMs) && isFiniteNumber(sample.flowM3PerS)))) return false;
  if (!result.timeStepRuns.every(run => run && typeof run === 'object' &&
      timeStepNumbers.every(key => isFiniteNumber(run[key])))) return false;
  if (!result.checks.every(check => check && typeof check.name === 'string' &&
      typeof check.passed === 'boolean' && isFiniteNumber(check.value) &&
      isFiniteNumber(check.limit))) return false;
  return result.passed === result.checks.every(check => check.passed);
}
function readStoredDuctBenchmarkRun(): StoredDuctBenchmarkRun | null {
  try {
    const raw = window.localStorage.getItem(DUCT_BENCHMARK_STORAGE_KEY);
    if (!raw) return null;
    const saved = JSON.parse(raw) as StoredDuctBenchmarkRun;
    if (!saved ||
        !['running', 'completed', 'failed', 'cancelled', 'interrupted'].includes(saved.status) ||
        typeof saved.buildId !== 'string' || saved.buildId.length === 0 ||
        typeof saved.startedAt !== 'string' || typeof saved.updatedAt !== 'string' ||
        (saved.progress !== null && saved.progress !== undefined &&
          (typeof saved.progress.phase !== 'string' ||
            !Number.isFinite(saved.progress.steps) || saved.progress.steps < 0 ||
            !Number.isFinite(saved.progress.timeS) || saved.progress.timeS < 0 ||
            !Number.isFinite(saved.progress.finalTimeS) || saved.progress.finalTimeS <= 0 ||
            !Number.isFinite(saved.progress.maximumSteps) || saved.progress.maximumSteps < 1))) return null;
    // Keep recovery records across app and worker upgrades. A build mismatch
    // is provenance for diagnosis, not a reason to discard the saved evidence.
    if (saved.status === 'completed') {
      if (!isStoredDuctBenchmarkResult(saved.result)) {
        return {
          ...saved,
          status: 'failed',
          result: undefined,
          error: 'The saved completed benchmark record was incomplete or malformed and could not be safely restored.',
        };
      }
    }
    return saved.status === 'running' ? { ...saved, status: 'interrupted' } : saved;
  } catch {
    return null;
  }
}
function saveStoredDuctBenchmarkRun(run: StoredDuctBenchmarkRun): boolean {
  try {
    window.localStorage.setItem(DUCT_BENCHMARK_STORAGE_KEY, JSON.stringify(run));
    return true;
  } catch {
    // The benchmark must continue, but the caller should make the loss of
    // reload recovery visible instead of silently implying it was saved.
    return false;
  }
}

export default function FluidVolumeSolverPanel({ ambientPressureKPa, flowInlet = null, flowOutlet = null, modelUnits = 'unknown', sourceStepFile = null }: { ambientPressureKPa: number; flowInlet?: FlowInletSelection | null; flowOutlet?: FlowInletSelection | null; modelUnits?: ModelUnits; sourceStepFile?: File | null }) {
  const fileRef = useRef<HTMLInputElement>(null);
  const ductWorkerRef = useRef<Worker | null>(null);
  const activeDuctRunRef = useRef<StoredDuctBenchmarkRun | null>(null);
  const ductRunStartingRef = useRef(false);
  const ductRunGenerationRef = useRef(0);
  const expansionWorkerRef = useRef<Worker | null>(null);
  useEffect(() => {
    // pagehide is the last reliable lifecycle signal for a normal reload or
    // navigation. Persist the interrupted state before the document is torn
    // down; the next mount can then select the matching IndexedDB checkpoint.
    const interruptBeforePageHide = (event: PageTransitionEvent) => {
      if (event.persisted) return; // Keep a bfcache-preserved page and worker intact.
      const activeRun = activeDuctRunRef.current;
      if (!ductWorkerRef.current || !activeRun) return;
      ductWorkerRef.current.terminate();
      ductWorkerRef.current = null;
      activeDuctRunRef.current = null;
      saveStoredDuctBenchmarkRun({
        ...activeRun,
        status: 'interrupted',
        updatedAt: new Date().toISOString(),
        error: 'Page unloaded while the benchmark worker was running.',
      });
    };
    window.addEventListener('pagehide', interruptBeforePageHide);
    return () => {
      window.removeEventListener('pagehide', interruptBeforePageHide);
      // If this panel is conditionally removed while its worker is running,
      // preserve the last checkpoint and stop the orphaned worker explicitly.
      const activeRun = activeDuctRunRef.current;
      if (ductWorkerRef.current && activeRun) {
        ductWorkerRef.current.terminate();
        ductWorkerRef.current = null;
        saveStoredDuctBenchmarkRun({
          ...activeRun,
          status: 'interrupted',
          updatedAt: new Date().toISOString(),
          error: 'Benchmark panel unmounted while the worker was running.',
        });
      }
      activeDuctRunRef.current = null;
      ductRunStartingRef.current = false;
      ductRunGenerationRef.current += 1;
    };
  }, []);
  const [fileName, setFileName] = useState('');
  const [sidecarBusy, setSidecarBusy] = useState(false);
  const [sidecarStatus, setSidecarStatus] = useState('');
  const [nativeMesh, setNativeMesh] = useState<GmshFluidMesh | null>(null);
  const [metricMesh, setMetricMesh] = useState<MetricGmshFluidMesh | null>(null);
  const [topology, setTopology] = useState<GmshFiniteVolumeTopology | null>(null);
  const [inletBoundaryMatch, setInletBoundaryMatch] = useState<InletBoundaryMatch | null>(null); const [outletBoundaryMatch, setOutletBoundaryMatch] = useState<InletBoundaryMatch | null>(null);
  useEffect(() => {
    if (!metricMesh || !flowInlet) { setInletBoundaryMatch(null); return; }
    setInletBoundaryMatch(compareSelectedBoundary(metricMesh, flowInlet, modelUnits, 'inlet'));
  }, [metricMesh, flowInlet, modelUnits]);
  useEffect(() => { if (!metricMesh || !flowOutlet) { setOutletBoundaryMatch(null); return; } setOutletBoundaryMatch(compareSelectedBoundary(metricMesh, flowOutlet, modelUnits, 'outlet')); }, [metricMesh, flowOutlet, modelUnits]);
  const [unit, setUnit] = useState<LengthUnit>('mm');
  const [initialPressureKPa, setInitialPressureKPa] = useState(ambientPressureKPa);
  const [temperatureK, setTemperatureK] = useState(293.15);
  const [inletPressureKPa, setInletPressureKPa] = useState(Math.max(ambientPressureKPa * 1.5, ambientPressureKPa + 1));
  const [durationMs, setDurationMs] = useState(0.01);
  const [enableLaminarTransport, setEnableLaminarTransport] = useState(false);
  const [error, setError] = useState('');
  const [result, setResult] = useState<TransientTetraEulerResult | null>(null);
  const [airMassKg, setAirMassKg] = useState<number | null>(null);
  const [initializationChecks, setInitializationChecks] = useState<boolean | null>(null);
  const [solverValidation, setSolverValidation] = useState<ReturnType<typeof validateTransientTetraEuler> | null>(null);
  const [viscousValidation, setViscousValidation] = useState<{ passed: boolean; checks: { name: string; passed: boolean; value: number; limit: number }[] } | null>(null);
  const [couetteValidation, setCouetteValidation] = useState<CouetteBenchmarkResult | null>(null);
  const [poiseuilleValidation, setPoiseuilleValidation] = useState<PoiseuilleBenchmarkResult | null>(null);
  const [ductReferenceValidation, setDuctReferenceValidation] = useState<ReturnType<typeof validateRectangularDuctPressureDropReference> | null>(null);
  const [wallShear3DValidation, setWallShear3DValidation] = useState<ReturnType<typeof validateTetraCouetteWallShear3D> | null>(null);
  const [ductSolver3DValidation, setDuctSolver3DValidation] = useState<ReturnType<typeof validateTetraRectangularDuctPressureDrop3D> | null>(() => {
    const saved = readStoredDuctBenchmarkRun();
    return saved?.status === 'completed' ? saved.result ?? null : null;
  });
  const [recoveredDuctRun, setRecoveredDuctRun] = useState<StoredDuctBenchmarkRun | null>(() => {
    const saved = readStoredDuctBenchmarkRun();
    return saved?.status === 'interrupted' || saved?.status === 'failed' || saved?.status === 'cancelled' ? saved : null;
  });
  const [ductBenchmarkProgress, setDuctBenchmarkProgress] = useState<DuctBenchmarkProgress | null>(null);
  const [ductBenchmarkRunning, setDuctBenchmarkRunning] = useState(false);
  const [recoveryStorageWarning, setRecoveryStorageWarning] = useState(false);
  const [suddenExpansionGeometry, setSuddenExpansionGeometry] = useState<ReturnType<typeof validateSuddenExpansionGeometry3D> | null>(null);
  const [suddenExpansionResult, setSuddenExpansionResult] = useState<SuddenExpansionSolverBenchmarkResult | null>(null);
  const [suddenExpansionProgress, setSuddenExpansionProgress] = useState<SuddenExpansionProgress | null>(null);
  const [suddenExpansionRunning, setSuddenExpansionRunning] = useState(false);
  useEffect(() => {
    if (!ductBenchmarkRunning) return;
    const warnBeforeLeaving = (event: BeforeUnloadEvent) => {
      event.preventDefault();
      event.returnValue = '';
    };
    window.addEventListener('beforeunload', warnBeforeLeaving);
    return () => window.removeEventListener('beforeunload', warnBeforeLeaving);
  }, [ductBenchmarkRunning]);


  const runSolverValidation = () => {
    try {
      // Keep each regression stage identifiable: a thrown fixture error must
      // name the validator that failed instead of collapsing the entire suite
      // into an opaque 0/1 result.
      const runStage = <T,>(name: string, validate: () => T): T => {
        try { return validate(); }
        catch (cause) {
          const detail = cause instanceof Error ? cause.message : String(cause);
          throw new Error(name + ': ' + detail);
        }
      };
      const transientChecks = runStage('Transient tetrahedral Euler', validateTransientTetraEuler);
      const pressureChecks = runStage('Tetrahedral pressure Poisson', validateTetraPressurePoisson3D);
      const projectionChecks = runStage('Tetrahedral pressure correction', validateTetraPressureCorrection3D);
      const velocityReconstructionChecks = runStage('Tetrahedral velocity reconstruction', validateTetraCellVelocityReconstruction3D);
      const momentumDiffusionChecks = runStage('Tetrahedral momentum diffusion', validateTetraImplicitMomentumDiffusion3D);
      const scalarGradientChecks = runStage('Tetrahedral scalar-gradient reconstruction', validateTetraCellScalarGradient3D);
      const pressureVelocityCouplingChecks = runStage('Tetrahedral pressure/velocity coupling', validateTetraPressureVelocityCoupling3D);
      const checks = {
        passed: transientChecks.passed && pressureChecks.passed && projectionChecks.passed && velocityReconstructionChecks.passed && momentumDiffusionChecks.passed && scalarGradientChecks.passed && pressureVelocityCouplingChecks.passed,
        checks: [...transientChecks.checks, ...pressureChecks.checks, ...projectionChecks.checks, ...velocityReconstructionChecks.checks, ...momentumDiffusionChecks.checks, ...scalarGradientChecks.checks, ...pressureVelocityCouplingChecks.checks],
      };
      setSolverValidation(checks);
      setError(checks.passed ? '' : 'One or more 3D solver regression checks failed.');
    } catch (cause) {
      setSolverValidation({ passed: false, checks: [{ name: cause instanceof Error ? cause.message : 'Solver validation failed.', passed: false, value: 0, limit: 0 }] });
      setError('3D solver self-validation could not complete.');
    }
  };

  const runViscousValidation = () => {
    try {
      const flux = validateNewtonianViscousFlux3D();
      const gradients = validateTetraGradientReconstruction3D();
      const meshStencils = validateTetraCellGradientStencils3D();
      const wallStencils = validateTetraWallGradientStencils3D();
      const limiter = validateTetraGradientLimiter3D();
      const smoothViscousGradient = validateViscousGradientSmoothExtrema3D();
      const faceAssembly = validateTetraViscousFaceAssembly3D();
      const timeStep = validateViscousTimeStepLimit3D();
      const checks = [...flux.checks, ...gradients.checks, ...meshStencils.checks, ...wallStencils.checks, ...limiter.checks, ...smoothViscousGradient.checks, ...faceAssembly.checks, ...timeStep.checks];
      const passed = flux.passed && gradients.passed && meshStencils.passed && wallStencils.passed && limiter.passed && smoothViscousGradient.passed && faceAssembly.passed && timeStep.passed;
      setViscousValidation({ passed, checks });
      setError(passed ? '' : 'One or more viscous-kernel regression checks failed.');
    } catch (cause) {
      setViscousValidation({ passed: false, checks: [{ name: cause instanceof Error ? cause.message : 'Viscous validation failed.', passed: false, value: 0, limit: 0 }] });
      setError('Viscous-kernel self-validation could not complete.');
    }
  };

  const runCouetteValidation = () => {
    try {
      const benchmark = validatePlanarCouetteBenchmark();
      setCouetteValidation(benchmark);
      setError(benchmark.passed ? '' : 'The planar Couette analytical benchmark or refinement checks failed.');
    } catch (cause) {
      setCouetteValidation({ passed: false, meshRuns: [], timeStepErrors: [], checks: [{ name: cause instanceof Error ? cause.message : 'Couette benchmark failed.', passed: false, value: 0, limit: 0 }] });
      setError('Planar Couette benchmark could not complete.');
    }
  };

  const runDuctReferenceValidation = () => {
    try {
      const benchmark = validateRectangularDuctPressureDropReference();
      setDuctReferenceValidation(benchmark);
      setError(benchmark.passed ? '' : 'The analytical 3D rectangular-duct reference checks failed.');
    } catch (cause) {
      setDuctReferenceValidation({ passed: false, checks: [{ name: cause instanceof Error ? cause.message : 'Rectangular-duct reference failed.', passed: false, value: 0, limit: 0 }] });
      setError('Analytical 3D rectangular-duct reference checks could not complete.');
    }
  };
  const runDuctSolver3DValidation = async () => {
    if (ductWorkerRef.current || ductRunStartingRef.current) return;
    ductRunStartingRef.current = true;
    const runGeneration = ++ductRunGenerationRef.current;
    setRecoveryStorageWarning(false);
    const persistRun = (run: StoredDuctBenchmarkRun) => {
      const saved = saveStoredDuctBenchmarkRun(run);
      if (!saved) setRecoveryStorageWarning(true);
      return saved;
    };
    setError('');
    setDuctSolver3DValidation(null);
    setRecoveredDuctRun(null);
    const previousRun = readStoredDuctBenchmarkRun();
    const canResumePreviousRun = previousRun?.status === 'interrupted' && previousRun.buildId === DUCT_WORKER_BUILD_ID;
    let startedAt = canResumePreviousRun ? previousRun.startedAt : new Date().toISOString();
    let resumeCheckpoint: StoredDuctSolverCheckpoint | null = null;
    if (canResumePreviousRun) {
      const recoveryRead = await readDuctSolverCheckpoint(startedAt, DUCT_WORKER_BUILD_ID);
      resumeCheckpoint = recoveryRead.checkpoint;
      if (!recoveryRead.accessible) setRecoveryStorageWarning(true);
    }
    // The panel may have unmounted while IndexedDB was being read. Do not
    // create a worker or update component state for an obsolete launch.
    if (runGeneration !== ductRunGenerationRef.current) return;
    // Never present old progress as if it were being resumed when no compatible
    // solver-state checkpoint survived. Give the fresh attempt a new run ID too,
    // so stale records from the interrupted attempt cannot be selected later.
    if (canResumePreviousRun && !resumeCheckpoint) startedAt = new Date().toISOString();
    let lastProgress: DuctBenchmarkProgress = resumeCheckpoint
      ? {
          phase: 'Restoring saved solver stage · ' + resumeCheckpoint.stageId,
          timeS: resumeCheckpoint.checkpoint.timeS,
          finalTimeS: 0.002,
          steps: resumeCheckpoint.checkpoint.steps,
          maximumSteps: 200000,
        }
      : {
          phase: canResumePreviousRun
            ? 'No compatible solver checkpoint found · restarting from the beginning'
            : 'Starting benchmark',
          timeS: 0, finalTimeS: 0.002, steps: 0, maximumSteps: 200000,
        };
    let lastPersistedAt = Date.now();
    let lastPersistedSteps = 0;
    const activeRun: StoredDuctBenchmarkRun = { status: 'running', buildId: DUCT_WORKER_BUILD_ID, startedAt, updatedAt: startedAt, progress: lastProgress };
    activeDuctRunRef.current = activeRun;
    persistRun(activeRun);
    setDuctBenchmarkProgress(lastProgress);
    setDuctBenchmarkRunning(true);
    let worker: Worker;
    try {
      worker = new Worker(new URL('./workers/ductBenchmark.worker.ts', import.meta.url), { type: 'module', name: 'pop-duct-benchmark' });
    } catch (cause) {
      const failure = 'Could not create the pressure-driven 3D tetrahedral duct benchmark worker: ' + (cause instanceof Error ? cause.message : String(cause));
      persistRun({ status: 'failed', buildId: DUCT_WORKER_BUILD_ID, startedAt, updatedAt: new Date().toISOString(), progress: lastProgress, error: failure });
      setError(failure);
      setDuctBenchmarkProgress(null);
      setDuctBenchmarkRunning(false);
      activeDuctRunRef.current = null;
      ductRunStartingRef.current = false;
      return;
    }
    ductRunStartingRef.current = false;
    ductWorkerRef.current = worker;
    const finish = () => {
      worker.terminate();
      ductWorkerRef.current = null;
      activeDuctRunRef.current = null;
      setDuctBenchmarkRunning(false);
    };
    const persistFailure = (message: string) => {
      const failedRun: StoredDuctBenchmarkRun = {
        status: 'failed', buildId: DUCT_WORKER_BUILD_ID, startedAt,
        updatedAt: new Date().toISOString(), progress: lastProgress, error: message,
      };
      setRecoveredDuctRun(failedRun);
      return persistRun(failedRun);
    };
    const expectedWorkerBuildId = DUCT_WORKER_BUILD_ID;
    let verifiedWorkerHandshake = false;
    worker.onmessage = (event: MessageEvent) => {
      const message = event.data as { type: string; buildId?: string; finalTimeS?: number; progress?: DuctBenchmarkProgress; stageId?: string; checkpoint?: TransientTetraEulerCheckpoint; result?: ReturnType<typeof validateTetraRectangularDuctPressureDrop3D>; message?: string };
      if (message.type === 'ready') {
        if (message.buildId !== expectedWorkerBuildId || Math.abs((message.finalTimeS ?? 0) - 0.002) > 1e-12) {
          const failure = 'Rectangular-duct worker version mismatch. Expected ' + expectedWorkerBuildId + ' at 2 ms, received ' + (message.buildId ?? 'no build ID') + ' at ' + ((message.finalTimeS ?? 0) * 1000).toFixed(5) + ' ms. No benchmark was run.';
          persistFailure(failure);
          setError(failure);
          setDuctBenchmarkProgress(null);
          finish();
          return;
        }
        verifiedWorkerHandshake = true;
        lastProgress = { phase: 'Verified worker · ' + message.buildId, timeS: 0, finalTimeS: message.finalTimeS ?? 0.002, steps: 0, maximumSteps: 200000 };
        activeRun.progress = lastProgress;
        activeRun.updatedAt = new Date().toISOString();
        activeDuctRunRef.current = activeRun;
        setDuctBenchmarkProgress(lastProgress);
        persistRun({ status: 'running', buildId: expectedWorkerBuildId, startedAt, updatedAt: new Date().toISOString(), progress: lastProgress });
      } else if (message.type === 'progress' && message.progress) {
        if (!verifiedWorkerHandshake || message.buildId !== expectedWorkerBuildId) {
          const failure = 'Rejected progress from an unverified rectangular-duct worker. No benchmark result will be accepted.';
          persistFailure(failure);
          setError(failure);
          setDuctBenchmarkProgress(null);
          finish();
          return;
        }
        lastProgress = message.progress;
        activeRun.progress = lastProgress;
        activeRun.updatedAt = new Date().toISOString();
        activeDuctRunRef.current = activeRun;
        setDuctBenchmarkProgress(message.progress);
        if (message.progress.steps - lastPersistedSteps >= 500 || Date.now() - lastPersistedAt >= 1000) {
          persistRun({ status: 'running', buildId: expectedWorkerBuildId, startedAt, updatedAt: new Date().toISOString(), progress: lastProgress });
          lastPersistedAt = Date.now();
          lastPersistedSteps = message.progress.steps;
        }
      } else if (message.type === 'checkpoint' && message.stageId && message.checkpoint) {
        if (!verifiedWorkerHandshake || message.buildId !== expectedWorkerBuildId) {
          const failure = 'Rejected solver checkpoint from an unverified rectangular-duct worker.';
          persistFailure(failure);
          setError(failure);
          setDuctBenchmarkProgress(null);
          finish();
          return;
        }
        const allowedStages = ['mesh-2', 'mesh-4', 'mesh-6', 'timestep-0.18', 'timestep-0.09', 'timestep-0.045', 'timestep-0.0225'];
        if (!allowedStages.includes(message.stageId) || !isValidDuctSolverCheckpoint(message.checkpoint)) {
          setRecoveryStorageWarning(true);
          return;
        }
        void saveDuctSolverCheckpoint({
          buildId: expectedWorkerBuildId,
          startedAt,
          stageId: message.stageId,
          savedAt: new Date().toISOString(),
          checkpoint: message.checkpoint,
        }).then(saved => {
          if (!saved) setRecoveryStorageWarning(true);
        });
      } else if (message.type === 'result' && message.result) {
        if (!verifiedWorkerHandshake || message.buildId !== expectedWorkerBuildId) {
          const failure = 'Rejected rectangular-duct result from an unverified worker. Expected ' + expectedWorkerBuildId + ', received ' + (message.buildId ?? 'no build ID') + '.';
          persistFailure(failure);
          setError(failure);
          setDuctBenchmarkProgress(null);
          finish();
          return;
        }
        setDuctSolver3DValidation(message.result);
        setRecoveredDuctRun(null);
        persistRun({ status: 'completed', buildId: expectedWorkerBuildId, startedAt, updatedAt: new Date().toISOString(), progress: lastProgress, result: message.result });
        setError(message.result.passed ? '' : 'The pressure-driven 3D tetrahedral duct benchmark did not meet every acceptance check.');
        setDuctBenchmarkProgress(null);
        finish();
      } else if (message.type === 'error') {
        const failure = message.message ?? 'Pressure-driven 3D tetrahedral duct benchmark could not complete.';
        persistFailure(failure);
        setError(failure);
        setDuctBenchmarkProgress(null);
        finish();
      }
    };
    worker.onerror = event => {
      const failure = event.message || 'Pressure-driven 3D tetrahedral duct benchmark worker failed.';
      persistFailure(failure);
      setError(failure);
      setDuctBenchmarkProgress(null);
      finish();
    };
    worker.onmessageerror = () => {
      const failure = 'Pressure-driven 3D tetrahedral duct benchmark sent a message the page could not decode.';
      persistFailure(failure);
      setError(failure);
      setDuctBenchmarkProgress(null);
      finish();
    };
    try {
      worker.postMessage({ type: 'run', resume: resumeCheckpoint ? { stageId: resumeCheckpoint.stageId, checkpoint: resumeCheckpoint.checkpoint } : undefined });
    } catch (cause) {
      const failure = 'Could not start the pressure-driven 3D tetrahedral duct benchmark worker: ' + (cause instanceof Error ? cause.message : String(cause));
      persistFailure(failure);
      setError(failure);
      setDuctBenchmarkProgress(null);
      finish();
    }
  };

  const cancelDuctSolver3DValidation = () => {
    // Capture the in-memory progress first: localStorage is intentionally
    // throttled, so its last durable write may lag behind the visible worker.
    const activeRun = activeDuctRunRef.current;
    const saved = readStoredDuctBenchmarkRun();
    ductWorkerRef.current?.terminate();
    ductWorkerRef.current = null;
    activeDuctRunRef.current = null;
    setDuctBenchmarkRunning(false);
    setDuctBenchmarkProgress(null);
    const recoverySaved = saveStoredDuctBenchmarkRun({
      status: 'cancelled',
      buildId: activeRun?.buildId ?? saved?.buildId ?? DUCT_WORKER_BUILD_ID,
      startedAt: activeRun?.startedAt ?? saved?.startedAt ?? new Date().toISOString(),
      updatedAt: new Date().toISOString(),
      progress: activeRun?.progress ?? saved?.progress ?? null,
      error: '3D duct benchmark cancelled.',
    });
    if (!recoverySaved) setRecoveryStorageWarning(true);
    setError('3D duct benchmark cancelled.');
  };


  const runSuddenExpansionSolver = () => {
    if (expansionWorkerRef.current) return;
    setError('');
    setSuddenExpansionResult(null);
    setSuddenExpansionProgress({ phase: 'Loading versioned 30 ms worker', timeS: 0, finalTimeS: 0.03, steps: 0, maximumSteps: 200000 });
    setSuddenExpansionRunning(true);
    const worker = new Worker(new URL('./workers/suddenExpansionBenchmark.worker.ts', import.meta.url), { type: 'module', name: 'pop-sudden-expansion-face-total-pressure-reynolds' });
    expansionWorkerRef.current = worker;
    const finish = () => {
      worker.terminate();
      expansionWorkerRef.current = null;
      setSuddenExpansionRunning(false);
    };
    let verifiedWorkerHandshake = false;
    const expectedWorkerBuildId = '787b1d7-face-total-pressure-reynolds';
    worker.onmessage = (event: MessageEvent) => {
      const message = event.data as { type: string; buildId?: string; finalTimeS?: number; progress?: SuddenExpansionProgress; result?: SuddenExpansionSolverBenchmarkResult; message?: string };
      if (message.type === 'ready') {
        if (message.buildId !== expectedWorkerBuildId || Math.abs((message.finalTimeS ?? 0) - 0.03) > 1e-12) {
          setError('Sudden-expansion worker version mismatch. Expected ' + expectedWorkerBuildId + ' at 30 ms, received ' + (message.buildId ?? 'no build ID') + ' at ' + ((message.finalTimeS ?? 0) * 1000).toFixed(5) + ' ms. No benchmark was run.');
          setSuddenExpansionProgress(null);
          finish();
          return;
        }
        verifiedWorkerHandshake = true;
        setSuddenExpansionProgress({ phase: 'Verified worker · ' + message.buildId, timeS: 0, finalTimeS: message.finalTimeS ?? 0.03, steps: 0, maximumSteps: 200000 });
      } else if (message.type === 'progress' && message.progress) {
        if (!verifiedWorkerHandshake) {
          setError('Sudden-expansion worker sent progress before its version was verified. No result will be accepted.');
          setSuddenExpansionProgress(null);
          finish();
          return;
        }
        setSuddenExpansionProgress(message.progress);
      } else if (message.type === 'result' && message.result) {
        if (!verifiedWorkerHandshake || message.result.workerBuildId !== expectedWorkerBuildId) {
          setError('Rejected sudden-expansion result from an unverified worker. Expected ' + expectedWorkerBuildId + ', received ' + (message.result.workerBuildId ?? 'no build ID') + '.');
          setSuddenExpansionProgress(null);
          finish();
          return;
        }
        setSuddenExpansionResult(message.result);
        setError(message.result.passed ? '' : 'The preliminary 3D sudden-expansion solver checks did not all pass.');
        setSuddenExpansionProgress(null);
        finish();
      } else if (message.type === 'error') {
        setError(message.message ?? '3D sudden-expansion solver benchmark could not complete.');
        setSuddenExpansionProgress(null);
        finish();
      }
    };
    worker.onerror = event => {
      setError(event.message || '3D sudden-expansion benchmark worker failed.');
      setSuddenExpansionProgress(null);
      finish();
    };
    worker.postMessage({ type: 'run' });
  };

  const cancelSuddenExpansionSolver = () => {
    expansionWorkerRef.current?.terminate();
    expansionWorkerRef.current = null;
    setSuddenExpansionRunning(false);
    setSuddenExpansionProgress(null);
    setError('Sudden-expansion benchmark cancelled.');
  };

  const runWallShear3DValidation = () => {
    try {
      const benchmark = validateTetraCouetteWallShear3D();
      setWallShear3DValidation(benchmark);
      setError(benchmark.passed ? '' : 'The 3D tetrahedral Couette wall-shear benchmark failed.');
    } catch (cause) {
      setWallShear3DValidation({ passed: false, expectedShearPa: 0, measuredMeanShearPa: 0, relativeError: Infinity, faceCount: 0, meshRuns: [], checks: [{ name: cause instanceof Error ? cause.message : '3D wall-shear benchmark failed.', passed: false, value: 0, limit: 0 }] });
      setError('3D tetrahedral Couette wall-shear benchmark could not complete.');
    }
  };

  const runPoiseuilleValidation = () => {
    try {
      const benchmark = validatePlanarPoiseuilleBenchmark();
      setPoiseuilleValidation(benchmark);
      setError(benchmark.passed ? '' : 'The planar Poiseuille analytical benchmark or refinement checks failed.');
    } catch (cause) {
      setPoiseuilleValidation({ passed: false, meshRuns: [], timeStepErrors: [], checks: [{ name: cause instanceof Error ? cause.message : 'Poiseuille benchmark failed.', passed: false, value: 0, limit: 0 }] });
      setError('Planar Poiseuille benchmark could not complete.');
    }
  };

  const chooseMesh = async (file?: File): Promise<GmshFluidMesh | null> => {
    if (!file) return null;
    setError('');
    setResult(null);
    setMetricMesh(null);
    setTopology(null);
    setInletBoundaryMatch(null);
    setAirMassKg(null);
    setInitializationChecks(null);
    setFileName(file.name);
    try {
      const parsed = parseGmsh22FluidMesh(await file.text());
      const validation = validateGmshFluidMesh(parsed);
      if (!validation.passed) throw new Error(validation.errors.join(' '));
      setNativeMesh(parsed);
      return parsed;
    } catch (cause) {
      setNativeMesh(null);
      setError(cause instanceof Error ? cause.message : 'Unable to read this Gmsh fluid-volume mesh.');
      return null;
    }
  };

  const generateFluidMeshFromStep = async () => {
    if (!sourceStepFile) { setError('Import a STEP/STP solid model first.'); return; }
    if (!flowInlet || !flowOutlet) { setError('Select and confirm both the inlet and outlet openings on the imported model first.'); return; }
    if (modelUnits === 'unknown') { setError('Confirm the STEP model units before generating its fluid domain.'); return; }
    const selection = (port: FlowInletSelection) => {
      const center = port.sourceCenter ?? port.center;
      const inward = port.sourceInwardNormal ?? port.inwardNormal;
      const radius = port.sourceRadius ?? port.radius;
      const boundary = port.sourceBoundary ?? port.boundary ?? [];
      if (boundary.length < 6) throw new Error('Both openings need a traced boundary loop with at least six points. Reselect each opening using the full loop tool.');
      return {
        center: [center.x, center.y, center.z],
        inward_normal: [inward.x, inward.y, inward.z],
        radius,
        boundary: boundary.map(point => [point.x, point.y, point.z]),
      };
    };
    setSidecarBusy(true);
    setSidecarStatus('Preparing STEP geometry…');
    setError('');
    try {
      const bytes = new Uint8Array(await sourceStepFile.arrayBuffer());
      let binary = '';
      for (let offset = 0; offset < bytes.length; offset += 0x8000) {
        binary += String.fromCharCode(...bytes.subarray(offset, offset + 0x8000));
      }
      const stepBase64 = btoa(binary);
      const inlet = selection(flowInlet);
      const outlet = selection(flowOutlet);
      const job = {
        source_step: sourceStepFile.name.toLowerCase().endsWith('.stp') ? 'source.stp' : 'source.step',
        output_dir: 'output',
        units: modelUnits,
        inlet,
        outlet,
        mesh: { maxh: Math.min(inlet.radius, outlet.radius) * 0.25 },
      };
      setSidecarStatus('Generating fluid volume and tetrahedral mesh with the bundled Windows engine…');
      const meshText = await invoke<string>('generate_fluid_mesh', {
        stepBase64,
        fileName: sourceStepFile.name,
        jobJson: JSON.stringify(job),
      });
      const meshFile = new File([meshText], sourceStepFile.name + '.fluid-domain.msh', { type: 'text/plain' });
      const parsed = await chooseMesh(meshFile);
      if (!parsed) throw new Error('The generated Gmsh mesh did not pass POP mesh validation.');
      const selectedUnit = modelUnits as LengthUnit;
      setUnit(selectedUnit);
      prepareMesh(parsed, selectedUnit);
      setSidecarStatus('Fluid-domain mesh generated and loaded. Review mesh validation, then initialize the air volume before running the solver.');
    } catch (cause) {
      setSidecarStatus('');
      setError(cause instanceof Error ? cause.message : 'The Windows fluid geometry engine could not generate this model.');
    } finally {
      setSidecarBusy(false);
    }
  };

  const prepareMesh = (mesh: GmshFluidMesh | null = nativeMesh, selectedUnit: LengthUnit = unit) => {
    if (!mesh) return;
    try {
      setError('');
      setResult(null);
      const metric = convertGmshFluidMeshToMeters(mesh, scaleForUnit[selectedUnit]);
      const fv = buildGmshFiniteVolumeTopology(metric);
      setInletBoundaryMatch(flowInlet ? compareSelectedBoundary(metric, flowInlet, modelUnits, 'inlet') : null);
      setOutletBoundaryMatch(flowOutlet ? compareSelectedBoundary(metric, flowOutlet, modelUnits, 'outlet') : null);
      setMetricMesh(metric);
      setTopology(fv);
      setAirMassKg(null);
    } catch (cause) {
      setMetricMesh(null);
      setTopology(null);
      setError(cause instanceof Error ? cause.message : 'Unable to prepare the SI fluid mesh.');
    }
  };

  const initializeAir = () => {
    if (!metricMesh) return;
    try {
      setError('');
      const state = initializeTetraAir(metricMesh, {
        pressurePa: initialPressureKPa * 1000,
        temperatureK,
      });
      setAirMassKg(state.totalAirMassKg);
      setInitializationChecks(validateTetraAirInitialization().passed);
      setResult(null);
    } catch (cause) {
      setError(cause instanceof Error ? cause.message : 'Initial air setup failed.');
    }
  };

  const runCalculation = () => {
    if (!metricMesh || !topology) return;
    try {
      setError('');
      if (flowInlet) {
        const match = compareSelectedBoundary(metricMesh, flowInlet, modelUnits, 'inlet');
        setInletBoundaryMatch(match);
        if (!match.matched) throw new Error('The selected viewport inlet is not aligned with the Gmsh mesh inlet boundary. ' + match.message);
      }
      if (!flowInlet) throw new Error('Select the flow inlet on the imported model before running the solver.');
      if (!flowOutlet) throw new Error('Select the flow outlet on the imported model before running the solver.');
      const outletMatch = compareSelectedBoundary(metricMesh, flowOutlet, modelUnits, 'outlet');
      setOutletBoundaryMatch(outletMatch);
      if (!outletMatch.matched) throw new Error('The selected viewport outlet is not aligned with the Gmsh mesh outlet boundary. ' + outletMatch.message);
      if (metricMesh.tetrahedra.length > 20000) {
        throw new Error('This in-browser prototype is limited to 20,000 tetrahedra per run. Use a smaller mesh for this preview.');
      }
      const initial = initializeTetraAir(metricMesh, {
        pressurePa: initialPressureKPa * 1000,
        temperatureK,
      });
      const inletPressurePa = inletPressureKPa * 1000;
      const solverResult = solveTransientTetraEuler(metricMesh, topology, initial.cellStates, {
        finalTimeS: durationMs / 1000,
        cfl: 0.15,
        maximumSteps: 20000,
        boundaryModes: { inlet: 'transmissive', outlet: 'transmissive' },
        boundaryReservoirs: { inlet: { totalPressurePa: inletPressurePa, totalTemperatureK: temperatureK } },
        boundaryPressuresPa: { outlet: ambientPressureKPa * 1000 },
        ...(enableLaminarTransport ? { viscousTransport: { dynamicViscosityPaS: 1.8e-5, thermalConductivityWPerMK: 0.026 } } : {}),
      });
      setAirMassKg(initial.totalAirMassKg);
      setInitializationChecks(validateTetraAirInitialization().passed);
      setResult(solverResult);
    } catch (cause) {
      setResult(null);
      setError(cause instanceof Error ? cause.message : '3D tetrahedral Euler calculation failed.');
    }
  };

  return <div className="inspector-block fluid-volume-solver">
    <h4>3D FLUID-VOLUME SOLVER · EXPERIMENTAL · UI BUILD 8763884</h4>
    <p className="subtle">Run the built-in numerical regression suite before using an imported mesh.</p>
    <button onClick={runSolverValidation}>Run 3D solver self-validation</button>
    {solverValidation && <>
      <div className="metric"><span>3D solver regression suite</span><b>{solverValidation.passed ? 'PASS' : 'FAIL'} · {solverValidation.checks.filter(check => check.passed).length}/{solverValidation.checks.length} checks</b></div>
      {solverValidation.checks.map((check, index) => <div className="metric" key={'solver-check-' + index}><span>{check.name}</span><b>{check.passed ? 'PASS' : `FAIL · ${format(check.value, 8)} / ${format(check.limit, 8)}`}</b></div>)}
    </>}
    <button onClick={runCouetteValidation}>Run analytical Couette and refinement benchmark</button>
    {couetteValidation && <>
      <div className="metric"><span>Planar Couette benchmark</span><b>{couetteValidation.passed ? 'PASS' : 'FAIL'} · {couetteValidation.checks.filter(check => check.passed).length}/{couetteValidation.checks.length} checks</b></div>
      {couetteValidation.checks.map((check, index) => <div className="metric" key={'couette-check-' + index}><span>{check.name}</span><b>{check.passed ? 'PASS' : 'FAIL'}</b></div>)}
      <p className="subtle"><strong>Mesh refinement · normalized L2 velocity error</strong></p>
      {couetteValidation.meshRuns.map(run => <div className="metric" key={'couette-mesh-' + run.cells}><span>{run.cells} cells · {format(run.steps, 0)} steps</span><b>{format(run.normalizedL2Error, 8)}</b></div>)}
      <p className="subtle"><strong>Time-step refinement · L2 difference from fine-step reference</strong></p>
      {couetteValidation.timeStepErrors.map(run => <div className="metric" key={'couette-time-' + run.diffusionNumber}><span>Diffusion number {run.diffusionNumber} · {format(run.steps, 0)} steps</span><b>{format(run.l2DifferenceFromReference, 8)}</b></div>)}
    </>}
    <button onClick={runPoiseuilleValidation}>Run pressure-driven Poiseuille and refinement benchmark</button>
    {poiseuilleValidation && <>
      <div className="metric"><span>Planar Poiseuille benchmark</span><b>{poiseuilleValidation.passed ? 'PASS' : 'FAIL'} · {poiseuilleValidation.checks.filter(check => check.passed).length}/{poiseuilleValidation.checks.length} checks</b></div>
      {poiseuilleValidation.checks.map((check, index) => <div className="metric" key={'poiseuille-check-' + index}><span>{check.name}</span><b>{check.passed ? 'PASS' : 'FAIL'}</b></div>)}
      <p className="subtle"><strong>Mesh refinement · normalized L2 velocity error</strong></p>
      {poiseuilleValidation.meshRuns.map(run => <div className="metric" key={'poiseuille-mesh-' + run.cells}><span>{run.cells} cells · {format(run.steps, 0)} steps</span><b>{format(run.normalizedL2Error, 8)}</b></div>)}
      <p className="subtle"><strong>Time-step refinement · L2 difference from fine-step reference</strong></p>
      {poiseuilleValidation.timeStepErrors.map(run => <div className="metric" key={'poiseuille-time-' + run.diffusionNumber}><span>Diffusion number {run.diffusionNumber} · {format(run.steps, 0)} steps</span><b>{format(run.l2DifferenceFromReference, 8)}</b></div>)}
    </>}
    <button onClick={() => {
      try {
        const checks = validateSuddenExpansionGeometry3D();
        setSuddenExpansionGeometry(checks);
        setError(checks.passed ? '' : 'The tetrahedral sudden-expansion geometry checks failed.');
      } catch (cause) {
        setSuddenExpansionGeometry({ passed: false, tetrahedra: 0, nodes: 0, totalVolumeM3: 0, checks: [{ name: cause instanceof Error ? cause.message : 'Sudden-expansion geometry failed.', passed: false, value: 0, expected: 0, relativeError: 0 }] });
        setError('Tetrahedral sudden-expansion geometry validation could not complete.');
      }
    }}>Validate 3D tetrahedral sudden-expansion geometry</button>
    {suddenExpansionGeometry && <>
      <div className="metric"><span>Sudden-expansion geometry fixture</span><b>{suddenExpansionGeometry.passed ? 'PASS' : 'FAIL'} · {suddenExpansionGeometry.checks.filter(check => check.passed).length}/{suddenExpansionGeometry.checks.length} checks</b></div>
      <div className="metric"><span>Generated nodes / tetrahedra</span><b>{format(suddenExpansionGeometry.nodes, 0)} / {format(suddenExpansionGeometry.tetrahedra, 0)}</b></div>
      <div className="metric"><span>Fluid volume</span><b>{format(suddenExpansionGeometry.totalVolumeM3, 9)} m³</b></div>
      {suddenExpansionGeometry.checks.map((check, index) => <div className="metric" key={'sudden-expansion-geometry-' + index}><span>{check.name}</span><b>{check.passed ? 'PASS' : 'FAIL'} · {format(check.value, 9)} / {format(check.expected, 9)}</b></div>)}
      <p className="subtle">This checks the conforming tetrahedral geometry, 2:1 aperture-area ratio, volume, and explicit step-shoulder wall tagging. It is a geometry/topology check only; it does not yet validate simulated expansion pressure loss.</p>
    </>}
    <div className="metric"><span>Sudden-expansion benchmark worker expected by this panel</span><b>787b1d7-face-total-pressure-reynolds</b></div>
    <button onClick={runSuddenExpansionSolver} disabled={suddenExpansionRunning}>Run 3D tetrahedral sudden-expansion flow benchmark · worker 787b1d7</button>
    {suddenExpansionRunning && suddenExpansionProgress && <>
      <div className="metric"><span>Expansion benchmark phase</span><b>{suddenExpansionProgress.phase}</b></div>
      <div className="metric"><span>Solver steps</span><b>{format(suddenExpansionProgress.steps, 0)} · max {format(suddenExpansionProgress.maximumSteps, 0)}</b></div>
      <div className="metric"><span>Simulation time</span><b>{format(suddenExpansionProgress.timeS * 1000, 5)} / {format(suddenExpansionProgress.finalTimeS * 1000, 5)} ms</b></div>
      <button onClick={cancelSuddenExpansionSolver}>Cancel expansion benchmark</button>
    </>}
    {suddenExpansionResult && <>
      <div className="metric"><span>3D tetrahedral sudden-expansion diagnostic</span><b>{suddenExpansionResult.checks.some(check => check.applicable === false) ? (suddenExpansionResult.passed ? 'INCOMPLETE' : 'FAIL') : (suddenExpansionResult.passed ? 'PASS' : 'FAIL')} · {suddenExpansionResult.checks.filter(check => check.applicable !== false && check.passed).length}/{suddenExpansionResult.checks.filter(check => check.applicable !== false).length} applicable checks · {suddenExpansionResult.checks.filter(check => check.applicable === false).length} deferred</b></div>
      <div className="metric"><span>Worker build / mesh / steps / simulated time</span><b>{suddenExpansionResult.workerBuildId ?? 'UNVERSIONED WORKER'} · {format(suddenExpansionResult.tetrahedra, 0)} tets · {format(suddenExpansionResult.steps, 0)} · {format(suddenExpansionResult.timeS * 1000, 5)} ms</b></div>
      <div className="metric"><span>Configured inlet / outlet pressure · pressure difference</span><b>{format(suddenExpansionResult.configuredInletPressurePa, 5)} / {format(suddenExpansionResult.configuredOutletPressurePa, 5)} Pa · Δp {format(suddenExpansionResult.configuredPressureDifferencePa, 5)} Pa</b></div>
      <div className="metric"><span>Inlet / outlet mean velocity</span><b>{format(suddenExpansionResult.inletMeanVelocityMps, 5)} / {format(suddenExpansionResult.outletMeanVelocityMps, 5)} m/s</b></div>
      <div className="metric"><span>Volumetric flow / maximum Mach</span><b>{format(suddenExpansionResult.volumetricFlowM3PerS, 8)} m³/s · {format(suddenExpansionResult.maximumMach, 5)}</b></div>
      <div className="metric"><span>Upstream / downstream Reynolds number</span><b>{format(suddenExpansionResult.upstreamReynoldsNumber, 3)} / {format(suddenExpansionResult.downstreamReynoldsNumber, 3)}</b></div>
      <div className="metric"><span>Run-averaged / final instantaneous outlet mass flow</span><b>{format(suddenExpansionResult.outletMassFlowKgPerS, 8)} / {format(suddenExpansionResult.instantaneousOutletMassFlowKgPerS, 8)} kg/s</b></div>
      <div className="metric"><span>Final internal-to-outlet flow consistency error</span><b>{format(suddenExpansionResult.flowConsistencyRelativeError * 100, 4)}%</b></div>
      <div className="metric"><span>Flow-rate change over final sample interval</span><b>{format(suddenExpansionResult.flowStationarityRelativeChange * 100, 4)}%</b></div>
      <div className="metric"><span>Mass-weighted RMS velocity-field change / maximum cell-pressure change over final sample interval</span><b>{format(suddenExpansionResult.velocityFieldStationarityRelativeChange * 100, 4)}% / {format(suddenExpansionResult.pressureFieldStationarityChangePa, 6)} Pa</b></div>
      <div className="metric"><span>Net momentum accumulation rate (x, y, z)</span><b>{suddenExpansionResult.netMomentumAccumulationRateN.map(value => format(value, 8)).join(' / ')} N</b></div>
      <div className="metric"><span>Euler boundary momentum flux · inlet / outlet / wall (x, y, z)</span><b>{['inlet', 'outlet', 'wall'].map(name => (suddenExpansionResult.boundaryMomentumFluxN.euler[name] ?? [0, 0, 0]).map(value => format(value, 8)).join(' / ')).join(' · ')} N</b></div>
      <div className="metric"><span>Viscous boundary momentum flux · wall (x, y, z)</span><b>{(suddenExpansionResult.boundaryMomentumFluxN.viscous.wall ?? [0, 0, 0]).map(value => format(value, 8)).join(' / ')} N</b></div>
      <p className="subtle"><strong>INTERNAL PRESSURE STATIONS</strong> · area-weighted averages of the two adjacent cell states on each conforming internal triangular face; mass flow uses the solver's SLAU2 face flux.</p>
      {suddenExpansionResult.pressureStations.map(station => <div className="metric" key={'sudden-expansion-station-' + station.label}><span>{station.label} · internal plane x = {format(station.xStartM, 3)} m · {station.cellCount} faces</span><b>p {format(station.meanStaticPressurePa, 3)} Pa · p₀ {format(station.meanTotalPressurePa, 3)} Pa · |V| {format(station.meanVelocityMps, 5)} m/s · ṁ {format(station.massFlowKgPerS, 8)} kg/s</b></div>)}
      <div className="metric"><span>Inlet / outlet total pressure</span><b>{format(suddenExpansionResult.inletTotalPressurePa, 5)} / {format(suddenExpansionResult.outletTotalPressurePa, 5)} Pa</b></div>
      <div className="metric"><span>Raw internal p₀ drop / straight-duct friction correction</span><b>{format(suddenExpansionResult.rawInternalTotalPressureDropPa, 5)} / {format(suddenExpansionResult.straightDuctFrictionLossPa, 5)} Pa</b></div>
      <div className="metric"><span>Unsteady axial-acceleration pressure correction</span><b>{format(suddenExpansionResult.unsteadyAccelerationPressurePa, 5)} Pa</b></div>
      <div className="metric"><span>Acceleration- and friction-corrected expansion loss / wall shear</span><b>{format(suddenExpansionResult.measuredTotalPressureLossPa, 5)} Pa · {format(suddenExpansionResult.wallShearPa, 6)} Pa</b></div>
      <div className="metric"><span>Measured / Borda–Carnot loss coefficient</span><b>{format(suddenExpansionResult.measuredLossCoefficient, 5)} / {format(suddenExpansionResult.bordaCarnotReferenceCoefficient, 5)}</b></div>
      <div className="metric"><span>Downstream viscous diffusion scale / simulated duration</span><b>{format(suddenExpansionResult.viscousDiffusionTimeS, 4)} s / {format(suddenExpansionResult.timeS, 4)} s</b></div>
      <p className="subtle">{suddenExpansionResult.steadyLossComparisonEligible ? "The simulated duration spans the estimated downstream transverse viscous-diffusion scale; the loss comparison still requires independent stationarity and validation." : "Steady expansion-loss comparison is NOT ELIGIBLE: this transient is shorter than the estimated downstream transverse viscous-diffusion scale. The displayed coefficient is diagnostic only and cannot count as a validated Borda–Carnot comparison."}</p>
      <p className="subtle">Reference-model limitation: the current Borda–Carnot value assumes a fully mixed expansion and is not a validated low-Reynolds-number reference for this rectangular geometry. At the displayed Reynolds numbers, inlet-profile distortion, nonuniform pressure near the step, and viscous effects can materially change the loss. Treat the measured coefficient as diagnostic only until it is compared with an independently validated 3D laminar reference for this same geometry.</p>
      <div className="metric"><span>Reference loss at simulated inlet velocity</span><b>{format(suddenExpansionResult.referenceTotalPressureLossPa, 5)} Pa</b></div>
      <div className="metric"><span>Relative mass-balance error</span><b>{format(suddenExpansionResult.massBalanceRelativeError * 100, 5)}%</b></div>
      <div className="metric"><span>Initial / final kinetic energy</span><b>{format(suddenExpansionResult.initialKineticEnergyJ, 8)} / {format(suddenExpansionResult.finalKineticEnergyJ, 8)} J</b></div>
      <div className="metric"><span>Integrated boundary energy outflow · inlet / outlet / wall</span><b>{['inlet', 'outlet', 'wall'].map(name => format(suddenExpansionResult.boundaryEnergyOutflowJ[name] ?? 0, 8)).join(' / ')} J</b></div>
      <div className="metric"><span>Integrated prescribed pressure work · inlet / outlet</span><b>{['inlet', 'outlet'].map(name => format(suddenExpansionResult.boundaryPressureWorkJ[name] ?? 0, 8)).join(' / ')} J</b></div>
      <div className="metric"><span>Integrated pressure work relative to outlet pressure · inlet / outlet</span><b>{['inlet', 'outlet'].map(name => format(suddenExpansionResult.boundaryGaugePressureWorkJ[name] ?? 0, 8)).join(' / ')} J</b></div>
      <div className="metric"><span>Integrated boundary volume flux · inlet / outlet / wall</span><b>{['inlet', 'outlet', 'wall'].map(name => format(suddenExpansionResult.boundaryVolumeFluxM3[name] ?? 0, 10)).join(' / ')} m³</b></div>
      <div className="metric"><span>Integrated advected internal energy · inlet / outlet</span><b>{['inlet', 'outlet'].map(name => format(suddenExpansionResult.boundaryAdvectedInternalEnergyJ[name] ?? 0, 8)).join(' / ')} J</b></div>
      <div className="metric"><span>Integrated advected kinetic energy · inlet / outlet</span><b>{['inlet', 'outlet'].map(name => format(suddenExpansionResult.boundaryAdvectedKineticEnergyJ[name] ?? 0, 8)).join(' / ')} J</b></div>
      {suddenExpansionResult.checks.map((check, index) => <div className="metric" key={'sudden-expansion-solver-' + index}><span>{check.name}</span><b>{check.applicable === false ? 'DEFERRED · no validated 3D reference' : (check.passed ? 'PASS' : 'FAIL') + ' · ' + format(check.value, 7)}</b></div>)}
      <p className="subtle">Preliminary transient diagnostic only. The displayed coefficient now uses the internal upstream/downstream total-pressure stations, subtracts analytical laminar friction for the straight duct lengths between their centers, and compares the remainder with Borda–Carnot. Static pressure and speed are area-weighted averages of the two adjacent cell-centred states on each internal triangular face; total pressure averages each adjacent cell's kinetic-pressure contribution before area integration (not the kinetic energy of the averaged velocity). Reynolds numbers are reported to show the flow regime. None of these face values are gradient-extrapolated reconstructions. Mass flow is integrated from the solver's SLAU2 numerical face flux. Startup, profile development and downstream mixing are not yet independently validated.</p>
    </>}
    <button onClick={runDuctReferenceValidation}>Run analytical 3D rectangular-duct reference checks</button>
    <button onClick={runDuctSolver3DValidation} disabled={ductBenchmarkRunning}>{recoveredDuctRun?.status === 'interrupted' && recoveredDuctRun.buildId === DUCT_WORKER_BUILD_ID ? 'Resume pressure-driven 3D tetrahedral duct benchmark' : 'Run pressure-driven 3D tetrahedral duct benchmark'}</button>
    {recoveryStorageWarning && <p role="alert">Browser storage is unavailable, full, or rejected a checkpoint. The benchmark will continue, but its latest solver state may not survive a page reload. Keep this page open until it finishes.</p>}
    {recoveredDuctRun && <>
      <div className="metric"><span>Previous 3D duct benchmark</span><b>{recoveredDuctRun.status === 'interrupted' ? 'INTERRUPTED · no completed result was saved' : recoveredDuctRun.status === 'cancelled' ? 'CANCELLED · no completed result was saved' : 'FAILED · no completed result was saved'}</b></div>
      <p className="subtle">{recoveredDuctRun.status === 'interrupted' ? 'The previous page session ended while this worker run was marked active.' : recoveredDuctRun.status === 'cancelled' ? 'The previous worker run was cancelled before producing a completed result.' : 'The previous worker run reported an error before producing a completed result.'} Last saved progress: {recoveredDuctRun.progress?.phase ?? 'before worker progress'} at {format(recoveredDuctRun.progress?.steps ?? 0, 0)} steps and {format((recoveredDuctRun.progress?.timeS ?? 0) * 1000, 5)} ms simulated time. {recoveredDuctRun.error ? 'Error: ' + recoveredDuctRun.error + ' ' : ''}When you start the benchmark again, the app will look for a compatible saved solver-stage checkpoint and continue from it if one is available; if not, it will start that benchmark from the beginning. Earlier stages may need to be recomputed. Worker build: {recoveredDuctRun.buildId}{recoveredDuctRun.buildId !== DUCT_WORKER_BUILD_ID ? ' (different from the currently loaded app; retained for diagnosis)' : ''}. Started: {new Date(recoveredDuctRun.startedAt).toLocaleString()}.</p>
      <button onClick={() => { try { window.localStorage.removeItem(DUCT_BENCHMARK_STORAGE_KEY); } catch {} setRecoveredDuctRun(null); }}>Dismiss previous-run notice</button>
    </>}
    {ductBenchmarkRunning && ductBenchmarkProgress && <>
      <div className="metric"><span>Benchmark phase</span><b>{ductBenchmarkProgress.phase}</b></div>
      <div className="metric"><span>Current solver steps</span><b>{format(ductBenchmarkProgress.steps, 0)} · max {format(ductBenchmarkProgress.maximumSteps, 0)}</b></div>
      <div className="metric"><span>Simulation time</span><b>{format(ductBenchmarkProgress.timeS * 1000, 5)} / {format(ductBenchmarkProgress.finalTimeS * 1000, 5)} ms</b></div>
      <div role="progressbar" aria-valuemin={0} aria-valuemax={100} aria-valuenow={Math.min(100, 100 * ductBenchmarkProgress.timeS / Math.max(ductBenchmarkProgress.finalTimeS, 1e-30))} style={{ height: 8, borderRadius: 4, background: 'var(--border-color, #ccc)', overflow: 'hidden', margin: '8px 0' }}>
        <div style={{ height: '100%', width: Math.min(100, 100 * ductBenchmarkProgress.timeS / Math.max(ductBenchmarkProgress.finalTimeS, 1e-30)) + '%', background: 'var(--accent-color, #3978d4)', transition: 'width 120ms linear' }} />
      </div>
      <button onClick={cancelDuctSolver3DValidation}>Cancel benchmark</button>
    </>}
    {ductSolver3DValidation && <>
      <div className="metric"><span>Pressure-driven 3D tetrahedral duct benchmark</span><b>{ductSolver3DValidation.passed ? 'PASS' : 'FAIL'} · {ductSolver3DValidation.checks.filter(check => check.passed).length}/{ductSolver3DValidation.checks.length} checks</b></div>
      {ductSolver3DValidation.meshRuns.map(run => <div className="metric" key={'duct-3d-mesh-' + run.cellsPerAxis}>
        <span>{run.cellsPerAxis*2}×{run.cellsPerAxis}×{run.cellsPerAxis} blocks · {format(run.tetrahedra,0)} tets · {format(run.steps,0)} steps · {run.connectedComponents} component · min quality {format(run.minimumCellQuality,4)}</span>
        <b>Δp {format(run.computedPressureDropPa,5)} / imposed {format(run.referencePressureDropPa,5)} Pa · Q final {format(run.volumetricFlowM3PerS,8)} m³/s · Q avg/ref {format(run.timeAveragedVolumetricFlowM3PerS,8)} / {format(run.expectedVolumetricFlowM3PerS,8)} m³/s · Q interior {format(run.interiorBulkFlowM3PerS,8)} m³/s ({format(run.interiorToFinalOutletFlowRatio,3)}× final outlet; {format(run.interiorToSampledReferenceFlowRatio,3)}× centroid reference {format(run.centroidSampledReferenceFlowM3PerS,8)} m³/s) · shear {format(run.wallShearPa,5)} / {format(run.referenceMeanWallShearPa,5)} Pa · final/mean Q {format(run.finalToMeanFlowRatio,3)} · Q(t) {run.sampledOutletFlowM3PerS.map(sample => sample.timeMs.toFixed(2) + 'ms=' + format(sample.flowM3PerS,8)).join(' / ')} · Δp err {format(run.pressureDropRelativeError*100,2)}% · Q err {format(run.flowRateRelativeError*100,2)}% · profile L2 err {format(run.velocityProfileRelativeL2Error*100,2)}% · viscous-gradient L2 err {format(run.viscousGradientRelativeL2Error*100,2)}% · analytical stencil-gradient L2 err {format(run.analyticalStencilGradientRelativeL2Error*100,2)}%</b>
      </div>)}
      <p className="subtle"><strong>Fixed-mesh time-step refinement · coarsest tetrahedral mesh</strong></p>
      {ductSolver3DValidation.timeStepRuns.map(run => <div className="metric" key={'duct-3d-time-'+run.cfl}><span>CFL {format(run.cfl,4)} · {format(run.steps,0)} steps</span><b>Δp {format(run.pressureDropPa,5)} Pa · shear {format(run.wallShearPa,5)} Pa · Q {format(run.volumetricFlowM3PerS,8)} m³/s · difference {format(run.combinedRelativeDifference*100,4)}%</b></div>)}
      {ductSolver3DValidation.checks.map((check,index)=><div className="metric" key={'duct-3d-check-'+index}><span>{check.name}</span><b>{check.passed?'PASS':'FAIL'} · {format(check.value,6)} / {format(check.limit,6)}</b></div>)}
      <p className="subtle">Pressure-driven finite-volume run on generated SI tetrahedral duct meshes. The fitted cell-pressure drop is compared with the imposed pressure difference; the analytical rectangular-duct resistance independently predicts flow from that imposed difference, and time-averaged numerical flow is compared with the prediction. Final instantaneous outlet flux is shown separately to expose transient development. Wall shear is computed by the solver. This remains an experimental laminar benchmark, not a validated general-purpose CFD result.</p>
    </>}

    <button onClick={runWallShear3DValidation}>Run 3D tetrahedral Couette wall-shear validation</button>
    {wallShear3DValidation && <>
      <div className="metric"><span>3D tetrahedral Couette wall shear</span><b>{wallShear3DValidation.passed ? 'PASS' : 'FAIL'} · {wallShear3DValidation.checks.filter(check => check.passed).length}/{wallShear3DValidation.checks.length} checks</b></div>
      <div className="metric"><span>Exact / solver mean wall shear</span><b>{format(wallShear3DValidation.expectedShearPa, 7)} / {format(wallShear3DValidation.measuredMeanShearPa, 7)} Pa</b></div>
      <div className="metric"><span>Relative shear error / wall faces</span><b>{format(wallShear3DValidation.relativeError * 100, 4)}% / {format(wallShear3DValidation.faceCount, 0)}</b></div>
      <p className="subtle"><strong>Tetrahedral mesh refinement · exact Couette wall shear</strong></p>
      {wallShear3DValidation.meshRuns.map(run => <div className="metric" key={'wall-shear-mesh-' + run.cellsPerAxis}><span>{run.cellsPerAxis}³ blocks · {format(run.tetrahedra, 0)} tetrahedra · lower / upper plate</span><b>{format(run.lowerWallShearPa, 7)} / {format(run.upperWallShearPa, 7)} Pa · {format(run.relativeError * 100, 5)}% max error</b></div>)}
      {wallShear3DValidation.checks.map((check, index) => <div className="metric" key={'wall-shear-3d-' + index}><span>{check.name}</span><b>{check.passed ? 'PASS' : 'FAIL'}</b></div>)}
      <p className="subtle">Manufactured planar-Couette solution exercised through the 3D tetrahedral solver's gradient reconstruction, no-slip wall ghosts, viscous face fluxes and wall-shear diagnostic. This validates wall traction, not pressure-drop prediction.</p>
    </>}

    {ductReferenceValidation && <>
      <div className="metric"><span>3D rectangular-duct analytical reference</span><b>{ductReferenceValidation.passed ? 'PASS' : 'FAIL'} · {ductReferenceValidation.checks.filter(check => check.passed).length}/{ductReferenceValidation.checks.length} checks</b></div>
      {ductReferenceValidation.checks.map((check, index) => <div className="metric" key={'duct-reference-' + index}><span>{check.name}</span><b>{check.passed ? 'PASS' : 'FAIL'}</b></div>)}
      <p className="subtle">Analytical fully developed laminar rectangular-duct pressure-drop reference only. This does not yet compare a tetrahedral solver result against the reference.</p>
    </>}
    <button onClick={runViscousValidation}>Run viscous and mesh-stencil self-validation</button>
    {viscousValidation && <>
      <div className="metric"><span>Viscous and gradient regression suite</span><b>{viscousValidation.passed ? 'PASS' : 'FAIL'} · {viscousValidation.checks.filter(check => check.passed).length}/{viscousValidation.checks.length} checks</b></div>
      {viscousValidation.checks.map((check, index) => <div className="metric" key={'viscous-check-' + index}><span>{check.name}</span><b>{check.passed ? 'PASS' : 'FAIL'}</b></div>)}
    </>}
    <p className="subtle">For supported STEP solids, Pfft! can now call its bundled Windows geometry engine directly. The first pass is limited to one straight, circular, world-axis-aligned passage; STL/OBJ/GLB surface meshes do not define a solid fluid volume.</p>
    <button onClick={() => void generateFluidMeshFromStep()} disabled={sidecarBusy || !sourceStepFile || !flowInlet || !flowOutlet}>{sidecarBusy ? "Generating fluid mesh…" : "Generate fluid mesh from selected STEP model"}</button>
    {sidecarStatus && <p className="subtle">{sidecarStatus}</p>}
    <p className="subtle">Alternatively, import an existing Gmsh 2.2 ASCII tetrahedral fluid-volume mesh (.msh).</p>
    <input ref={fileRef} className="file-input" type="file" accept=".msh" onChange={event => void chooseMesh(event.target.files?.[0])} />
    <button onClick={() => fileRef.current?.click()}>Import Gmsh fluid-volume mesh (.msh)</button>
    {fileName && <div className="metric"><span>Mesh file</span><b>{fileName}</b></div>}
    {nativeMesh && <>
      <div className="metric"><span>Mesh validation</span><b>PASS</b></div>
      <div className="metric"><span>Nodes / tetrahedra</span><b>{format(nativeMesh.nodes.length, 0)} / {format(nativeMesh.tetrahedra.length, 0)}</b></div>
      <div className="metric"><span>Connected fluid regions</span><b>{nativeMesh.connectedComponents}</b></div>
      <div className="metric"><span>Minimum cell quality</span><b>{nativeMesh.minimumCellQuality.toPrecision(4)}</b></div>
      <div className="metric"><span>Boundary faces</span><b>{Object.entries(nativeMesh.boundaryFaceCounts).map(([name, count]) => name + ': ' + count).join(' · ')}</b></div>
      <label className="control-label" htmlFor="fluid-mesh-units">CONFIRM MESH NATIVE LENGTH UNIT</label>
      <select id="fluid-mesh-units" value={unit} onChange={event => { setUnit(event.target.value as LengthUnit); setMetricMesh(null); setTopology(null); setResult(null); }}>
        <option value="m">Meters</option><option value="cm">Centimeters</option><option value="mm">Millimeters</option><option value="in">Inches</option>
      </select>
      <p className="subtle">The unit is an explicit user confirmation. No scale is inferred from the imported surface model.</p>
      <button onClick={() => prepareMesh()}>Prepare SI finite-volume mesh</button>
    </>}
    {metricMesh && topology && <>
      {flowInlet && <><div className="metric"><span>Viewport inlet ↔ Gmsh inlet</span><b>{inletBoundaryMatch?.matched ? 'MATCH' : inletBoundaryMatch ? 'MISMATCH' : 'CHECK PENDING'}</b></div><p className={inletBoundaryMatch?.matched ? 'subtle' : 'error-text'}>{inletBoundaryMatch?.message ?? 'Prepare the SI mesh to compare the selected viewport inlet with the mesh boundary.'}</p></>}{flowOutlet && <><div className="metric"><span>Viewport outlet ↔ Gmsh outlet</span><b>{outletBoundaryMatch?.matched ? 'MATCH' : outletBoundaryMatch ? 'MISMATCH' : 'CHECK PENDING'}</b></div><p className={outletBoundaryMatch?.matched ? 'subtle' : 'error-text'}>{outletBoundaryMatch?.message ?? 'Prepare the SI mesh to compare the selected viewport outlet with the mesh boundary.'}</p></>}
      <div className="metric"><span>SI fluid volume</span><b>{format(metricMesh.totalVolumeM3, 8)} m³</b></div>
      <div className="metric"><span>Finite-volume faces</span><b>{format(topology.faces.length, 0)} · {topology.interiorFaceCount} internal</b></div>
      <div className="metric"><span>Boundary areas</span><b>{Object.entries(topology.boundaryAreasM2).map(([name, area]) => name + ': ' + format(area, 7) + ' m²').join(' · ')}</b></div>
      <label className="control-label" htmlFor="fluid-initial-pressure">INITIAL DEAD-AIR ABSOLUTE PRESSURE · kPa</label>
      <input id="fluid-initial-pressure" type="number" min="1" step="0.1" value={initialPressureKPa} onChange={event => setInitialPressureKPa(Math.max(1, Number(event.target.value) || 1))} />
      <label className="control-label" htmlFor="fluid-temperature">INITIAL AIR TEMPERATURE · K</label>
      <input id="fluid-temperature" type="number" min="100" max="2000" step="0.1" value={temperatureK} onChange={event => setTemperatureK(Math.max(100, Number(event.target.value) || 100))} />
      <button onClick={initializeAir}>Initialize air throughout fluid volume</button>
      {airMassKg !== null && <>
        <div className="metric"><span>Initial air mass</span><b>{format(airMassKg, 8)} kg</b></div>
        <div className="metric"><span>Initial-air inventory checks</span><b>{initializationChecks ? 'PASS' : 'FAIL'}</b></div>
        <p className="subtle">Every tetrahedral cell starts at the specified absolute pressure and temperature, at rest. Blind branches and dead-end volumes are included if they are present in the supplied fluid mesh.</p>
      </>}
      <label className="control-label" htmlFor="fluid-inlet-pressure">INLET BOUNDARY ABSOLUTE PRESSURE · kPa</label>
      <input id="fluid-inlet-pressure" type="number" min="1" step="0.1" value={inletPressureKPa} onChange={event => setInletPressureKPa(Math.max(1, Number(event.target.value) || 1))} />
      <label className="control-label" htmlFor="fluid-duration">TRANSIENT DURATION · ms</label>
      <input id="fluid-duration" type="number" min="0.0001" max="10" step="0.001" value={durationMs} onChange={event => setDurationMs(Math.max(0.0001, Number(event.target.value) || 0.0001))} />
      <label className="checkbox-row"><input type="checkbox" checked={enableLaminarTransport} onChange={event => setEnableLaminarTransport(event.target.checked)} /> Enable experimental laminar viscosity and heat conduction</label>
      <button onClick={runCalculation}>Run experimental 3D fluid-volume calculation</button>
      <p className="subtle">Initial air is stationary throughout the meshed volume. The inlet uses a prescribed pressure state; outlet is transmissive. Walls use no-slip viscous ghost states only when laminar transport is enabled; otherwise they remain inviscid slip walls. Laminar mode uses constant air properties (μ = 1.8×10⁻⁵ Pa·s, k = 0.026 W/(m·K)), reconstructed and limited cell gradients, conservative viscous face fluxes, and an explicit diffusion time-step ceiling. It remains experimental: turbulence, variable properties, complete open-boundary viscous conditions, moving-piston coupling, and solver-driven particle advection are not implemented. Not a validated engineering pressure prediction.</p>
    </>}
    {result && <>
      <div className="metric"><span>Simulation time / steps</span><b>{format(result.timeS * 1000, 5)} ms / {format(result.steps, 0)}</b></div>
      <div className="metric"><span>Final minimum static pressure</span><b>{format(result.minimumPressurePa / 1000, 5)} kPa</b></div>
      <div className="metric"><span>Final maximum Mach</span><b>{format(result.maximumMach, 5)}</b></div>
      {result.viscousTimeStepLimitS !== undefined && <div className="metric"><span>Minimum viscous diffusion time-step ceiling</span><b>{format(result.viscousTimeStepLimitS * 1e6, 5)} μs</b></div>}
      <div className="metric"><span>Initial / final air mass</span><b>{format(result.initialMassKg, 8)} / {format(result.finalMassKg, 8)} kg</b></div>
      <div className="metric"><span>Integrated boundary mass balance error</span><b>{format(result.massBalanceErrorKg, 10)} kg</b></div>
      <div className="metric"><span>Global net boundary outflow</span><b>{format(result.netBoundaryMassOutflowKg, 10)} kg</b></div>
      <p className="subtle"><strong>BOUNDARY STATIC-PRESSURE REPORTS</strong> · area-weighted adjacent-cell pressure (not face-extrapolated).</p>
      {Object.entries(result.boundaryPressurePa).map(([name, pressure]) => <div className="metric" key={'p-' + name}><span>{name} · mean / min / max</span><b>{format(pressure.areaWeightedMeanPa / 1000, 4)} / {format(pressure.minimumPa / 1000, 4)} / {format(pressure.maximumPa / 1000, 4)} kPa</b></div>)}
      <p className="subtle"><strong>BOUNDARY MASS-FLOW REPORTS</strong> · time-integrated outward flow; negative values are net inward.</p>
      {Object.entries(result.boundaryMassFlow).map(([name, flow]) => <div className="metric" key={'m-' + name}><span>{name} · mean mass-flow rate</span><b>{format(flow.averageMassFlowKgPerS, 8)} kg/s</b></div>)}
      {result.boundaryWallShearPa && <>
        <p className="subtle"><strong>WALL SHEAR REPORTS</strong> · tangential viscous traction reconstructed from final wall-face fluxes.</p>
        {Object.entries(result.boundaryWallShearPa).map(([name, shear]) => <div className="metric" key={'s-' + name}><span>{name} · area-weighted mean / peak shear</span><b>{format(shear.areaWeightedMeanPa, 5)} / {format(shear.maximumPa, 5)} Pa</b></div>)}
      </>}
    </>}
    {error && <p className="error-text">{error}</p>}
  </div>;
}
