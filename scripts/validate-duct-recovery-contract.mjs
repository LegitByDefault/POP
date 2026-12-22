import { readFile } from 'node:fs/promises';

const [panel, worker, benchmark, solver, recovery] = await Promise.all([
  readFile('src/FluidVolumeSolverPanel.tsx', 'utf8'),
  readFile('src/workers/ductBenchmark.worker.ts', 'utf8'),
  readFile('src/physics/rectangularDuctSolverBenchmark3D.ts', 'utf8'),
  readFile('src/physics/transientTetraEuler.ts', 'utf8'),
  readFile('src/ductBenchmarkRecovery.ts', 'utf8'),
]);

const failures = [];
const requireSource = (source, needle, message) => {
  if (!source.includes(needle)) failures.push(message);
};

const appBuild = panel.match(/const DUCT_WORKER_BUILD_ID = '([^']+)'/);
const workerBuild = worker.match(/const WORKER_BUILD_ID = '([^']+)'/);
if (!appBuild || !workerBuild) {
  failures.push('App and worker must both declare a duct worker build identifier.');
} else if (appBuild[1] !== workerBuild[1]) {
  failures.push(`App expects worker ${appBuild[1]}, but worker declares ${workerBuild[1]}.`);
}

const expectedStages = [
  'mesh-2', 'mesh-4', 'mesh-6',
  'timestep-0.18', 'timestep-0.09', 'timestep-0.045', 'timestep-0.0225',
];
const appAllowlist = recovery.match(/export const DUCT_SOLVER_CHECKPOINT_STAGES = \[([\s\S]*?)\] as const/);
if (!appAllowlist) {
  failures.push('App checkpoint-stage allowlist is missing.');
} else {
  const listed = [...appAllowlist[1].matchAll(/'([^']+)'/g)].map(match => match[1]);
  for (const stage of expectedStages) {
    if (!listed.includes(stage)) failures.push(`App checkpoint-stage allowlist is missing ${stage}.`);
  }
  for (const stage of listed) {
    if (!expectedStages.includes(stage)) failures.push(`App checkpoint-stage allowlist contains unknown stage ${stage}.`);
  }
}

requireSource(benchmark, 'onSolverCheckpoint?.(`mesh-${cellsPerAxis}`, checkpoint)',
  'Mesh solver stages are not tagged using the expected mesh stage IDs.');
requireSource(benchmark, 'const timeStepCfls = [0.18, 0.09, 0.045, 0.0225]',
  'Time-step refinement CFL stages changed without updating the recovery contract.');
requireSource(benchmark, 'onSolverCheckpoint?.(`timestep-${cfl}`, checkpoint)',
  'Time-step solver stages are not tagged using the expected timestep stage IDs.');
requireSource(benchmark, 'resumeFrom: resume?.stageId === `mesh-${cellsPerAxis}` ? resume.checkpoint : undefined',
  'Mesh stage does not restore its matching checkpoint.');
requireSource(benchmark, 'resumeFrom: resume?.stageId === `timestep-${cfl}` ? resume.checkpoint : undefined',
  'Time-step stage does not restore its matching checkpoint.');

// Check the complete hand-off, not just agreement between stage-name strings.
requireSource(worker, 'request.resume,',
  'Duct worker does not forward the requested checkpoint to the benchmark.');
requireSource(worker, 'type: \'checkpoint\', buildId: WORKER_BUILD_ID, stageId, checkpoint',
  'Duct worker does not send stage-tagged checkpoints with worker provenance.');
requireSource(recovery, 'store.put(record)',
  'App does not persist solver checkpoints to IndexedDB.');
requireSource(recovery, '.objectStore(DUCT_SOLVER_CHECKPOINT_STORE).getAll()',
  'App does not read saved solver checkpoints from IndexedDB.');
requireSource(panel, 'resume: resumeCheckpoint ? { stageId: resumeCheckpoint.stageId, checkpoint: resumeCheckpoint.checkpoint } : undefined',
  'App does not pass the selected saved checkpoint back to the worker.');
requireSource(recovery, 'Date.parse(record.startedAt) === Date.parse(startedAt) && record.buildId === buildId',
  'App does not bind a stored checkpoint to the interrupted run and worker build.');
requireSource(solver, 'checkpoint.runSignature !== runSignature',
  'Solver does not reject checkpoints whose mesh/configuration signature differs.');
requireSource(solver, 'checkpoint.completedSamples.length !== checkpoint.nextSampleIndex',
  'Solver does not validate restored sample progress.');
requireSource(solver, 'integratedBoundaryMassOutflow, checkpoint.integratedBoundaryMassOutflowKg',
  'Solver does not restore the integrated boundary mass budget.');


requireSource(panel, "return saved.status === 'running' ? { ...saved, status: 'interrupted' } : saved",
  'A persisted running record is not reclassified as interrupted after a page reload.');
requireSource(panel, "error: 'Benchmark panel unmounted while the worker was running.'",
  'Panel unmount does not persist an interrupted-run record.');
requireSource(panel, "window.addEventListener('beforeunload', warnBeforeLeaving)",
  'The app does not warn before leaving while the long benchmark is running.');
requireSource(panel, "window.addEventListener('pagehide', interruptBeforePageHide)",
  'A normal page unload does not persist the benchmark as interrupted before teardown.');
requireSource(panel, "error: 'Page unloaded while the benchmark worker was running.'",
  'Page-hide recovery does not record why the active benchmark was interrupted.');
requireSource(recovery, 'transaction.oncomplete = () => { db.close(); resolve(true); }',
  'Checkpoint persistence does not wait for the IndexedDB transaction to commit.');
requireSource(recovery, 'if (sameRun && Number.isFinite(existingSteps) && existingSteps! >= incomingSteps) return;',
  'Checkpoint persistence does not prevent older same-run steps replacing newer data.');
requireSource(recovery, 'if (openWasBlocked) { db.close(); return; }',
  'A late IndexedDB open after an onblocked event can leak a connection or perform an unreported write.');
requireSource(panel, "message.type === 'ready'",
  'The app does not verify the worker ready handshake before accepting checkpoint traffic.');
requireSource(panel, 'verifiedWorkerHandshake = true;',
  'The worker handshake is not used to gate checkpoint acceptance.');

for (const failure of failures) process.stderr.write(`[FAIL] ${failure}\n`);
if (failures.length) process.exitCode = 1;
else process.stdout.write(`Duct recovery contract: PASS · worker provenance, ${expectedStages.length} stage IDs, IndexedDB hand-off, and solver restore guards agree.\n`);
