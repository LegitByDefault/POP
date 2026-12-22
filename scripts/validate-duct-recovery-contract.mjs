import { readFile } from 'node:fs/promises';

const [panel, worker, benchmark] = await Promise.all([
  readFile('src/FluidVolumeSolverPanel.tsx', 'utf8'),
  readFile('src/workers/ductBenchmark.worker.ts', 'utf8'),
  readFile('src/physics/rectangularDuctSolverBenchmark3D.ts', 'utf8'),
]);

const failures = [];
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
const appAllowlist = panel.match(/const allowedStages = \[([^\]]+)\]/);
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

if (!benchmark.includes('onSolverCheckpoint?.(`mesh-${cellsPerAxis}`, checkpoint)')) {
  failures.push('Mesh solver stages are not tagged using the expected mesh stage IDs.');
}
if (!benchmark.includes('const timeStepCfls = [0.18, 0.09, 0.045, 0.0225]')) {
  failures.push('Time-step refinement CFL stages changed without updating the recovery contract.');
}
if (!benchmark.includes('onSolverCheckpoint?.(`timestep-${cfl}`, checkpoint)')) {
  failures.push('Time-step solver stages are not tagged using the expected timestep stage IDs.');
}
if (!benchmark.includes('resumeFrom: resume?.stageId === `mesh-${cellsPerAxis}` ? resume.checkpoint : undefined')) {
  failures.push('Mesh stage does not restore its matching checkpoint.');
}
if (!benchmark.includes('resumeFrom: resume?.stageId === `timestep-${cfl}` ? resume.checkpoint : undefined')) {
  failures.push('Time-step stage does not restore its matching checkpoint.');
}

for (const failure of failures) process.stderr.write(`[FAIL] ${failure}\n`);
if (failures.length) process.exitCode = 1;
else process.stdout.write(`Duct recovery contract: PASS · worker provenance and ${expectedStages.length} stage IDs agree.\n`);
