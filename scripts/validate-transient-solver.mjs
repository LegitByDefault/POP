import { createServer } from 'vite';

const server = await createServer({
  configFile: './vite.config.ts',
  server: { middlewareMode: true },
  appType: 'custom',
});

try {
  const { validateTransientTetraEuler } = await server.ssrLoadModule('/src/physics/transientTetraEuler.ts');
  const { diagnoseRectangularDuctGradientStencil3D } = await server.ssrLoadModule('/src/physics/rectangularDuctSolverBenchmark3D.ts');
  for (const cellsPerAxis of [2, 4, 6]) {
    const diagnostic = diagnoseRectangularDuctGradientStencil3D(cellsPerAxis);
    const finite = [
      diagnostic.relativeL2Error,
      diagnostic.twoRingRelativeL2Error,
      diagnostic.threeRingRelativeL2Error,
      diagnostic.maximumAbsoluteErrorPerS,
      diagnostic.wallNormalGradientRelativeL2Error,
      diagnostic.maximumWallNormalGradientErrorPerS,
      ...diagnostic.weightingRelativeL2Errors.flatMap(item => [item.oneRing, item.twoRing, item.threeRing]),
    ].every(Number.isFinite);
    process.stdout.write(
      `[STENCIL ${finite ? 'MEASURED' : 'INVALID'}] ${diagnostic.cellsPerAxis}×${diagnostic.cellsPerAxis} cross-section · ${diagnostic.tetrahedra} tets · relative gradient L2 error=${diagnostic.relativeL2Error} · max absolute error=${diagnostic.maximumAbsoluteErrorPerS} 1/s · 2-ring L2=${diagnostic.twoRingRelativeL2Error} · 3-ring L2=${diagnostic.threeRingRelativeL2Error}\n`,
      `[STENCIL ${finite ? 'MEASURED' : 'INVALID'}] ${diagnostic.cellsPerAxis}×${diagnostic.cellsPerAxis} cross-section · ${diagnostic.tetrahedra} tets · 1-ring L2=${diagnostic.relativeL2Error} · 2-ring L2=${diagnostic.twoRingRelativeL2Error} · 3-ring L2=${diagnostic.threeRingRelativeL2Error} · max abs error=${diagnostic.maximumAbsoluteErrorPerS} 1/s · weighting=${diagnostic.weightingRelativeL2Errors.map(item => `p${item.distanceWeightPower}:${item.oneRing.toFixed(4)}/${item.twoRing.toFixed(4)}/${item.threeRing.toFixed(4)}`).join(',')}\n`,
    if (!finite) process.exitCode = 1;
  }
  const result = validateTransientTetraEuler();
  const failed = result.checks.filter(check => !check.passed);
  for (const check of result.checks) {
    const state = check.passed ? 'PASS' : 'FAIL';
    process.stdout.write(`[${state}] ${check.name} — value=${check.value}, limit=${check.limit}\n`);
  }
  process.stdout.write(`Transient tetrahedral solver regression: ${result.passed ? 'PASS' : 'FAIL'} · ${result.checks.length - failed.length}/${result.checks.length} checks\n`);
  if (failed.length) process.exitCode = 1;
} finally {
  await server.close();
}
