import { createServer } from 'vite';

const server = await createServer({
  configFile: './vite.config.ts',
  server: { middlewareMode: true },
  appType: 'custom',
});

try {
  const { validateTransientTetraEuler } = await server.ssrLoadModule('/src/physics/transientTetraEuler.ts');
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
