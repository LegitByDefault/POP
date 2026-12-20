import { runSuddenExpansionSolverBenchmark3D } from '../physics/suddenExpansionGeometry3D';

const WORKER_BUILD_ID = '5ed2635-reservoir-inlet-30ms';
const REQUESTED_FINAL_TIME_S = 0.03;

const workerScope = self as unknown as {
  onmessage: ((event: MessageEvent) => void) | null;
  postMessage: (message: unknown) => void;
};

// Identify the exact worker module before the UI starts a benchmark.
workerScope.postMessage({
  type: 'ready',
  buildId: WORKER_BUILD_ID,
  finalTimeS: REQUESTED_FINAL_TIME_S,
});

workerScope.onmessage = () => {
  try {
    const result = runSuddenExpansionSolverBenchmark3D(progress => {
      workerScope.postMessage({ type: 'progress', progress, buildId: WORKER_BUILD_ID });
    });
    if (Math.abs(result.timeS - REQUESTED_FINAL_TIME_S) > 1e-12) {
      throw new Error(
        'Worker build ' + WORKER_BUILD_ID + ' expected a 30 ms solver result but received ' +
        (result.timeS * 1000).toFixed(5) + ' ms. The worker and solver modules do not match.',
      );
    }
    workerScope.postMessage({
      type: 'result',
      result: { ...result, workerBuildId: WORKER_BUILD_ID },
      buildId: WORKER_BUILD_ID,
    });
  } catch (cause) {
    workerScope.postMessage({
      type: 'error',
      buildId: WORKER_BUILD_ID,
      message: cause instanceof Error ? cause.message : '3D sudden-expansion solver benchmark failed.',
    });
  }
};
