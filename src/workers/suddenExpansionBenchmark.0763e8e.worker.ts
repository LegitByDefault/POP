import { runSuddenExpansionSolverBenchmark3D } from '../physics/suddenExpansionGeometry3D';

const WORKER_BUILD_ID = '0763e8e-30ms-accel-corrected';
const REQUESTED_FINAL_TIME_S = 0.03;

const workerScope = self as unknown as {
  onmessage: ((event: MessageEvent) => void) | null;
  postMessage: (message: unknown) => void;
};

// This handshake is sent as soon as this uniquely named worker entry loads.
// The UI must see this before it starts a benchmark; it identifies the actual
// worker script that the browser executed, not merely the page's Git revision.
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
