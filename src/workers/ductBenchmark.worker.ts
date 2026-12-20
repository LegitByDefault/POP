import { validateTetraRectangularDuctPressureDrop3D } from '../physics/rectangularDuctSolverBenchmark3D';

const WORKER_BUILD_ID = 'd7a58b4-rectangular-duct-independent-reference';
const FINAL_TIME_S = 0.002;

const workerScope = self as unknown as {
  onmessage: ((event: MessageEvent) => void) | null;
  postMessage: (message: unknown) => void;
};

workerScope.onmessage = () => {
  workerScope.postMessage({ type: 'ready', buildId: WORKER_BUILD_ID, finalTimeS: FINAL_TIME_S });
  try {
    const result = validateTetraRectangularDuctPressureDrop3D(progress => {
      workerScope.postMessage({ type: 'progress', buildId: WORKER_BUILD_ID, progress });
    });
    workerScope.postMessage({ type: 'result', buildId: WORKER_BUILD_ID, result });
  } catch (cause) {
    workerScope.postMessage({
      type: 'error',
      buildId: WORKER_BUILD_ID,
      message: cause instanceof Error ? cause.message : '3D duct benchmark failed.',
    });
  }
};
