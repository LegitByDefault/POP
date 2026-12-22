import { validateTetraRectangularDuctPressureDrop3D } from '../physics/rectangularDuctSolverBenchmark3D';
import type { TransientTetraEulerCheckpoint } from '../physics/transientTetraEuler';

const WORKER_BUILD_ID = 'f35d66a0-sample-preserving-resume-v2';
const FINAL_TIME_S = 0.002;

const workerScope = self as unknown as {
  onmessage: ((event: MessageEvent) => void) | null;
  postMessage: (message: unknown) => void;
};

workerScope.onmessage = event => {
  const request = event.data as {
    type?: string;
    resume?: { stageId: string; checkpoint: TransientTetraEulerCheckpoint };
  };
  if (request.type !== 'run') return;
  workerScope.postMessage({ type: 'ready', buildId: WORKER_BUILD_ID, finalTimeS: FINAL_TIME_S });
  try {
    const result = validateTetraRectangularDuctPressureDrop3D(
      progress => {
        workerScope.postMessage({ type: 'progress', buildId: WORKER_BUILD_ID, progress });
      },
      (stageId: string, checkpoint: TransientTetraEulerCheckpoint) => {
        workerScope.postMessage({ type: 'checkpoint', buildId: WORKER_BUILD_ID, stageId, checkpoint });
      },
      request.resume,
    );
    workerScope.postMessage({ type: 'result', buildId: WORKER_BUILD_ID, result });
  } catch (cause) {
    workerScope.postMessage({
      type: 'error',
      buildId: WORKER_BUILD_ID,
      message: cause instanceof Error ? cause.message : '3D duct benchmark failed.',
    });
  }
};
