import { runSuddenExpansionSolverBenchmark3D } from '../physics/suddenExpansionGeometry3D';

const workerScope = self as unknown as {
  onmessage: ((event: MessageEvent) => void) | null;
  postMessage: (message: unknown) => void;
};

workerScope.onmessage = () => {
  try {
    const result = runSuddenExpansionSolverBenchmark3D(progress => {
      workerScope.postMessage({ type: 'progress', progress });
    });
    workerScope.postMessage({ type: 'result', result });
  } catch (cause) {
    workerScope.postMessage({
      type: 'error',
      message: cause instanceof Error ? cause.message : '3D sudden-expansion solver benchmark failed.',
    });
  }
};
