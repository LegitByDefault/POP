import type { TransientTetraEulerCheckpoint } from './physics/transientTetraEuler';

export const DUCT_SOLVER_CHECKPOINT_DB = 'pop-duct-solver-checkpoints';
export const DUCT_SOLVER_CHECKPOINT_STORE = 'latest';
export const DUCT_SOLVER_CHECKPOINT_STAGES = [
  'mesh-2', 'mesh-4', 'mesh-6',
  'timestep-0.18', 'timestep-0.09', 'timestep-0.045', 'timestep-0.0225',
] as const;

export type StoredDuctSolverCheckpoint = {
  buildId: string;
  startedAt: string;
  stageId: string;
  savedAt: string;
  checkpoint: TransientTetraEulerCheckpoint;
};

function isValidStoredCheckpointRecord(value: unknown): value is StoredDuctSolverCheckpoint {
  if (!value || typeof value !== 'object') return false;
  const record = value as Partial<StoredDuctSolverCheckpoint>;
  const startedAtMs = typeof record.startedAt === 'string' ? Date.parse(record.startedAt) : NaN;
  const savedAtMs = typeof record.savedAt === 'string' ? Date.parse(record.savedAt) : NaN;
  return typeof record.buildId === 'string' && record.buildId.trim().length > 0 &&
    record.buildId.length <= 256 &&
    typeof record.stageId === 'string' &&
    DUCT_SOLVER_CHECKPOINT_STAGES.includes(record.stageId as typeof DUCT_SOLVER_CHECKPOINT_STAGES[number]) &&
    Number.isFinite(startedAtMs) && Number.isFinite(savedAtMs) && savedAtMs >= startedAtMs &&
    isValidDuctSolverCheckpoint(record.checkpoint);
}

function isFiniteNumber(value: unknown): value is number {
  return typeof value === 'number' && Number.isFinite(value);
}

export function isValidDuctSolverCheckpoint(checkpoint: unknown): checkpoint is TransientTetraEulerCheckpoint {
  if (!checkpoint || typeof checkpoint !== 'object') return false;
  const value = checkpoint as TransientTetraEulerCheckpoint;
  const validState = (state: unknown) => {
    if (!state || typeof state !== 'object') return false;
    const primitive = state as TransientTetraEulerCheckpoint['cellStates'][number];
    return isFiniteNumber(primitive.densityKgM3) && primitive.densityKgM3 > 0 &&
      isFiniteNumber(primitive.pressurePa) && primitive.pressurePa > 0 &&
      Array.isArray(primitive.velocityMps) && primitive.velocityMps.length === 3 &&
      primitive.velocityMps.every(isFiniteNumber);
  };
  const validRecord = (record: unknown) => !!record && typeof record === 'object' &&
    Object.values(record).every(isFiniteNumber);
  return typeof value.runSignature === 'string' && value.runSignature.length >= 3 &&
    isFiniteNumber(value.timeS) && value.timeS >= 0 &&
    Number.isInteger(value.steps) && value.steps >= 0 &&
    Array.isArray(value.cellStates) && value.cellStates.length > 0 &&
    value.cellStates.every(validState) &&
    Number.isInteger(value.nextSampleIndex) && value.nextSampleIndex >= 0 &&
    Array.isArray(value.completedSamples) && value.completedSamples.length === value.nextSampleIndex &&
    value.completedSamples.every((sample, index, samples) => !!sample &&
      isFiniteNumber(sample.timeS) && sample.timeS >= 0 && sample.timeS <= value.timeS &&
      (index === 0 || sample.timeS >= samples[index - 1].timeS) &&
      Array.isArray(sample.cellStates) && sample.cellStates.length === value.cellStates.length &&
      sample.cellStates.every(validState)) &&
    isFiniteNumber(value.netBoundaryMassOutflowKg) &&
    isFiniteNumber(value.netBoundaryEnergyOutflowJ) &&
    validRecord(value.integratedBoundaryEnergyOutflowJ) &&
    validRecord(value.integratedBoundaryPressureWorkJ) &&
    validRecord(value.integratedBoundaryAdvectedInternalEnergyJ) &&
    validRecord(value.integratedBoundaryAdvectedKineticEnergyJ) &&
    validRecord(value.integratedBoundaryVolumeFluxM3) &&
    validRecord(value.integratedBoundaryMassOutflowKg) &&
    isFiniteNumber(value.maximumWaveSpeedMps) && value.maximumWaveSpeedMps >= 0 &&
    isFiniteNumber(value.maximumViscousMomentumFluxMagnitude) && value.maximumViscousMomentumFluxMagnitude >= 0 &&
    (isFiniteNumber(value.minimumViscousTimeStepS) && value.minimumViscousTimeStepS > 0 ||
      value.minimumViscousTimeStepS === Number.POSITIVE_INFINITY);
}

export function saveDuctSolverCheckpoint(
  record: StoredDuctSolverCheckpoint,
  factory: IDBFactory = globalThis.indexedDB,
): Promise<boolean> {
  return new Promise(resolve => {
    try {
      if (!factory || !isValidStoredCheckpointRecord(record)) {
        resolve(false);
        return;
      }
      const request = factory.open(DUCT_SOLVER_CHECKPOINT_DB, 1);
      let openWasBlocked = false;
      request.onupgradeneeded = () => {
        const db = request.result;
        if (!db.objectStoreNames.contains(DUCT_SOLVER_CHECKPOINT_STORE)) {
          db.createObjectStore(DUCT_SOLVER_CHECKPOINT_STORE, { keyPath: 'stageId' });
        }
      };
      request.onerror = () => resolve(false);
      request.onblocked = () => { openWasBlocked = true; resolve(false); };
      request.onsuccess = () => {
        const db = request.result;
        if (openWasBlocked) { db.close(); return; }
        try {
          const transaction = db.transaction(DUCT_SOLVER_CHECKPOINT_STORE, 'readwrite');
          const store = transaction.objectStore(DUCT_SOLVER_CHECKPOINT_STORE);
          const existingRequest = store.get(record.stageId);
          existingRequest.onsuccess = () => {
            const existingValue = existingRequest.result as unknown;
            const existing = isValidStoredCheckpointRecord(existingValue) ? existingValue : undefined;
            const existingStartedAtMs = existing ? Date.parse(existing.startedAt) : Number.NaN;
            const incomingStartedAtMs = Date.parse(record.startedAt);
            const sameRun = existing?.buildId === record.buildId &&
              existingStartedAtMs === incomingStartedAtMs;
            const existingSteps = existing?.checkpoint.steps;
            const incomingSteps = record.checkpoint.steps;
            const existingSavedAtMs = existing ? Date.parse(existing.savedAt) : Number.NaN;
            const incomingSavedAtMs = Date.parse(record.savedAt);
            // Compare parsed instants, not ISO strings: valid timestamps may
            // carry different UTC offsets and lexical ordering is not temporal ordering.
            if (existing && existingStartedAtMs > incomingStartedAtMs) return;
            if (sameRun && Number.isFinite(existingSteps) && existingSteps! >= incomingSteps) return;
            if (existing && existingStartedAtMs === incomingStartedAtMs && !sameRun &&
                existingSavedAtMs > incomingSavedAtMs) return;
            store.put(record);
          };
          existingRequest.onerror = () => { try { transaction.abort(); } catch { /* transaction already inactive */ } };
          transaction.oncomplete = () => { db.close(); resolve(true); };
          transaction.onerror = () => { db.close(); resolve(false); };
          transaction.onabort = () => { db.close(); resolve(false); };
        } catch {
          db.close();
          resolve(false);
        }
      };
    } catch {
      resolve(false);
    }
  });
}

export function readDuctSolverCheckpoint(
  startedAt: string,
  buildId: string,
  factory: IDBFactory = globalThis.indexedDB,
): Promise<{ checkpoint: StoredDuctSolverCheckpoint | null; accessible: boolean }> {
  return new Promise(resolve => {
    try {
      if (!factory) { resolve({ checkpoint: null, accessible: false }); return; }
      const request = factory.open(DUCT_SOLVER_CHECKPOINT_DB, 1);
      let openWasBlocked = false;
      request.onerror = () => resolve({ checkpoint: null, accessible: false });
      request.onblocked = () => { openWasBlocked = true; resolve({ checkpoint: null, accessible: false }); };
      request.onsuccess = () => {
        const db = request.result;
        if (openWasBlocked) { db.close(); return; }
        try {
          if (!db.objectStoreNames.contains(DUCT_SOLVER_CHECKPOINT_STORE)) {
            db.close();
            resolve({ checkpoint: null, accessible: true });
            return;
          }
          const transaction = db.transaction(DUCT_SOLVER_CHECKPOINT_STORE, 'readonly');
          const getRequest = transaction.objectStore(DUCT_SOLVER_CHECKPOINT_STORE).getAll();
          getRequest.onsuccess = () => {
            const matches = (getRequest.result as StoredDuctSolverCheckpoint[])
              .filter(record => isValidStoredCheckpointRecord(record) &&
                Date.parse(record.startedAt) === Date.parse(startedAt) && record.buildId === buildId)
              .sort((a, b) => Date.parse(b.savedAt) - Date.parse(a.savedAt));
            db.close();
            resolve({ checkpoint: matches[0] ?? null, accessible: true });
          };
          getRequest.onerror = () => { db.close(); resolve({ checkpoint: null, accessible: false }); };
        } catch {
          db.close();
          resolve({ checkpoint: null, accessible: false });
        }
      };
    } catch {
      resolve({ checkpoint: null, accessible: false });
    }
  });
}
