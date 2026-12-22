import assert from 'node:assert/strict';
import { createServer } from 'vite';
import { indexedDB } from 'fake-indexeddb';

globalThis.indexedDB = indexedDB;

const server = await createServer({ server: { middlewareMode: true }, appType: 'custom' });
try {
  const recovery = await server.ssrLoadModule('/src/ductBenchmarkRecovery.ts');
  const { isValidDuctSolverCheckpoint, readDuctSolverCheckpoint, saveDuctSolverCheckpoint } = recovery;
  const makeCheckpoint = (steps, timeS = steps / 1000000) => ({
    runSignature: 'integration-test-run-signature',
    timeS,
    steps,
    cellStates: [{ densityKgM3: 1.2, velocityMps: [0, 0, 0], pressurePa: 101325 }],
    nextSampleIndex: 0,
    completedSamples: [],
    netBoundaryMassOutflowKg: 0,
    netBoundaryEnergyOutflowJ: 0,
    integratedBoundaryEnergyOutflowJ: {},
    integratedBoundaryPressureWorkJ: {},
    integratedBoundaryAdvectedInternalEnergyJ: {},
    integratedBoundaryAdvectedKineticEnergyJ: {},
    integratedBoundaryVolumeFluxM3: {},
    integratedBoundaryMassOutflowKg: {},
    maximumWaveSpeedMps: 340,
    maximumViscousMomentumFluxMagnitude: 0,
    minimumViscousTimeStepS: Number.POSITIVE_INFINITY,
  });
  const makeRecord = (startedAt, stageId, steps, savedAt = startedAt) => ({
    buildId: 'integration-test-worker-v1',
    startedAt,
    stageId,
    savedAt,
    checkpoint: makeCheckpoint(steps),
  });

  const first = makeRecord('2026-12-21T10:00:00.000Z', 'mesh-2', 1000, '2026-12-21T10:00:01.000Z');
  assert.equal(isValidDuctSolverCheckpoint(first.checkpoint), true, 'valid solver checkpoint should pass schema validation');
  assert.equal(await saveDuctSolverCheckpoint(first), true, 'first checkpoint should commit to IndexedDB');

  const restored = await readDuctSolverCheckpoint(first.startedAt, first.buildId);
  assert.equal(restored.accessible, true, 'checkpoint database should be readable');
  assert.equal(restored.checkpoint?.checkpoint.steps, 1000, 'saved solver step count should survive a database read');
  assert.equal(restored.checkpoint?.stageId, 'mesh-2', 'saved stage identity should survive a database read');

  const wrongRun = await readDuctSolverCheckpoint('2026-12-21T11:00:00.000Z', first.buildId);
  assert.equal(wrongRun.checkpoint, null, 'checkpoint from another run must not be selected');
  const wrongBuild = await readDuctSolverCheckpoint(first.startedAt, 'different-worker-build');
  assert.equal(wrongBuild.checkpoint, null, 'checkpoint from another worker build must not be selected');

  const olderSameRun = makeRecord(first.startedAt, 'mesh-2', 500, '2026-12-21T10:00:02.000Z');
  assert.equal(await saveDuctSolverCheckpoint(olderSameRun), true, 'stale checkpoint write should complete without replacing newer data');
  const afterStaleWrite = await readDuctSolverCheckpoint(first.startedAt, first.buildId);
  assert.equal(afterStaleWrite.checkpoint?.checkpoint.steps, 1000, 'older same-run step count must not replace newer data');

  const laterRun = makeRecord('2026-12-21T11:00:00.000Z', 'mesh-2', 250, '2026-12-21T11:00:01.000Z');
  assert.equal(await saveDuctSolverCheckpoint(laterRun), true, 'newer run should replace the prior stage record');
  const oldRunAfterReplacement = await readDuctSolverCheckpoint(first.startedAt, first.buildId);
  assert.equal(oldRunAfterReplacement.checkpoint, null, 'prior run must not recover a checkpoint overwritten by a newer run');
  const newRun = await readDuctSolverCheckpoint(laterRun.startedAt, laterRun.buildId);
  assert.equal(newRun.checkpoint?.checkpoint.steps, 250, 'newer run checkpoint should be recoverable');

  const otherStage = makeRecord(laterRun.startedAt, 'mesh-4', 800, '2026-12-21T11:00:02.000Z');
  assert.equal(await saveDuctSolverCheckpoint(otherStage), true, 'a separate solver stage should persist independently');
  const newestStage = await readDuctSolverCheckpoint(laterRun.startedAt, laterRun.buildId);
  assert.equal(newestStage.checkpoint?.stageId, 'mesh-4', 'latest saved stage should be selected for recovery');

  const offsetNewestStage = makeRecord(
    laterRun.startedAt, 'mesh-6', 1200, '2026-12-21T06:00:03.000-05:00',
  );
  assert.equal(await saveDuctSolverCheckpoint(offsetNewestStage), true, 'stage checkpoint with UTC offset should persist');
  const offsetSelectedStage = await readDuctSolverCheckpoint(laterRun.startedAt, laterRun.buildId);
  assert.equal(offsetSelectedStage.checkpoint?.stageId, 'mesh-6', 'recovery stage selection must compare saved timestamp instants, not lexical strings');

  const malformed = makeRecord('2026-12-21T12:00:00.000Z', 'mesh-2', 10);
  malformed.checkpoint.cellStates[0].densityKgM3 = -1;
  assert.equal(isValidDuctSolverCheckpoint(malformed.checkpoint), false, 'nonphysical checkpoint state should fail validation');
  assert.equal(await saveDuctSolverCheckpoint(malformed), false, 'malformed checkpoint must not be persisted');

  // Timestamp strings can be lexically ordered differently from their
  // represented instants when UTC offsets differ. The newest real run must win.
  const laterInstant = makeRecord(
    '2026-12-21T10:00:00.000-05:00', 'mesh-6', 900,
    '2026-12-21T10:00:01.000-05:00',
  );
  const earlierInstant = makeRecord(
    '2026-12-21T14:00:00.000Z', 'mesh-6', 700,
    '2026-12-21T14:00:02.000Z',
  );
  assert.equal(await saveDuctSolverCheckpoint(laterInstant), true, 'later offset timestamp should persist');
  assert.equal(await saveDuctSolverCheckpoint(earlierInstant), true, 'older offset timestamp write should complete without replacing newer data');
  const offsetOrdered = await readDuctSolverCheckpoint(laterInstant.startedAt, laterInstant.buildId);
  assert.equal(offsetOrdered.checkpoint?.checkpoint.steps, 900, 'run ordering must compare timestamp instants rather than lexical strings');

  const equivalentRunStart = '2026-12-21T10:00:00.000-05:00';
  const equivalentRunLatest = makeRecord(equivalentRunStart, 'mesh-4', 800, '2026-12-21T10:00:01.000-05:00');
  const equivalentRunStale = makeRecord('2026-12-21T15:00:00.000Z', 'mesh-4', 600, '2026-12-21T15:00:02.000Z');
  equivalentRunStale.buildId = equivalentRunLatest.buildId;
  assert.equal(await saveDuctSolverCheckpoint(equivalentRunLatest), true, 'offset-form run timestamp should persist');
  assert.equal(await saveDuctSolverCheckpoint(equivalentRunStale), true, 'equivalent-instant stale write should complete');
  const equivalentRunRead = await readDuctSolverCheckpoint(equivalentRunStart, equivalentRunLatest.buildId);
  assert.equal(equivalentRunRead.checkpoint?.checkpoint.steps, 800, 'equivalent timestamp offsets must identify the same run and preserve its newer steps');
  const equivalentRunReadUtc = await readDuctSolverCheckpoint('2026-12-21T15:00:00.000Z', equivalentRunLatest.buildId);
  assert.equal(equivalentRunReadUtc.checkpoint?.checkpoint.steps, 800, 'recovery lookup must match equivalent run-start instants across UTC offsets');

  const sameInstant = '2026-12-21T15:00:00.000Z';
  const laterSavedAt = makeRecord(
    sameInstant, 'timestep-0.18', 100, '2026-12-21T10:30:00.000-05:00',
  );
  laterSavedAt.buildId = 'offset-build-later';
  const earlierSavedAt = makeRecord(
    sameInstant, 'timestep-0.18', 200, '2026-12-21T15:00:02.000Z',
  );
  earlierSavedAt.buildId = 'offset-build-earlier';
  assert.equal(await saveDuctSolverCheckpoint(laterSavedAt), true, 'later saved-at instant should persist');
  assert.equal(await saveDuctSolverCheckpoint(earlierSavedAt), true, 'earlier saved-at instant must not replace later record');
  const savedAtOrdered = await readDuctSolverCheckpoint(sameInstant, 'offset-build-later');
  assert.equal(savedAtOrdered.checkpoint?.checkpoint.steps, 100, 'saved-at ordering must compare timestamp instants rather than lexical strings');

  const sampledCheckpoint = makeCheckpoint(50, 0.01);
  sampledCheckpoint.nextSampleIndex = 2;
  sampledCheckpoint.completedSamples = [
    { timeS: 0.004, cellStates: [{ densityKgM3: 1.2, velocityMps: [0, 0, 0], pressurePa: 101325 }] },
    { timeS: 0.008, cellStates: [{ densityKgM3: 1.2, velocityMps: [0.1, 0, 0], pressurePa: 101325 }] },
  ];
  assert.equal(isValidDuctSolverCheckpoint(sampledCheckpoint), true, 'ordered samples within checkpoint time should be valid');
  const invalidSampleTimelines = [
    { ...sampledCheckpoint, completedSamples: [{ ...sampledCheckpoint.completedSamples[0], timeS: -0.001 }, sampledCheckpoint.completedSamples[1]] },
    { ...sampledCheckpoint, completedSamples: [sampledCheckpoint.completedSamples[0], { ...sampledCheckpoint.completedSamples[1], timeS: 0.011 }] },
    { ...sampledCheckpoint, completedSamples: [sampledCheckpoint.completedSamples[1], sampledCheckpoint.completedSamples[0]] },
  ];
  for (const checkpoint of invalidSampleTimelines) {
    assert.equal(isValidDuctSolverCheckpoint(checkpoint), false, 'negative, future, or out-of-order sample times must be rejected');
  }

  const invalidMetadata = [
    { ...makeRecord('2026-12-21T13:00:00.000Z', 'mesh-2', 20), buildId: '   ' },
    { ...makeRecord('not-a-date', 'mesh-2', 20), savedAt: '2026-12-21T13:00:01.000Z' },
    { ...makeRecord('2026-12-21T13:00:00.000Z', 'mesh-2', 20), savedAt: '2026-12-21T12:59:59.000Z' },
    { ...makeRecord('2026-12-21T13:00:00.000Z', 'unknown-stage', 20) },
  ];
  for (const record of invalidMetadata) {
    assert.equal(await saveDuctSolverCheckpoint(record), false, 'invalid checkpoint run metadata must not be persisted');
  }

  process.stdout.write('Duct checkpoint IndexedDB integration: PASS · write/read, run/build isolation, stale-write ordering, stage selection, and malformed-state rejection.\\n');
} finally {
  await server.close();
}
