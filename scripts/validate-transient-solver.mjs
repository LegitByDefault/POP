import { createServer } from 'vite';

const server = await createServer({
  configFile: './vite.config.ts',
  server: { middlewareMode: true },
  optimizeDeps: { noDiscovery: true, include: [], entries: [] },
  appType: 'custom',
});

try {
  const { validateTransientTetraEuler } = await server.ssrLoadModule('/src/physics/transientTetraEuler.ts');
  const {
    validateTetraViscousFaceAssembly3D,
    validateTetraWallGradientStencils3D,
    validateTetraCellGradientStencils3D,
  } = await server.ssrLoadModule('/src/physics/tetraNavierStokes.ts');
  const { diagnoseRectangularDuctGradientStencil3D, validateRectangularDuctProfileDerivativeSampling3D, validateRectangularDuctPressureFit3D } = await server.ssrLoadModule('/src/physics/rectangularDuctSolverBenchmark3D.ts');
  const derivativeSampling = validateRectangularDuctProfileDerivativeSampling3D();
  for (const check of derivativeSampling.checks) {
    process.stdout.write(`[${check.passed ? 'PASS' : 'FAIL'}] Wall-safe rectangular-duct profile derivative: ${check.name} — value=${check.value} 1/s\\n`);
  }
  if (!derivativeSampling.passed) process.exitCode = 1;
  const pressureFit = validateRectangularDuctPressureFit3D();
  for (const check of pressureFit.checks) {
    process.stdout.write(`[${check.passed ? 'PASS' : 'FAIL'}] Rectangular-duct pressure fit: ${check.name} — value=${check.value}, limit=${check.limit}\\n`);
  }
  process.stdout.write(`Rectangular-duct pressure-fit regression: ${pressureFit.passed ? 'PASS' : 'FAIL'} · ${pressureFit.checks.filter(check => check.passed).length}/${pressureFit.checks.length} checks\\n`);
  if (!pressureFit.passed) process.exitCode = 1;
  for (const cellsPerAxis of [2, 4, 6]) {
    const diagnostic = diagnoseRectangularDuctGradientStencil3D(cellsPerAxis);
    const finite = [
      diagnostic.relativeL2Error,
      diagnostic.twoRingRelativeL2Error,
      diagnostic.twoRingQuadraticRelativeL2Error,
      diagnostic.twoRingQuadraticRankDeficientCellCount,
      diagnostic.threeRingRelativeL2Error,
      diagnostic.maximumAbsoluteErrorPerS,
      diagnostic.wallNormalGradientRelativeL2Error,
      diagnostic.reconstructedWallNormalGradientRelativeL2Error,
      diagnostic.maximumWallNormalGradientErrorPerS,
      diagnostic.maximumReconstructedWallNormalGradientErrorPerS,
      diagnostic.interiorFaceViscousFluxRelativeL2Error,
      diagnostic.weightedInteriorFaceViscousFluxRelativeL2Error,
      diagnostic.minimumInteriorFaceDistanceRatio,
      diagnostic.maximumInteriorFaceDistanceRatio,
      diagnostic.correctedInteriorFaceViscousFluxRelativeL2Error,
      diagnostic.maximumInteriorFaceViscousFluxErrorPa,
      diagnostic.productionCellViscousDivergenceRelativeL2Error,
      diagnostic.twoRingCellViscousDivergenceRelativeL2Error,
      diagnostic.threeRingCellViscousDivergenceRelativeL2Error,
      diagnostic.exactFaceQuadratureDivergenceRelativeL2Error,
      diagnostic.productionWallViscousTractionRelativeL2Error,
      diagnostic.productionAxialFaceViscousTractionRmsPa,
      diagnostic.maximumProductionAxialFaceViscousTractionPa,
      diagnostic.interiorStencilSampleCountMin,
      diagnostic.interiorStencilSampleCountMean,
      diagnostic.interiorStencilSampleCountMax,
      diagnostic.twoRingInteriorStencilSampleCountMin,
      diagnostic.twoRingInteriorStencilSampleCountMean,
      diagnostic.twoRingInteriorStencilSampleCountMax,
      diagnostic.twoRingInteriorStencilConditionNumberMax,
      diagnostic.interiorStencilConditionNumberMax,
      diagnostic.wallAdjacentStencilCount,
      diagnostic.wallAdjacentStencilSampleCountMean,
      diagnostic.wallAdjacentStencilConditionNumberMax,
      diagnostic.nonWallInteriorStencilSampleCountMean,
      diagnostic.nonWallInteriorStencilConditionNumberMax,
      diagnostic.wallFaceViscousDivergenceErrorRelativeL2,
      diagnostic.interiorFaceViscousDivergenceErrorRelativeL2,
      diagnostic.axialFaceViscousDivergenceErrorRelativeL2,
      diagnostic.crossSectionFaceViscousDivergenceErrorRelativeL2,
      diagnostic.inletOutletFaceViscousDivergenceErrorRelativeL2,
      diagnostic.wallYFaceViscousDivergenceErrorRelativeL2,
      diagnostic.wallZFaceViscousDivergenceErrorRelativeL2,
      diagnostic.crossSectionYFaceViscousDivergenceErrorRelativeL2,
      diagnostic.crossSectionZFaceViscousDivergenceErrorRelativeL2,
      diagnostic.wallYFaceTractionRelativeL2Error,
      diagnostic.wallZFaceTractionRelativeL2Error,
      diagnostic.interiorYFaceTractionRelativeL2Error,
      diagnostic.interiorZFaceTractionRelativeL2Error,
      ...diagnostic.weightingRelativeL2Errors.flatMap(item => [item.oneRing, item.twoRing, item.threeRing]),
    ].every(Number.isFinite);
    process.stdout.write(
      `[STENCIL ${finite ? 'MEASURED' : 'INVALID'}] ${diagnostic.cellsPerAxis}×${diagnostic.cellsPerAxis} cross-section · ${diagnostic.tetrahedra} tets · 1-ring L2=${diagnostic.relativeL2Error} · 2-ring L2=${diagnostic.twoRingRelativeL2Error} · 2-ring quadratic L2=${diagnostic.twoRingQuadraticRelativeL2Error} (rank-deficient cells=${diagnostic.twoRingQuadraticRankDeficientCellCount}) · 3-ring L2=${diagnostic.threeRingRelativeL2Error} · max abs error=${diagnostic.maximumAbsoluteErrorPerS} 1/s · enforced wall-normal L2=${diagnostic.wallNormalGradientRelativeL2Error} · raw reconstructed wall-normal L2=${diagnostic.reconstructedWallNormalGradientRelativeL2Error} · enforced max=${diagnostic.maximumWallNormalGradientErrorPerS} 1/s · reconstructed max=${diagnostic.maximumReconstructedWallNormalGradientErrorPerS} 1/s · interior face viscous L2 arithmetic/face-distance-weighted/jump-corrected=${diagnostic.interiorFaceViscousFluxRelativeL2Error}/${diagnostic.weightedInteriorFaceViscousFluxRelativeL2Error}/${diagnostic.correctedInteriorFaceViscousFluxRelativeL2Error} · centroid-to-face distance ratio min/max=${diagnostic.minimumInteriorFaceDistanceRatio}/${diagnostic.maximumInteriorFaceDistanceRatio} · max face error=${diagnostic.maximumInteriorFaceViscousFluxErrorPa} Pa · cell-divergence L2 one/two/three-ring=${diagnostic.productionCellViscousDivergenceRelativeL2Error}/${diagnostic.twoRingCellViscousDivergenceRelativeL2Error}/${diagnostic.threeRingCellViscousDivergenceRelativeL2Error} · exact-face quadrature L2=${diagnostic.exactFaceQuadratureDivergenceRelativeL2Error} · production wall-traction L2=${diagnostic.productionWallViscousTractionRelativeL2Error} · axial-face traction RMS/max=${diagnostic.productionAxialFaceViscousTractionRmsPa}/${diagnostic.maximumProductionAxialFaceViscousTractionPa} Pa · face-group divergence error wall/interior/axial/cross-section/inlet-outlet=${diagnostic.wallFaceViscousDivergenceErrorRelativeL2}/${diagnostic.interiorFaceViscousDivergenceErrorRelativeL2}/${diagnostic.axialFaceViscousDivergenceErrorRelativeL2}/${diagnostic.crossSectionFaceViscousDivergenceErrorRelativeL2}/${diagnostic.inletOutletFaceViscousDivergenceErrorRelativeL2} · wall-y/z=${diagnostic.wallYFaceViscousDivergenceErrorRelativeL2}/${diagnostic.wallZFaceViscousDivergenceErrorRelativeL2} · cross-section-y/z=${diagnostic.crossSectionYFaceViscousDivergenceErrorRelativeL2}/${diagnostic.crossSectionZFaceViscousDivergenceErrorRelativeL2} · directional traction wall-y/z=${diagnostic.wallYFaceTractionRelativeL2Error}/${diagnostic.wallZFaceTractionRelativeL2Error} interior-y/z=${diagnostic.interiorYFaceTractionRelativeL2Error}/${diagnostic.interiorZFaceTractionRelativeL2Error} · stencil samples min/mean/max=${diagnostic.interiorStencilSampleCountMin}/${diagnostic.interiorStencilSampleCountMean.toFixed(2)}/${diagnostic.interiorStencilSampleCountMax} · stencil geometry condition max=${diagnostic.interiorStencilConditionNumberMax} · two-ring samples min/mean/max/condition=${diagnostic.twoRingInteriorStencilSampleCountMin}/${diagnostic.twoRingInteriorStencilSampleCountMean.toFixed(2)}/${diagnostic.twoRingInteriorStencilSampleCountMax}/${diagnostic.twoRingInteriorStencilConditionNumberMax} · wall-adjacent count/mean samples/condition=${diagnostic.wallAdjacentStencilCount}/${diagnostic.wallAdjacentStencilSampleCountMean.toFixed(2)}/${diagnostic.wallAdjacentStencilConditionNumberMax} · non-wall mean samples/condition=${diagnostic.nonWallInteriorStencilSampleCountMean.toFixed(2)}/${diagnostic.nonWallInteriorStencilConditionNumberMax} · weighting=${diagnostic.weightingRelativeL2Errors.map(item => `p${item.distanceWeightPower}:${item.oneRing.toFixed(4)}/${item.twoRing.toFixed(4)}/${item.threeRing.toFixed(4)}`).join(',')}\n`,
    );
    if (!finite) process.exitCode = 1;
  }
  for (const [label, result] of [
    ['Tetrahedral viscous face assembly', validateTetraViscousFaceAssembly3D()],
    ['Tetrahedral wall-gradient ghost states', validateTetraWallGradientStencils3D()],
    ['Tetrahedral cell-gradient stencil construction', validateTetraCellGradientStencils3D()],
  ]) {
    for (const check of result.checks) {
      process.stdout.write(`[${check.passed ? 'PASS' : 'FAIL'}] ${label}: ${check.name} — value=${check.value}, limit=${check.limit}\\n`);
    }
    process.stdout.write(`${label}: ${result.passed ? 'PASS' : 'FAIL'} · ${result.checks.filter(check => check.passed).length}/${result.checks.length} checks\\n`);
    if (!result.passed) process.exitCode = 1;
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
