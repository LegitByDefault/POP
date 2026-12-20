export type Vector3M = [number, number, number];

export type TetraScalarGradientResult3D = {
  gradientsPerM: Vector3M[];
  maximumConditionPivotRatio: number;
};

/**
 * Reconstruct a cell-centred scalar gradient from an explicitly supplied
 * neighbor stencil. The weighted least-squares system is solved with pivoted
 * Gaussian elimination; rank-deficient stencils are rejected.
 *
 * This geometry-only utility is suitable for reconstructing the gradient of
 * cell divergence once a caller has obtained a conservative divergence field.
 */
export function reconstructTetraCellScalarGradients3D(
  cellCentersM: Vector3M[],
  scalarValues: number[],
  cellNeighborIndices: number[][],
): TetraScalarGradientResult3D {
  const count = cellCentersM.length;
  if (!count || scalarValues.length !== count || cellNeighborIndices.length !== count ||
      cellCentersM.some(point => !Array.isArray(point) || point.length !== 3 || !point.every(Number.isFinite)) ||
      !scalarValues.every(Number.isFinite)) {
    throw new RangeError('Scalar-gradient reconstruction requires matching finite cell centers and scalar values.');
  }

  const gradientsPerM: Vector3M[] = [];
  let maximumConditionPivotRatio = 0;
  for (let cell = 0; cell < count; cell++) {
    const neighbors = cellNeighborIndices[cell];
    if (!Array.isArray(neighbors) || neighbors.length < 3 ||
        new Set(neighbors).size !== neighbors.length ||
        neighbors.some(index => !Number.isInteger(index) || index < 0 || index >= count || index === cell)) {
      throw new RangeError('Scalar-gradient reconstruction requires at least three distinct valid neighbors for cell ' + cell + '.');
    }
    const normal = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    const rhs = [0, 0, 0];
    for (const neighbor of neighbors) {
      const delta = cellCentersM[neighbor].map((value, axis) => value - cellCentersM[cell][axis]);
      const distanceSquared = delta.reduce((sum, value) => sum + value * value, 0);
      if (!(distanceSquared > 0) || !Number.isFinite(distanceSquared)) {
        throw new RangeError('Scalar-gradient neighbor centers must be distinct and finite.');
      }
      const weight = 1 / distanceSquared;
      const difference = scalarValues[neighbor] - scalarValues[cell];
      for (let i = 0; i < 3; i++) {
        rhs[i] += weight * delta[i] * difference;
        for (let j = 0; j < 3; j++) normal[i][j] += weight * delta[i] * delta[j];
      }
    }
    const augmented = normal.map((row, index) => [...row, rhs[index]]);
    let largestPivot = 0;
    let smallestPivot = Number.POSITIVE_INFINITY;
    for (let column = 0; column < 3; column++) {
      let pivotRow = column;
      for (let row = column + 1; row < 3; row++) {
        if (Math.abs(augmented[row][column]) > Math.abs(augmented[pivotRow][column])) pivotRow = row;
      }
      const pivot = Math.abs(augmented[pivotRow][column]);
      const matrixScale = Math.max(...normal.flat().map(Math.abs));
      if (!(pivot > 1e-12 * matrixScale) || !Number.isFinite(pivot)) {
        throw new Error('Scalar-gradient stencil is rank-deficient or ill-conditioned for cell ' + cell + '.');
      }
      [augmented[column], augmented[pivotRow]] = [augmented[pivotRow], augmented[column]];
      const diagonal = augmented[column][column];
      largestPivot = Math.max(largestPivot, Math.abs(diagonal));
      smallestPivot = Math.min(smallestPivot, Math.abs(diagonal));
      for (let j = column; j < 4; j++) augmented[column][j] /= diagonal;
      for (let row = 0; row < 3; row++) {
        if (row === column) continue;
        const factor = augmented[row][column];
        for (let j = column; j < 4; j++) augmented[row][j] -= factor * augmented[column][j];
      }
    }
    const gradient: Vector3M = [augmented[0][3], augmented[1][3], augmented[2][3]];
    if (!gradient.every(Number.isFinite)) throw new Error('Scalar-gradient reconstruction produced non-finite values.');
    gradientsPerM.push(gradient);
    maximumConditionPivotRatio = Math.max(maximumConditionPivotRatio, largestPivot / smallestPivot);
  }
  return { gradientsPerM, maximumConditionPivotRatio };
}

/** Manufactured affine-field recovery and rank-deficiency rejection checks. */
export function validateTetraCellScalarGradient3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const centers: Vector3M[] = [
    [0, 0, 0], [1, 0, 0], [0, 2, 0], [0, 0, 3], [1, 1, 1],
  ];
  const exact: Vector3M = [2.5, -1.25, 0.75];
  const values = centers.map(point => 4 + point.reduce((sum, value, axis) => sum + exact[axis] * value, 0));
  const neighbors = centers.map((_, cell) => centers.map((__, index) => index).filter(index => index !== cell));
  const recovered = reconstructTetraCellScalarGradients3D(centers, values, neighbors);
  const error = Math.max(...recovered.gradientsPerM.map(gradient =>
    Math.hypot(...gradient.map((value, axis) => value - exact[axis]))));
  const rankDeficientRejected = (() => {
    try {
      reconstructTetraCellScalarGradients3D(
        [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]],
        [0, 1, 2, 3],
        [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]],
      );
      return false;
    } catch { return true; }
  })();
  const checks = [
    { name: 'Affine scalar gradients are exactly recovered on full-rank cell stencils', passed: error < 1e-10, value: error, limit: 1e-10 },
    { name: 'Rank-deficient scalar-gradient stencils are rejected', passed: rankDeficientRejected, value: rankDeficientRejected ? 0 : 1, limit: 0 },
    { name: 'Scalar-gradient reconstruction reports finite conditioning', passed: Number.isFinite(recovered.maximumConditionPivotRatio), value: recovered.maximumConditionPivotRatio, limit: Number.MAX_VALUE },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
