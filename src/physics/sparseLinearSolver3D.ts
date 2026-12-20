/**
 * Deterministic sparse linear algebra for tetrahedral finite-volume kernels.
 *
 * The pressure-correction operator is symmetric positive definite after its
 * pressure reference/boundary constraints are applied. This CSR/Jacobi-PCG
 * kernel deliberately verifies those assumptions instead of silently
 * continuing through a singular or non-symmetric system.
 */
export type CsrMatrix3D = {
  size: number;
  rowOffsets: Int32Array;
  columnIndices: Int32Array;
  values: Float64Array;
};

export type PcgOptions3D = {
  relativeTolerance?: number;
  absoluteTolerance?: number;
  maximumIterations?: number;
};

export type PcgResult3D = {
  converged: boolean;
  solution: Float64Array;
  iterations: number;
  initialResidualNorm: number;
  residualNorm: number;
  relativeResidual: number;
};

const dot = (a: Float64Array, b: Float64Array): number => {
  let sum = 0;
  for (let i = 0; i < a.length; i++) sum += a[i] * b[i];
  return sum;
};

function validateCsr(matrix: CsrMatrix3D): void {
  const { size, rowOffsets, columnIndices, values } = matrix;
  if (!Number.isInteger(size) || size < 1 ||
      rowOffsets.length !== size + 1 ||
      columnIndices.length !== values.length ||
      rowOffsets[0] !== 0 ||
      rowOffsets[size] !== values.length) {
    throw new RangeError('CSR matrix dimensions or row offsets are invalid.');
  }
  for (let row = 0; row < size; row++) {
    if (!Number.isInteger(rowOffsets[row]) || !Number.isInteger(rowOffsets[row + 1]) ||
        rowOffsets[row] < 0 || rowOffsets[row + 1] > values.length ||
        rowOffsets[row] > rowOffsets[row + 1]) {
      throw new RangeError('CSR row offsets must be integer, monotone, and within the nonzero array.');
    }
    let previousColumn = -1;
    for (let k = rowOffsets[row]; k < rowOffsets[row + 1]; k++) {
      const column = columnIndices[k];
      if (!Number.isInteger(column) || column < 0 || column >= size || column <= previousColumn ||
          !Number.isFinite(values[k])) {
        throw new RangeError('CSR columns must be sorted, unique, in range, and have finite coefficients.');
      }
      previousColumn = column;
    }
  }
}

function multiplyCsr(matrix: CsrMatrix3D, x: Float64Array): Float64Array {
  const result = new Float64Array(matrix.size);
  for (let row = 0; row < matrix.size; row++) {
    let sum = 0;
    for (let k = matrix.rowOffsets[row]; k < matrix.rowOffsets[row + 1]; k++) {
      sum += matrix.values[k] * x[matrix.columnIndices[k]];
    }
    result[row] = sum;
  }
  return result;
}

/**
 * Jacobi-preconditioned conjugate gradient for a symmetric positive-definite
 * CSR matrix. Symmetry is checked explicitly (including structural zeros);
 * callers must eliminate the pressure nullspace before invoking this solver.
 */
export function solveCsrPcg3D(
  matrix: CsrMatrix3D,
  rightHandSide: ArrayLike<number>,
  options: PcgOptions3D = {},
): PcgResult3D {
  validateCsr(matrix);
  const n = matrix.size;
  if (rightHandSide.length !== n || Array.from(rightHandSide).some(value => !Number.isFinite(value))) {
    throw new RangeError('PCG right-hand side must contain one finite value per matrix row.');
  }
  const relativeTolerance = options.relativeTolerance ?? 1e-10;
  const absoluteTolerance = options.absoluteTolerance ?? 1e-14;
  const maximumIterations = options.maximumIterations ?? Math.max(100, 10 * n);
  if (!Number.isFinite(relativeTolerance) || relativeTolerance <= 0 ||
      !Number.isFinite(absoluteTolerance) || absoluteTolerance < 0 ||
      !Number.isInteger(maximumIterations) || maximumIterations < 1) {
    throw new RangeError('PCG tolerances and iteration limit are invalid.');
  }

  const positions = Array.from({ length: n }, () => new Map<number, number>());
  const diagonal = new Float64Array(n);
  for (let row = 0; row < n; row++) {
    for (let k = matrix.rowOffsets[row]; k < matrix.rowOffsets[row + 1]; k++) {
      positions[row].set(matrix.columnIndices[k], matrix.values[k]);
      if (matrix.columnIndices[k] === row) diagonal[row] = matrix.values[k];
    }
  }
  for (let row = 0; row < n; row++) {
    if (!(diagonal[row] > 0) || !Number.isFinite(diagonal[row])) {
      throw new RangeError('PCG requires a strictly positive finite diagonal; pressure reference constraints may be missing.');
    }
    for (const [column, value] of positions[row]) {
      const reverse = positions[column].get(row);
      const scale = Math.max(Number.MIN_VALUE, Math.abs(value), Math.abs(reverse ?? 0));
      if (reverse === undefined || Math.abs(value - reverse) > 1e-12 * scale) {
        throw new RangeError('PCG requires a structurally symmetric matrix with matching coefficients.');
      }
    }
  }

  const b = Float64Array.from(rightHandSide);
  const x = new Float64Array(n);
  const r = b.slice();
  const z = new Float64Array(n);
  const p = new Float64Array(n);
  const initialResidualNorm = Math.sqrt(dot(r, r));
  let residualNorm = initialResidualNorm;
  const threshold = Math.max(absoluteTolerance, relativeTolerance * initialResidualNorm);
  if (residualNorm <= threshold) {
    return { converged: true, solution: x, iterations: 0, initialResidualNorm, residualNorm, relativeResidual: 0 };
  }
  for (let i = 0; i < n; i++) z[i] = r[i] / diagonal[i];
  p.set(z);
  let rz = dot(r, z);
  if (!(rz > 0) || !Number.isFinite(rz)) throw new Error('PCG preconditioned residual is not positive; matrix is not positive definite.');

  for (let iteration = 1; iteration <= maximumIterations; iteration++) {
    const ap = multiplyCsr(matrix, p);
    const denominator = dot(p, ap);
    if (!(denominator > 0) || !Number.isFinite(denominator)) {
      throw new Error('PCG encountered non-positive curvature; matrix is not positive definite.');
    }
    const alpha = rz / denominator;
    for (let i = 0; i < n; i++) {
      x[i] += alpha * p[i];
      r[i] -= alpha * ap[i];
    }
    residualNorm = Math.sqrt(dot(r, r));
    if (!Number.isFinite(residualNorm)) throw new Error('PCG residual became non-finite.');
    if (residualNorm <= threshold) {
      // Recursive CG residuals can drift from b-Ax after many iterations.
      // Confirm convergence with a freshly evaluated true residual before
      // reporting a successful pressure-system solve.
      const ax = multiplyCsr(matrix, x);
      let trueResidualSquared = 0;
      for (let i = 0; i < n; i++) {
        r[i] = b[i] - ax[i];
        trueResidualSquared += r[i] * r[i];
      }
      residualNorm = Math.sqrt(trueResidualSquared);
      if (residualNorm <= threshold) {
        return { converged: true, solution: x, iterations: iteration, initialResidualNorm, residualNorm, relativeResidual: initialResidualNorm > 0 ? residualNorm / initialResidualNorm : 0 };
      }
      // Restart from the true residual if the recurrence understated error.
      for (let i = 0; i < n; i++) z[i] = r[i] / diagonal[i];
      p.set(z);
      rz = dot(r, z);
      if (!(rz > 0) || !Number.isFinite(rz)) throw new Error('PCG true residual lost positive definiteness.');
      continue;
    }
    for (let i = 0; i < n; i++) z[i] = r[i] / diagonal[i];
    const nextRz = dot(r, z);
    if (!(nextRz > 0) || !Number.isFinite(nextRz)) throw new Error('PCG preconditioned residual lost positive definiteness.');
    const beta = nextRz / rz;
    for (let i = 0; i < n; i++) p[i] = z[i] + beta * p[i];
    rz = nextRz;
  }
  const finalAx = multiplyCsr(matrix, x);
  let finalResidualSquared = 0;
  for (let i = 0; i < n; i++) finalResidualSquared += (b[i] - finalAx[i]) ** 2;
  residualNorm = Math.sqrt(finalResidualSquared);
  return { converged: false, solution: x, iterations: maximumIterations, initialResidualNorm, residualNorm, relativeResidual: initialResidualNorm > 0 ? residualNorm / initialResidualNorm : 0 };
}

/** Manufactured algebraic checks for the sparse pressure-system linear kernel. */
export function validateCsrPcg3D(): {
  passed: boolean;
  checks: { name: string; passed: boolean; value: number; limit: number }[];
} {
  const matrix: CsrMatrix3D = {
    size: 3,
    rowOffsets: Int32Array.from([0, 2, 5, 7]),
    columnIndices: Int32Array.from([0, 1, 0, 1, 2, 1, 2]),
    values: Float64Array.from([2, -1, -1, 2, -1, -1, 2]),
  };
  const expected = Float64Array.from([1, 2, 3]);
  const rhs = Float64Array.from([0, 0, 4]);
  const solved = solveCsrPcg3D(matrix, rhs, { relativeTolerance: 1e-12, absoluteTolerance: 1e-14, maximumIterations: 20 });
  const solutionError = Math.max(...solved.solution.map((value, index) => Math.abs(value - expected[index])));
  const zero = solveCsrPcg3D(matrix, [0, 0, 0]);
  const nonsymmetricRejected = (() => {
    try {
      solveCsrPcg3D({ size: 2, rowOffsets: Int32Array.from([0, 2, 3]), columnIndices: Int32Array.from([0, 1, 1]), values: Float64Array.from([2, -1, 2]) }, [1, -1]);
      return false;
    } catch { return true; }
  })();
  const indefiniteRejected = (() => {
    try {
      solveCsrPcg3D({ size: 2, rowOffsets: Int32Array.from([0, 2, 4]), columnIndices: Int32Array.from([0, 1, 0, 1]), values: Float64Array.from([1, 2, 2, 1]) }, [1, -1]);
      return false;
    } catch { return true; }
  })();
  const checks = [
    { name: 'Manufactured SPD tridiagonal system converges to its exact solution', passed: solved.converged && solutionError < 1e-10, value: solutionError, limit: 1e-10 },
    { name: 'Reported residual satisfies the requested relative tolerance', passed: solved.converged && solved.relativeResidual < 1e-12, value: solved.relativeResidual, limit: 1e-12 },
    { name: 'Zero right-hand side returns the zero solution without iterations', passed: zero.converged && zero.iterations === 0 && zero.residualNorm === 0, value: zero.iterations, limit: 0 },
    { name: 'Non-symmetric pressure operator is rejected', passed: nonsymmetricRejected, value: nonsymmetricRejected ? 0 : 1, limit: 0 },
    { name: 'Indefinite pressure operator is rejected by curvature check', passed: indefiniteRejected, value: indefiniteRejected ? 0 : 1, limit: 0 },
  ];
  return { passed: checks.every(check => check.passed), checks };
}
