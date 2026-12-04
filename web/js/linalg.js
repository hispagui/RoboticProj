// linalg.js : the tiny slice of numpy the simulator needs.
// Matrices are arrays of rows (row-major), vectors are plain arrays, like np.ndarray.

export const eye = (n) => Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
export const zeros = (r, c) => Array.from({ length: r }, () => new Array(c).fill(0));
export const copy = (A) => A.map((r) => r.slice());
export const T = (A) => A[0].map((_, j) => A.map((r) => r[j]));

export function matmul(A, B) {
  const n = A.length, m = B[0].length, k = B.length;
  const C = zeros(n, m);
  for (let i = 0; i < n; i++)
    for (let l = 0; l < k; l++) {
      const a = A[i][l];
      if (a === 0) continue;
      for (let j = 0; j < m; j++) C[i][j] += a * B[l][j];
    }
  return C;
}
export const mm = (...Ms) => Ms.reduce((A, B) => matmul(A, B));
export const matvec = (A, v) => A.map((r) => r.reduce((s, a, j) => s + a * v[j], 0));
export const madd = (A, B) => A.map((r, i) => r.map((a, j) => a + B[i][j]));
export const msub = (A, B) => A.map((r, i) => r.map((a, j) => a - B[i][j]));
export const mscale = (A, s) => A.map((r) => r.map((a) => a * s));

export const add = (a, b) => a.map((x, i) => x + b[i]);
export const sub = (a, b) => a.map((x, i) => x - b[i]);
export const scale = (a, s) => a.map((x) => x * s);
export const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0);
export const norm = (a) => Math.sqrt(dot(a, a));
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const trace = (A) => A.reduce((s, r, i) => s + r[i], 0);
export const maxAbs = (A) => Math.max(...A.flat().map(Math.abs));

// Gaussian elimination with partial pivoting: solves A x = b (np.linalg.solve)
export function solve(A, b) {
  const n = A.length;
  const M = A.map((r, i) => [...r, b[i]]);
  for (let c = 0; c < n; c++) {
    let p = c;
    for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    [M[c], M[p]] = [M[p], M[c]];
    const piv = M[c][c] || 1e-300;
    for (let r = c + 1; r < n; r++) {
      const f = M[r][c] / piv;
      if (f) for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k];
    }
  }
  const x = new Array(n).fill(0);
  for (let r = n - 1; r >= 0; r--) {
    let s = M[r][n];
    for (let k = r + 1; k < n; k++) s -= M[r][k] * x[k];
    x[r] = s / (M[r][r] || 1e-300);
  }
  return x;
}

// Cyclic Jacobi eigenvalue algorithm for symmetric matrices.
// Returns { values, vectors } with vectors as columns, sorted by decreasing eigenvalue.
export function symEig(S, sweeps = 60) {
  const n = S.length;
  const A = copy(S);
  const V = eye(n);
  for (let s = 0; s < sweeps; s++) {
    let off = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j];
    if (off < 1e-22) break;
    for (let p = 0; p < n; p++)
      for (let q = p + 1; q < n; q++) {
        if (Math.abs(A[p][q]) < 1e-300) continue;
        const th = (A[q][q] - A[p][p]) / (2 * A[p][q]);
        const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1));
        const c = 1 / Math.sqrt(t * t + 1), sn = t * c;
        for (let k = 0; k < n; k++) {
          const akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - sn * akq;
          A[k][q] = sn * akp + c * akq;
        }
        for (let k = 0; k < n; k++) {
          const apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - sn * aqk;
          A[q][k] = sn * apk + c * aqk;
        }
        for (let k = 0; k < n; k++) {
          const vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - sn * vkq;
          V[k][q] = sn * vkp + c * vkq;
        }
      }
  }
  const idx = [...Array(n).keys()].sort((a, b) => A[b][b] - A[a][a]);
  return { values: idx.map((i) => A[i][i]), vectors: V.map((r) => idx.map((i) => r[i])) };
}

// Singular values of J (m x n), decreasing, from the eigenvalues of J^T J.
export function singularValues(J) {
  const { values } = symEig(matmul(T(J), J));
  return values.map((v) => Math.sqrt(Math.max(v, 0)));
}

// Moore-Penrose pseudo-inverse (np.linalg.pinv) through J^T J = V S^2 V^T.
export function pinv(J, rcond = 1e-12) {
  const JT = T(J);
  const { values, vectors: V } = symEig(matmul(JT, J));
  const n = values.length;
  const cut = rcond * Math.max(values[0], 1e-300);
  const D = zeros(n, n);
  for (let i = 0; i < n; i++) D[i][i] = values[i] > cut ? 1 / values[i] : 0;
  return mm(V, D, T(V), JT);
}

// Damped least squares: x = J^T (J J^T + lambda^2 I)^{-1} b  (robust near singularities)
export function dls(J, b, lambda) {
  const JT = T(J);
  const A = matmul(J, JT);
  for (let i = 0; i < A.length; i++) A[i][i] += lambda * lambda;
  return matvec(JT, solve(A, b));
}
