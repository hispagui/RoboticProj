// so3.js : port of maths/so3.py
// the rotation group SO(3), its Lie algebra so(3)
// and its double cover S^3 (unit quaternions, w first: q = (w, x, y, z)).
import { eye, matmul, madd, mscale, T, trace, norm, scale, dot, add, sub } from './linalg.js';

const EPS = 1e-10;

// so(3) <-> R^3
export const hat = (w) => [[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]];
export const vee = (W) => [W[2][1], W[0][2], W[1][0]];

// exp : so(3) -> SO(3), Rodrigues: I + sin(t)/t K + (1-cos t)/t^2 K^2
export function exp(w) {
  const th = norm(w);
  const K = hat(w);
  let A, B;
  if (th < EPS) { A = 1 - (th * th) / 6; B = 0.5 - (th * th) / 24; }
  else { A = Math.sin(th) / th; B = (1 - Math.cos(th)) / (th * th); }
  return madd(madd(eye(3), mscale(K, A)), mscale(matmul(K, K), B));
}

// log : SO(3) -> so(3), with the theta ~ 0 and theta ~ pi branches handled
export function log(R) {
  const c = Math.min(1, Math.max(-1, (trace(R) - 1) / 2));
  const th = Math.acos(c);
  const skew = vee(madd(R, mscale(T(R), -1)));          // vee(R - R^T) = 2 sin(t) u
  if (th < 1e-8) return scale(skew, 0.5);
  if (th > Math.PI - 1e-6) {
    // (R + R^T)/2 = cos(t) I + (1 - cos t) u u^T : read u off the largest column
    const S = mscale(madd(R, T(R)), 0.5);
    const uu = S.map((r, i) => r.map((v, j) => (v - (i === j ? c : 0)) / (1 - c)));
    const k = [0, 1, 2].reduce((a, b) => (uu[b][b] > uu[a][a] ? b : a));
    let u = [uu[0][k], uu[1][k], uu[2][k]];
    u = scale(u, 1 / norm(u));
    if (dot(skew, u) < 0) u = scale(u, -1);
    return scale(u, th);
  }
  return scale(skew, th / (2 * Math.sin(th)));
}

export const geodesicDistance = (P, Q) => norm(log(matmul(T(P), Q)));
export const interpolate = (R0, R1, t) => matmul(R0, exp(scale(log(matmul(T(R0), R1)), t)));

// ---------- quaternions : S^3 = SU(2) double-covers SO(3) ----------
export function quatFromAxisAngle(axis, angle) {
  const n = norm(axis);
  if (n < EPS) return [1, 0, 0, 0];
  const s = Math.sin(angle / 2) / n;
  return [Math.cos(angle / 2), axis[0] * s, axis[1] * s, axis[2] * s];
}

export function quatToMatrix(q) {
  const n = norm(q);
  const [w, x, y, z] = q.map((v) => v / n);
  return [
    [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
    [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
    [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
  ];
}

// Shepperd's method, canonicalised to the w >= 0 hemisphere (one of the two lifts)
export function matrixToQuat(R) {
  const tr = trace(R);
  let w, x, y, z, S;
  if (tr > 0) {
    S = Math.sqrt(tr + 1) * 2; w = 0.25 * S;
    x = (R[2][1] - R[1][2]) / S; y = (R[0][2] - R[2][0]) / S; z = (R[1][0] - R[0][1]) / S;
  } else if (R[0][0] > R[1][1] && R[0][0] > R[2][2]) {
    S = Math.sqrt(1 + R[0][0] - R[1][1] - R[2][2]) * 2;
    w = (R[2][1] - R[1][2]) / S; x = 0.25 * S; y = (R[0][1] + R[1][0]) / S; z = (R[0][2] + R[2][0]) / S;
  } else if (R[1][1] > R[2][2]) {
    S = Math.sqrt(1 + R[1][1] - R[0][0] - R[2][2]) * 2;
    w = (R[0][2] - R[2][0]) / S; x = (R[0][1] + R[1][0]) / S; y = 0.25 * S; z = (R[1][2] + R[2][1]) / S;
  } else {
    S = Math.sqrt(1 + R[2][2] - R[0][0] - R[1][1]) * 2;
    w = (R[1][0] - R[0][1]) / S; x = (R[0][2] + R[2][0]) / S; y = (R[1][2] + R[2][1]) / S; z = 0.25 * S;
  }
  let q = [w, x, y, z];
  if (q[0] < 0) q = scale(q, -1);
  return scale(q, 1 / norm(q));
}

export function quatMul(a, b) {
  const [w0, x0, y0, z0] = a, [w1, x1, y1, z1] = b;
  return [
    w0 * w1 - x0 * x1 - y0 * y1 - z0 * z1,
    w0 * x1 + x0 * w1 + y0 * z1 - z0 * y1,
    w0 * y1 - x0 * z1 + y0 * w1 + z0 * x1,
    w0 * z1 + x0 * y1 - y0 * x1 + z0 * w1,
  ];
}
export const quatConjugate = ([w, x, y, z]) => [w, -x, -y, -z];

export function quatSlerp(q0, q1, t) {
  q0 = scale(q0, 1 / norm(q0)); q1 = scale(q1, 1 / norm(q1));
  let d = dot(q0, q1);
  if (d < 0) { q1 = scale(q1, -1); d = -d; }               // short way round the double cover
  if (d > 0.9995) { const q = add(q0, scale(sub(q1, q0), t)); return scale(q, 1 / norm(q)); }
  const th = Math.acos(d) * t;
  let qp = sub(q1, scale(q0, d)); qp = scale(qp, 1 / norm(qp));
  return add(scale(q0, Math.cos(th)), scale(qp, Math.sin(th)));
}

// Continuous lift of a rotation path to S^3: pick +q or -q to stay close to the previous lift.
// Following the lift around a closed loop of SO(3) tells you its class in pi_1(SO(3)) = Z/2.
export function liftStep(prevQ, R) {
  const q = matrixToQuat(R);
  return prevQ && dot(prevQ, q) < 0 ? scale(q, -1) : q;
}
