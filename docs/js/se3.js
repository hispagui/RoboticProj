// se3.js : port of maths/se3.py
// rigid-body motions SE(3) = SO(3) ⋉ R^3.
// Twists are 6-vectors ordered [v (linear, rho); w (angular, phi)], as in the Python code.
import * as so3 from './so3.js';
import { eye, matmul, madd, mscale, matvec, T, norm, scale, sub, add, solve, dot } from './linalg.js';

const EPS = 1e-10;

export function make(R, p) {
  return [[...R[0], p[0]], [...R[1], p[1]], [...R[2], p[2]], [0, 0, 0, 1]];
}
export const rot = (Tm) => [Tm[0].slice(0, 3), Tm[1].slice(0, 3), Tm[2].slice(0, 3)];
export const pos = (Tm) => [Tm[0][3], Tm[1][3], Tm[2][3]];
export const split = (Tm) => [rot(Tm), pos(Tm)];

export function inverse(Tm) {
  const [R, p] = split(Tm);
  const Rt = T(R);
  return make(Rt, scale(matvec(Rt, p), -1));
}

// V(phi) = I + (1-cos t)/t^2 [phi] + (t - sin t)/t^3 [phi]^2
export function leftJacobian(phi) {
  const th = norm(phi);
  const K = so3.hat(phi);
  const K2 = matmul(K, K);
  if (th < EPS) return madd(madd(eye(3), mscale(K, 0.5)), mscale(K2, 1 / 6));
  const A = (1 - Math.cos(th)) / (th * th);
  const B = (th - Math.sin(th)) / th ** 3;
  return madd(madd(eye(3), mscale(K, A)), mscale(K2, B));
}

export function exp(xi) {
  const rho = xi.slice(0, 3), phi = xi.slice(3, 6);
  return make(so3.exp(phi), matvec(leftJacobian(phi), rho));
}

export function log(Tm) {
  const [R, p] = split(Tm);
  const phi = so3.log(R);
  const rho = solve(leftJacobian(phi), p);
  return [...rho, ...phi];
}

// Ad_T = [[R, [p]R], [0, R]] maps twists between frames
export function adjoint(Tm) {
  const [R, p] = split(Tm);
  const pR = matmul(so3.hat(p), R);
  const Ad = Array.from({ length: 6 }, () => new Array(6).fill(0));
  for (let i = 0; i < 3; i++)
    for (let j = 0; j < 3; j++) {
      Ad[i][j] = R[i][j];
      Ad[i][j + 3] = pR[i][j];
      Ad[i + 3][j + 3] = R[i][j];
    }
  return Ad;
}

export const screwInterpolate = (T0, T1, t) => matmul(T0, exp(scale(log(matmul(inverse(T0), T1)), t)));

export function decoupledInterpolate(T0, T1, t) {
  const [R0, p0] = split(T0), [R1, p1] = split(T1);
  const q = so3.quatSlerp(so3.matrixToQuat(R0), so3.matrixToQuat(R1), t);
  return make(so3.quatToMatrix(q), add(scale(p0, 1 - t), scale(p1, t)));
}

// No bi-invariant metric on SE(3): the user picks the rotation/translation weights
export function geodesicDistance(T0, T1, wRot = 1, wTrans = 1) {
  const xi = log(matmul(inverse(T0), T1));
  const rho = xi.slice(0, 3), phi = xi.slice(3);
  return Math.sqrt(wTrans * dot(rho, rho) + wRot * dot(phi, phi));
}

export const transformPoint = (Tm, p) => [0, 1, 2].map((i) => Tm[i][0] * p[0] + Tm[i][1] * p[1] + Tm[i][2] * p[2] + Tm[i][3]);
export const positionError = (A, B) => norm(sub(pos(A), pos(B)));
