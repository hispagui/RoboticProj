// kinematics.js : port of kinematics.py 
// serial manipulators in product-of-exponentials form.
// T(theta) = exp([S1] th1) ... exp([Sn] thn) M
// Joints can be revolute (R) or prismatic (P); every joint keeps an "anchor" point used for drawing.
import * as se3 from './se3.js';
import * as so3 from './so3.js';
import {
  eye, matmul, matvec, T as tr, norm, cross, scale, sub, add, zeros, pinv, dls, symEig, singularValues, maxAbs, msub,
} from './linalg.js';

export const unit = (v) => { const n = norm(v); return n < 1e-12 ? [0, 0, 1] : scale(v, 1 / n); };

// revolute: S = (-w x q, w)   prismatic: S = (v, 0)
export function screwAxis(joint) {
  const a = unit(joint.axis);
  return joint.type === 'P' ? [...a, 0, 0, 0] : [...scale(cross(a, joint.point), -1), ...a];
}

const wrap = (a) => a - 2 * Math.PI * Math.floor((a + Math.PI) / (2 * Math.PI));

export class Manipulator {
  constructor(spec) {
    this.spec = spec;
    this.name = spec.name;
    this.joints = spec.joints;
    this.dof = spec.joints.length;
    this.screws = spec.joints.map(screwAxis);
    this.M = se3.make(so3.exp(spec.home.rotvec || [0, 0, 0]), spec.home.position);
    this.limits = spec.joints.map((j) => j.limits || (j.type === 'P' ? [-0.5, 0.5] : [-Math.PI, Math.PI]));
  }

  // G[k] = exp(S1 th1) ... exp(Sk thk), G[0] = I
  frames(th) {
    const G = [eye(4)];
    let Tm = eye(4);
    for (let i = 0; i < this.dof; i++) { Tm = matmul(Tm, se3.exp(scale(this.screws[i], th[i]))); G.push(Tm); }
    return G;
  }
  fk(th) { return matmul(this.frames(th)[this.dof], this.M); }

  // drawing skeleton: base, every joint anchor carried by its own frame, tool tip
  skeleton(th, G = this.frames(th)) {
    const pts = [[0, 0, 0]];
    this.joints.forEach((j, i) => pts.push(se3.transformPoint(G[i + 1], j.point)));
    pts.push(se3.pos(matmul(G[this.dof], this.M)));
    return pts;
  }
  // current world axis direction of every joint
  axesWorld(th, G = this.frames(th)) {
    return this.joints.map((j, i) => matvec(se3.rot(G[i + 1]), unit(j.axis)));
  }

  maxReach() {
    const pts = this.skeleton(new Array(this.dof).fill(0));
    let s = 0;
    for (let i = 1; i < pts.length; i++) s += norm(sub(pts[i], pts[i - 1]));
    const prism = this.joints.reduce((a, j, i) => a + (j.type === 'P' ? Math.max(...this.limits[i].map(Math.abs)) : 0), 0);
    return s + prism;
  }

  // ---------------- Jacobians ----------------
  // J_i = Ad_{exp(S1 th1)...exp(S_{i-1} th_{i-1})} S_i
  spaceJacobian(th, G = this.frames(th)) {
    const cols = this.screws.map((S, i) => matvec(se3.adjoint(G[i]), S));
    return tr(cols);
  }
  bodyJacobian(th) {
    return matmul(se3.adjoint(se3.inverse(this.fk(th))), this.spaceJacobian(th));
  }
  // Jacobian of the tool-tip point p:  p_dot = v_s + w_s x p = Jv - [p] Jw
  pointJacobian(th) {
    const G = this.frames(th);
    const Js = this.spaceJacobian(th, G);
    const p = se3.pos(matmul(G[this.dof], this.M));
    const Jv = Js.slice(0, 3), Jw = Js.slice(3, 6);
    return msub(Jv, matmul(so3.hat(p), Jw));
  }
  finiteDiffSpaceJacobian(th, eps = 1e-6) {
    const Tm = this.fk(th), Tinv = se3.inverse(Tm);
    const cols = th.map((_, i) => {
      const d = th.slice(); d[i] += eps;
      return scale(se3.log(matmul(this.fk(d), Tinv)), 1 / eps);
    });
    return tr(cols);
  }
  // analytic vs finite-difference Jacobian; returns the max abs error over random configurations
  validate(trials = 100) {
    let err = 0;
    for (let t = 0; t < trials; t++) {
      const th = this.randomConfig();
      err = Math.max(err, maxAbs(msub(this.spaceJacobian(th), this.finiteDiffSpaceJacobian(th))));
    }
    return err;
  }

  // Yoshikawa manipulability, singular values and the velocity ellipsoid of the tool tip
  analysis(th) {
    const Js = this.spaceJacobian(th);
    const sv = singularValues(Js);
    const rank = Math.min(6, this.dof);
    const s = sv.slice(0, rank);
    const w = s.reduce((a, b) => a * b, 1);
    const Jp = this.pointJacobian(th);
    const E = symEig(matmul(Jp, tr(Jp)));          // ellipsoid axes = eigvecs, radii = sqrt(eigvals)
    return {
      Js, sv: s, manipulability: w, cond: s[s.length - 1] > 1e-12 ? s[0] / s[s.length - 1] : Infinity,
      ellipsoid: { radii: E.values.map((v) => Math.sqrt(Math.max(v, 0))), axes: E.vectors },
      pointSv: singularValues(Jp),
    };
  }

  // ---------------- limits ----------------
  clamp(th) { return th.map((v, i) => Math.min(this.limits[i][1], Math.max(this.limits[i][0], v))); }
  withinLimits(th, tol = 1e-9) { return th.every((v, i) => v >= this.limits[i][0] - tol && v <= this.limits[i][1] + tol); }
  randomConfig(rng = Math.random) { return this.limits.map(([lo, hi]) => lo + (hi - lo) * rng()); }
  // bring revolute angles back to the representative closest to the limits' window
  finish(th) {
    return this.clamp(th.map((v, i) => {
      if (this.joints[i].type === 'P') return v;
      let a = wrap(v); const [lo, hi] = this.limits[i];
      while (a < lo && a + 2 * Math.PI <= hi) a += 2 * Math.PI;
      while (a > hi && a - 2 * Math.PI >= lo) a -= 2 * Math.PI;
      return a;
    }));
  }

  // ---------------- inverse kinematics ----------------
  // Newton-Raphson in the body frame (Modern Robotics 6.2.2), as numerical_ik in kinematics.py
  numericalIK(Td, thetaInit, { maxIter = 200, epsW = 1e-6, epsV = 1e-6, maxStep = 0.5 } = {}) {
    let th = (thetaInit || this.randomConfig()).slice();
    for (let k = 0; k < maxIter; k++) {
      const Vb = se3.log(matmul(se3.inverse(this.fk(th)), Td));
      if (norm(Vb.slice(3)) < epsW && norm(Vb.slice(0, 3)) < epsV) return { theta: this.finish(th), ok: true, iters: k };
      let d = matvec(pinv(this.bodyJacobian(th)), Vb);
      const n = norm(d);
      if (n > maxStep) d = scale(d, maxStep / n);
      th = add(th, d);
    }
    return { theta: this.finish(th), ok: false, iters: maxIter };
  }

  // Interactive IK: a few damped-least-squares iterations from the current configuration,
  // so the arm moves continuously. mode 'pose' tracks all of SE(3), 'position' only R^3.
  ikTrack(th, Td, { mode = 'pose', iters = 12, lambda = 0.02, maxStep = 0.25 } = {}) {
    let x = th.slice(), err = Infinity;
    for (let k = 0; k < iters; k++) {
      let J, e;
      if (mode === 'position') {
        J = this.pointJacobian(x);
        e = sub(se3.pos(Td), se3.pos(this.fk(x)));
        err = norm(e);
      } else {
        const Tc = this.fk(x);
        const Vb = se3.log(matmul(se3.inverse(Tc), Td));
        J = matmul(se3.adjoint(se3.inverse(Tc)), this.spaceJacobian(x));
        e = Vb;
        err = Math.hypot(norm(Vb.slice(0, 3)), 0.2 * norm(Vb.slice(3)));
      }
      if (err < 1e-6) break;
      let d = dls(J, e, lambda);
      const n = norm(d);
      if (n > maxStep) d = scale(d, maxStep / n);
      x = this.clamp(add(x, d));
    }
    return { theta: x, err };
  }

  // Resolved-rate control: joint rates for a desired tool-tip velocity v and angular velocity w (space frame)
  resolvedRate(th, v, w, lambda = 0.01) {
    const p = se3.pos(this.fk(th));
    const Vs = [...sub(v, cross(w, p)), ...w];          // twist whose point-velocity at p is v
    return dls(this.spaceJacobian(th), Vs, lambda);
  }

  isReachable(Td, restarts = 8) {
    const base = [0, 0, 0];
    if (norm(sub(se3.pos(Td), base)) > this.maxReach() + 1e-4) return { ok: false, reason: 'outside reach sphere' };
    for (let a = 0; a < restarts; a++) {
      const r = this.numericalIK(Td);
      if (r.ok && se3.geodesicDistance(this.fk(r.theta), Td) < 1e-4 && this.withinLimits(r.theta)) return { ok: true, theta: r.theta };
    }
    return { ok: false, reason: 'no IK solution within joint limits' };
  }
}

export { zeros };
