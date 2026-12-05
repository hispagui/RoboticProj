// app.js : Arm Lab
// Interactive front end over the PoE kinematics core.

import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { TransformControls } from 'three/addons/controls/TransformControls.js';
import * as so3 from './so3.js';
import * as se3 from './se3.js';
import * as hom from './homotopy.js';
import { Manipulator, unit } from './kinematics.js';
import { PRESETS, clone } from './robots.js';
import { matmul, matvec, norm, sub, add, scale, dot, maxAbs } from './linalg.js';

{
const $ = (id) => document.getElementById(id);
const DEG = 180 / Math.PI;
const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const f = (x, d = 3) => (Math.abs(x) < 0.5 * 10 ** -d ? 0 : x).toFixed(d);
const smooth = (t) => t * t * (3 - 2 * t);                    // cubic time scaling s(t) = 3t^2 - 2t^3
const LETTERS = 'abcdefghijklmnopqrstuvwxyz';

// ------------------------------------------------------------------ state
const S = {
  spec: null, arm: null, th: [], thPrev: [], thDot: [], mode: 'fk', ikMode: 'pose', target: null,
  jogV: [0, 0, 0], jogW: [0, 0, 0], wps: [], play: null, anim: null,
  pillars: [], trail: [], ref: null, liftQ: null, liftQ0: null, R0: null,
  info: null, hits: [], ikErr: 0, presetKey: 'didactic6', dragging: false,
};

// ------------------------------------------------------------------ three.js scene (z up, like the maths)
const canvas = $('gl');
const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
renderer.shadowMap.enabled = true;
renderer.shadowMap.type = THREE.PCFSoftShadowMap;
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(38, 1, 0.01, 100);
camera.up.set(0, 0, 1);
const orbit = new OrbitControls(camera, canvas);
orbit.enableDamping = true;

scene.add(new THREE.HemisphereLight(0xffffff, 0x8a837a, 1.6));
const sun = new THREE.DirectionalLight(0xffffff, 2.2);
sun.position.set(2.5, -2, 4);
sun.castShadow = true;
sun.shadow.mapSize.set(2048, 2048);
Object.assign(sun.shadow.camera, { left: -2, right: 2, top: 2, bottom: -2, near: 0.5, far: 10 });
scene.add(sun);

const floor = new THREE.Mesh(new THREE.PlaneGeometry(8, 8), new THREE.ShadowMaterial({ opacity: 0.16 }));
floor.receiveShadow = true;
scene.add(floor);
let grid = null;

const mat = {
  link: new THREE.MeshStandardMaterial({ color: 0x2b2926, roughness: 0.45, metalness: 0.25 }),
  joint: new THREE.MeshStandardMaterial({ color: 0xc8371e, roughness: 0.4, metalness: 0.1 }),
  prism: new THREE.MeshStandardMaterial({ color: 0x8a847b, roughness: 0.4, metalness: 0.3 }),
  base: new THREE.MeshStandardMaterial({ color: 0x3a3733, roughness: 0.6 }),
  grip: new THREE.MeshStandardMaterial({ color: 0x55504a, roughness: 0.35, metalness: 0.4 }),
  ghost: new THREE.MeshStandardMaterial({ color: 0xc8371e, transparent: true, opacity: 0.35, depthWrite: false }),
  ell: new THREE.MeshStandardMaterial({ color: 0x2f5fa8, transparent: true, opacity: 0.18, depthWrite: false, side: THREE.DoubleSide }),
  pillar: new THREE.MeshStandardMaterial({ color: 0xb9b2a7, roughness: 0.8 }),
  pillarHit: new THREE.MeshStandardMaterial({ color: 0xc8371e, roughness: 0.6 }),
};
const AX = [0xc8371e, 0x2f8a5b, 0x2f5fa8];
const Y = new THREE.Vector3(0, 1, 0);
const v3 = (p) => new THREE.Vector3(p[0], p[1], p[2]);
const toM4 = (Tm) => new THREE.Matrix4().set(...Tm[0], ...Tm[1], ...Tm[2], ...Tm[3]);
function fromObj(o) {
  o.updateMatrixWorld(true);
  const e = o.matrixWorld.elements;
  // re-orthonormalise the rotation through so3 (exp∘log) to stay exactly on SO(3)
  const R = so3.exp(so3.log([[e[0], e[4], e[8]], [e[1], e[5], e[9]], [e[2], e[6], e[10]]]));
  return se3.make(R, [e[12], e[13], e[14]]);
}

function triad(len = 0.14, w = 2) {
  const g = new THREE.Group();
  [[1, 0, 0], [0, 1, 0], [0, 0, 1]].forEach((d, i) => {
    const geo = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), v3(d).multiplyScalar(len)]);
    g.add(new THREE.Line(geo, new THREE.LineBasicMaterial({ color: AX[i], linewidth: w })));
  });
  return g;
}
function gripper(m) {
  const g = new THREE.Group();
  const add = (geo, p) => { const x = new THREE.Mesh(geo, m); x.position.set(...p); x.castShadow = true; g.add(x); };
  add(new THREE.CylinderGeometry(0.03, 0.03, 0.03, 20).rotateX(Math.PI / 2), [0, 0, -0.085]);
  add(new THREE.BoxGeometry(0.11, 0.035, 0.03), [0, 0, -0.06]);
  add(new THREE.BoxGeometry(0.014, 0.028, 0.055), [0.038, 0, -0.022]);
  add(new THREE.BoxGeometry(0.014, 0.028, 0.055), [-0.038, 0, -0.022]);
  return g;
}

// robot meshes, rebuilt whenever the kinematic description changes
let R3 = null;
function buildArmMeshes() {
  if (R3) scene.remove(R3.group);
  const group = new THREE.Group();
  const base = new THREE.Mesh(new THREE.CylinderGeometry(0.13, 0.15, 0.05, 40).rotateX(Math.PI / 2), mat.base);
  base.position.z = 0.025; base.castShadow = true; group.add(base);
  const links = [];
  for (let i = 0; i <= S.arm.dof; i++) {
    const m = new THREE.Mesh(new THREE.CylinderGeometry(0.032, 0.032, 1, 20), mat.link);
    m.castShadow = true; group.add(m); links.push(m);
  }
  const joints = S.arm.joints.map((j) => {
    const geo = j.type === 'P' ? new THREE.BoxGeometry(0.075, 0.2, 0.075) : new THREE.CylinderGeometry(0.055, 0.055, 0.13, 32);
    const m = new THREE.Mesh(geo, j.type === 'P' ? mat.prism : mat.joint);
    m.castShadow = true; group.add(m); return m;
  });
  const axes = S.arm.joints.map(() => {
    const geo = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3(0, 0, 1)]);
    const l = new THREE.Line(geo, new THREE.LineDashedMaterial({ color: 0xc8371e, dashSize: 0.03, gapSize: 0.02 }));
    group.add(l); return l;
  });
  const ee = new THREE.Group();
  ee.matrixAutoUpdate = false;
  ee.add(gripper(mat.grip));
  const eeTriad = triad(0.16, 2); ee.add(eeTriad);
  group.add(ee);
  const world = triad(0.3, 2); group.add(world);
  const ell = new THREE.Mesh(new THREE.SphereGeometry(1, 36, 18), mat.ell);
  ell.matrixAutoUpdate = false; group.add(ell);
  scene.add(group);
  R3 = { group, links, joints, axes, ee, eeTriad, world, ell };
}

// target ghost + gizmo
const targetObj = new THREE.Group();
targetObj.add(gripper(mat.ghost), triad(0.12));
scene.add(targetObj);
const gizmo = new TransformControls(camera, canvas);
gizmo.setSize(0.8);
gizmo.attach(targetObj);
scene.add(gizmo);
gizmo.addEventListener('dragging-changed', (e) => { orbit.enabled = !e.value; S.dragging = e.value; });
gizmo.addEventListener('objectChange', () => { S.target = fromObj(targetObj); stopMotion(); });

// trail (3D and its floor shadow — the planar path the topology is computed on)
const MAXT = 6000;
const mkTrail = (color, opacity) => {
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(new Float32Array(MAXT * 3), 3));
  geo.setDrawRange(0, 0);
  const l = new THREE.Line(geo, new THREE.LineBasicMaterial({ color, transparent: true, opacity }));
  l.frustumCulled = false; scene.add(l); return l;
};
const trail3 = mkTrail(0xc8371e, 0.9);
const trailFloor = mkTrail(0x161513, 0.55);

// pillars
let pillarGroup = null;
function labelSprite(txt) {
  const c = document.createElement('canvas'); c.width = c.height = 64;
  const g = c.getContext('2d');
  g.fillStyle = '#c8371e'; g.beginPath(); g.arc(32, 32, 28, 0, 7); g.fill();
  g.fillStyle = '#fff'; g.font = '600 38px "Schibsted Grotesk", sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle';
  g.fillText(txt, 32, 34);
  const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: new THREE.CanvasTexture(c), depthTest: false }));
  s.scale.set(0.07, 0.07, 1); return s;
}
function buildPillars() {
  if (pillarGroup) scene.remove(pillarGroup);
  pillarGroup = new THREE.Group();
  S.pillars.forEach((p, i) => {
    const m = new THREE.Mesh(new THREE.CylinderGeometry(p.r, p.r, p.h, 32).rotateX(Math.PI / 2), mat.pillar);
    m.position.set(p.x, p.y, p.h / 2); m.castShadow = m.receiveShadow = true;
    const s = labelSprite(LETTERS[i]); s.position.set(p.x, p.y, p.h + 0.06);
    pillarGroup.add(m, s); p.mesh = m;
  });
  scene.add(pillarGroup);
}

// theme: read the page's own colours so the scene matches light and dark
function cssColor(v) {
  const probe = document.createElement('i'); probe.style.color = `var(${v})`; probe.hidden = true;
  document.body.appendChild(probe); const c = getComputedStyle(probe).color; probe.remove(); return c;
}
function applyTheme() {
  scene.background = new THREE.Color(cssColor('--bg'));
  if (grid) scene.remove(grid);
  const ink = new THREE.Color(cssColor('--ink')), rule = new THREE.Color(cssColor('--rule'));
  grid = new THREE.GridHelper(4, 40, ink, rule);
  grid.rotation.x = Math.PI / 2; grid.material.transparent = true; grid.material.opacity = 0.7;
  scene.add(grid);
  trailFloor.material.color = ink;
  const dark = ink.getHSL({}).l > 0.5;
  mat.link.color.set(dark ? 0x8d877e : 0x2b2926);
  mat.base.color.set(dark ? 0x5a554e : 0x3a3733);
}
new MutationObserver(applyTheme).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', applyTheme);

const view = canvas.parentElement;
const ro = new ResizeObserver(() => {
  const w = view.clientWidth, h = view.clientHeight;
  renderer.setSize(w, h, false); camera.aspect = w / Math.max(h, 1);
  camera.zoom = Math.min(1, camera.aspect / 0.7);   // pull back on narrow, portrait views so the arm stays in frame
  camera.updateProjectionMatrix();
});
ro.observe(view);

// ------------------------------------------------------------------ robot lifecycle
function loadSpec(spec, th, { keepProgram = false } = {}) {
  S.spec = spec;
  S.arm = new Manipulator(spec);
  const n = S.arm.dof;
  const start = th || spec.start || new Array(n).fill(0);
  S.th = S.arm.clamp(Array.from({ length: n }, (_, i) => start[i] ?? 0));
  S.thPrev = S.th.slice(); S.thDot = new Array(n).fill(0);
  if (!keepProgram) S.wps = [];
  S.play = null; S.anim = null;
  buildArmMeshes();
  const posOnly = n < 6;
  $('ikMode').querySelector('[value=pose]').disabled = posOnly;
  S.ikMode = posOnly ? 'position' : 'pose';
  $('ikMode').value = S.ikMode;
  S.target = S.arm.fk(S.th);
  resetLift(); buildSliders(); buildJointEditor(); renderWps();
  try { localStorage.setItem('armlab.spec', JSON.stringify(spec)); } catch (e) { /* storage unavailable */ }
}

function frameCamera() {
  const r = Math.max(0.6, S.arm.maxReach());
  orbit.target.set(0, 0, r * 0.35);
  camera.position.set(r * 1.9, -r * 1.7, r * 1.25);
  orbit.update();
  const s = Math.max(1.2, r * 1.4);
  Object.assign(sun.shadow.camera, { left: -s, right: s, top: s, bottom: -s }); sun.shadow.camera.updateProjectionMatrix();
}

function loadPreset(key) {
  S.presetKey = key;
  const p = PRESETS[key];
  loadSpec(clone(p));
  $('presetNote').textContent = p.note;
  setupScene();
}
function setupScene() {
  const r = S.arm.maxReach();
  S.pillars = [{ x: 0.5 * r, y: 0.05 * r, r: 0.06, h: 0.3 }, { x: -0.25 * r, y: 0.45 * r, r: 0.06, h: 0.3 }];
  buildPillars(); renderPillars(); frameCamera(); demoProgram();
  clearTrail(); S.ref = null;
}

// a ready-made program: the tool circles pillar a (non-trivial word in F_n)
// searches for a circle (centre, height, radius) the current arm can follow with the tool pointing down
function demoProgram() {
  const arm = S.arm, R = arm.maxReach(), Rdown = so3.exp([Math.PI, 0, 0]);
  const angs = [0, 90, 180, 270, 360].map((d) => (d * Math.PI) / 180);
  const solve = (Td, seed) => {
    for (let k = 0; k < 4; k++) {
      const s = k ? arm.randomConfig() : seed;
      const r = arm.dof >= 6 ? arm.numericalIK(Td, s) : posIK(Td, s);
      if (r.ok && arm.withinLimits(r.theta)) return r.theta;
    }
    return null;
  };
  for (const frac of [0.45, 0.38, 0.3]) for (const z of [0.5, 0.35, 0.2, 0.05]) for (const rad of [0.16, 0.11]) {
    const cx = frac * R, cy = 0.04 * R;
    let th = S.th.slice(); const wps = [];
    for (const g of angs) {
      const Td = se3.make(Rdown, [cx - rad * Math.cos(g), cy - rad * Math.sin(g), z]);
      th = solve(Td, th);
      if (!th) break;
      wps.push({ theta: th.slice(), T: arm.fk(th), move: wps.length ? 'screw' : 'joint', dur: 1.6 });
    }
    if (wps.length === angs.length) {
      Object.assign(S.pillars[0], { x: cx, y: cy, h: Math.max(0.05, z - 0.14) });
      buildPillars(); renderPillars();
      S.wps = wps; renderWps(); return;
    }
  }
  S.wps = []; renderWps();
}
function posIK(Td, th0) {
  const r = S.arm.ikTrack(th0, Td, { mode: 'position', iters: 300, lambda: 0.005 });
  return { theta: r.theta, ok: r.err < 1e-4 };
}

// ------------------------------------------------------------------ UI: presets & tabs & toggles
for (const [k, p] of Object.entries(PRESETS)) $('preset').insertAdjacentHTML('beforeend', `<option value="${k}">${esc(p.name)}</option>`);
$('preset').insertAdjacentHTML('beforeend', '<option value="custom" disabled>Custom (edited)</option>');
$('preset').addEventListener('change', (e) => loadPreset(e.target.value));

document.querySelectorAll('.tabs button').forEach((b) => b.addEventListener('click', () => {
  document.querySelectorAll('.tabs button').forEach((x) => x.setAttribute('aria-selected', x === b));
  document.querySelectorAll('.pane').forEach((p) => { p.hidden = p.id !== b.dataset.tab; });
}));

const HINTS = {
  fk: 'Forward kinematics: drag a joint, the tool pose is T(θ) = e^[S₁]θ₁ ⋯ e^[Sₙ]θₙ M.',
  ik: 'Inverse kinematics: drag the red ghost tool. Each frame runs damped Newton steps Δθ = J_b⁺ log(T(θ)⁻¹T_d).',
  jog: 'Velocity control: command a tool twist and integrate θ̇ = J⁺V.',
};
function setMode(m) {
  S.mode = m; stopMotion();
  document.querySelectorAll('#modeSeg button').forEach((b) => b.setAttribute('aria-pressed', b.dataset.mode === m));
  $('ikBox').hidden = m !== 'ik'; $('jogBox').hidden = m !== 'jog';
  $('modeHint').textContent = HINTS[m];
  if (m === 'ik') snapTarget();
}
document.querySelectorAll('#modeSeg button').forEach((b) => b.addEventListener('click', () => setMode(b.dataset.mode)));
$('ikMode').addEventListener('change', (e) => { S.ikMode = e.target.value; });
$('gizmo').addEventListener('change', (e) => { gizmo.setMode(e.target.value); gizmo.setSpace(e.target.value === 'rotate' ? 'local' : 'world'); });
$('snapTarget').addEventListener('click', snapTarget);
function snapTarget() { S.target = S.arm.fk(S.th); }

$('solveNR').addEventListener('click', () => {
  const arm = S.arm, Td = S.target, t0 = performance.now();
  let r = null, tries = 0;
  for (; tries < 10; tries++) {
    const x = S.ikMode === 'position' ? posIK(Td, tries ? arm.randomConfig() : S.th)
      : arm.numericalIK(Td, tries ? undefined : S.th);
    if (x.ok && arm.withinLimits(x.theta)) { r = x; break; }
  }
  const ms = (performance.now() - t0).toFixed(1);
  if (!r) { $('nrOut').textContent = `No solution within joint limits after ${tries} seeds (${ms} ms) — the target is probably outside the workspace.`; return; }
  const res = S.ikMode === 'position' ? se3.positionError(arm.fk(r.theta), Td) : se3.geodesicDistance(arm.fk(r.theta), Td);
  $('nrOut').textContent = `Converged${r.iters != null ? ` in ${r.iters} iterations` : ''} from seed ${tries + 1}, residual ${res.toExponential(1)}, ${ms} ms. Moving there in joint space.`;
  animateJoints(r.theta, 1.2);
});


// ------------------------------------------------------------------ joint sliders
function jointUnits(i) { return S.arm.joints[i].type === 'P' ? { k: 1, step: 0.001, u: 'm', d: 3 } : { k: DEG, step: 0.1, u: '°', d: 1 }; }
function buildSliders() {
  $('sliders').innerHTML = S.arm.joints.map((j, i) => {
    const U = jointUnits(i), [lo, hi] = S.arm.limits[i];
    return `<div class="sl" id="sl${i}"><span title="${esc(j.name || '')}">${i + 1} · ${esc(j.name || (j.type === 'P' ? 'prismatic' : 'revolute'))}</span>
      <input type="range" min="${lo * U.k}" max="${hi * U.k}" step="${U.step}" aria-label="Joint ${i + 1}">
      <input type="number" min="${(lo * U.k).toFixed(U.d)}" max="${(hi * U.k).toFixed(U.d)}" step="${U.step}" aria-label="Joint ${i + 1} value"></div>`;
  }).join('');
  S.arm.joints.forEach((_, i) => {
    const row = $(`sl${i}`), [rg, nb] = row.querySelectorAll('input'), U = jointUnits(i);
    const set = (v) => { stopMotion(); S.th[i] = v / U.k; S.th = S.arm.clamp(S.th); snapTarget(); };
    rg.addEventListener('input', () => set(+rg.value));
    nb.addEventListener('change', () => set(+nb.value));
  });
  syncSliders(true);
}
function syncSliders(force) {
  S.arm.joints.forEach((_, i) => {
    const row = $(`sl${i}`); if (!row) return;
    const [rg, nb] = row.querySelectorAll('input'), U = jointUnits(i), v = S.th[i] * U.k;
    if (force || document.activeElement !== rg) rg.value = v;
    if (force || document.activeElement !== nb) nb.value = v.toFixed(U.d);
    const [lo, hi] = S.arm.limits[i];
    row.classList.toggle('lim', S.th[i] <= lo + 1e-3 || S.th[i] >= hi - 1e-3);
  });
}
$('toStart').addEventListener('click', () => animateJoints(S.spec.start || S.th.map(() => 0), 1));
$('toZero').addEventListener('click', () => animateJoints(S.th.map(() => 0), 1));
$('toRandom').addEventListener('click', () => {
  const r = S.arm.randomConfig();
  animateJoints(r.map((v, i) => { const [lo, hi] = S.arm.limits[i]; const m = (lo + hi) / 2; return m + (v - m) * 0.6; }), 1.2);
});

// ------------------------------------------------------------------ jog pad (resolved-rate control)
const JOG = [['+X', 0, 0, 1], ['−X', 0, 0, -1], ['+Y', 0, 1, 1], ['−Y', 0, 1, -1], ['+Z', 0, 2, 1], ['−Z', 0, 2, -1],
  ['+Rx', 1, 0, 1], ['−Rx', 1, 0, -1], ['+Ry', 1, 1, 1], ['−Ry', 1, 1, -1], ['+Rz', 1, 2, 1], ['−Rz', 1, 2, -1]];
$('jogPad').innerHTML = JOG.map(([l], i) => `<button class="ghost" data-j="${i}">${l}</button>`).join('');
$('jogPad').querySelectorAll('button').forEach((b) => {
  const [, kind, ax, sg] = JOG[+b.dataset.j];
  const on = (e) => { e.preventDefault(); stopMotion(); b.classList.add('on'); (kind ? S.jogW : S.jogV)[ax] = sg; };
  const off = () => { b.classList.remove('on'); (kind ? S.jogW : S.jogV)[ax] = 0; };
  b.addEventListener('pointerdown', on);
  ['pointerup', 'pointerleave', 'pointercancel'].forEach((ev) => b.addEventListener(ev, off));
});

// ------------------------------------------------------------------ build tab: joint editor
function buildJointEditor() {
  const sp = S.spec;
  $('robotName').value = sp.name || '';
  $('jointList').innerHTML = sp.joints.map((j, i) => {
    const k = j.type === 'P' ? 1 : DEG, lim = (j.limits || [-Math.PI, Math.PI]).map((v) => +(v * k).toFixed(3));
    const inp = (fld, v) => `<input data-j="${i}" data-f="${fld}" value="${+(+v).toFixed(4)}" inputmode="decimal" aria-label="${fld}">`;
    return `<div class="jcard"><div class="jhead"><b>${i + 1}</b>
      <select data-j="${i}" data-f="type" aria-label="Joint type"><option value="R"${j.type === 'R' ? ' selected' : ''}>Revolute</option><option value="P"${j.type === 'P' ? ' selected' : ''}>Prismatic</option></select>
      <input data-j="${i}" data-f="name" value="${esc(j.name || '')}" placeholder="name" aria-label="Joint name">
      <button class="ghost" data-act="up" data-j="${i}" aria-label="Move up">↑</button>
      <button class="ghost" data-act="del" data-j="${i}" aria-label="Delete joint">✕</button></div>
      <div class="vec"><span>${j.type === 'P' ? 'direction v̂' : 'axis ω̂'}</span>${inp('a0', j.axis[0])}${inp('a1', j.axis[1])}${inp('a2', j.axis[2])}</div>
      <div class="vec"><span>point q</span>${inp('q0', j.point[0])}${inp('q1', j.point[1])}${inp('q2', j.point[2])}</div>
      <div class="vec"><span>limits</span>${inp('lo', lim[0])}${inp('hi', lim[1])}<em style="font-style:normal">${j.type === 'P' ? 'm' : 'deg'}</em></div></div>`;
  }).join('');
  const M = sp.home;
  document.querySelectorAll('[data-home]').forEach((el) => {
    const k = el.dataset.home; el.value = +(k[0] === 'p' ? M.position[+k[1]] : M.rotvec[+k[1]]).toFixed(4);
  });
}
function editSpec(mut) {
  const sp = clone(S.spec);
  mut(sp);
  const bad = sp.joints.findIndex((j) => norm(j.axis) < 1e-9 || j.limits[0] >= j.limits[1] || [...j.axis, ...j.point].some((v) => !isFinite(v)));
  if (bad >= 0) { $('buildMsg').textContent = `Joint ${bad + 1}: the axis must be non-zero and the lower limit below the upper limit.`; return; }
  if (!sp.joints.length) { $('buildMsg').textContent = 'An arm needs at least one joint.'; return; }
  $('buildMsg').textContent = `${sp.joints.length} joints. Screw axes recomputed: S = (−ω̂×q, ω̂) for revolute, (v̂, 0) for prismatic.`;
  const keep = sp.joints.length === S.arm.dof;
  loadSpec(sp, S.th, { keepProgram: keep });
  $('preset').value = 'custom';
}
$('jointList').addEventListener('change', (e) => {
  const el = e.target, i = +el.dataset.j, fld = el.dataset.f;
  if (fld == null) return;
  editSpec((sp) => {
    const j = sp.joints[i];
    if (fld === 'type') {
      j.type = el.value; j.limits = el.value === 'P' ? [0, 0.3] : [-Math.PI, Math.PI];
    } else if (fld === 'name') j.name = el.value;
    else {
      const v = parseFloat(el.value); if (!isFinite(v)) return;
      if (fld[0] === 'a') j.axis[+fld[1]] = v;
      else if (fld[0] === 'q') j.point[+fld[1]] = v;
      else j.limits[fld === 'lo' ? 0 : 1] = j.type === 'P' ? v : v / DEG;
    }
  });
});
$('jointList').addEventListener('click', (e) => {
  const b = e.target.closest('button[data-act]'); if (!b) return;
  const i = +b.dataset.j;
  editSpec((sp) => {
    if (b.dataset.act === 'del') { sp.joints.splice(i, 1); if (sp.start) sp.start.splice(i, 1); }
    else if (i > 0) { [sp.joints[i - 1], sp.joints[i]] = [sp.joints[i], sp.joints[i - 1]]; }
  });
});
function addJoint(type) {
  editSpec((sp) => {
    const last = sp.joints[sp.joints.length - 1], tip = sp.home.position.slice();
    const q = tip.slice();
    sp.joints.push({ type, axis: type === 'P' ? [0, 0, 1] : [0, 1, 0], point: q, limits: type === 'P' ? [0, 0.2] : [-Math.PI, Math.PI], name: `j${sp.joints.length + 1}` });
    sp.home.position = add(tip, [0, 0, 0.15]);
    if (sp.start) sp.start.push(0);
    void last;
  });
}
$('addR').addEventListener('click', () => addJoint('R'));
$('addP').addEventListener('click', () => addJoint('P'));
$('robotName').addEventListener('change', (e) => editSpec((sp) => { sp.name = e.target.value; }));
document.querySelectorAll('[data-home]').forEach((el) => el.addEventListener('change', () => {
  const v = parseFloat(el.value); if (!isFinite(v)) return;
  const k = el.dataset.home;
  editSpec((sp) => { (k[0] === 'p' ? sp.home.position : sp.home.rotvec)[+k[1]] = v; });
}));

function specJSON() {
  const { name, joints, home, start } = S.spec;
  return JSON.stringify({ name, joints, home, start: S.th }, (k, v) => (typeof v === 'number' ? +v.toFixed(6) : v), 1);
}
$('copyJson').addEventListener('click', async () => {
  try { await navigator.clipboard.writeText(specJSON()); $('buildMsg').textContent = 'Robot JSON copied.'; }
  catch (e) { $('jsonIn').value = specJSON(); $('buildMsg').textContent = 'Clipboard blocked — the JSON is in the box below, select and copy it.'; }
});
function importJSON(txt) {
  try {
    const sp = JSON.parse(txt);
    if (!Array.isArray(sp.joints) || !sp.joints.length || !sp.home || sp.home.position?.length !== 3) throw new Error('needs "joints" and "home.position"');
    sp.joints = sp.joints.map((j, i) => ({
      type: j.type === 'P' ? 'P' : 'R', axis: j.axis.map(Number), point: (j.point || [0, 0, 0]).map(Number),
      limits: j.limits ? j.limits.map(Number) : (j.type === 'P' ? [0, 0.3] : [-Math.PI, Math.PI]), name: String(j.name || `j${i + 1}`),
    }));
    sp.home.rotvec = (sp.home.rotvec || [0, 0, 0]).map(Number);
    sp.name = String(sp.name || 'Imported arm');
    loadSpec(sp, sp.start); $('preset').value = 'custom'; $('presetNote').textContent = ''; setupScene();
    $('buildMsg').textContent = `Loaded “${sp.name}”, ${sp.joints.length} joints.`;
  } catch (e) { $('buildMsg').textContent = `Could not read that JSON: ${e.message}`; }
}
$('loadJson').addEventListener('click', () => importJSON($('jsonIn').value));
$('fileIn').addEventListener('change', async (e) => { const fl = e.target.files[0]; if (fl) importJSON(await fl.text()); });

// ------------------------------------------------------------------ program tab
function renderWps() {
  const L = $('wpList');
  if (!S.wps.length) { L.innerHTML = '<li class="empty">No waypoints yet. Pose the arm and press “Add current pose”.</li>'; return; }
  L.innerHTML = S.wps.map((w, i) => `<li data-i="${i}">
    <select data-i="${i}" data-f="move" aria-label="Move type">
      <option value="joint"${w.move === 'joint' ? ' selected' : ''}>Joint move</option>
      <option value="screw"${w.move === 'screw' ? ' selected' : ''}>Screw move (SE(3))</option>
      <option value="linear"${w.move === 'linear' ? ' selected' : ''}>Linear + slerp</option></select>
    <input data-i="${i}" data-f="dur" value="${w.dur}" inputmode="decimal" aria-label="Duration in seconds" title="seconds">
    <button class="ghost" data-act="go" data-i="${i}">Go</button>
    <button class="ghost" data-act="del" data-i="${i}" aria-label="Delete waypoint">✕</button></li>`).join('');
}
$('wpList').addEventListener('change', (e) => {
  const i = +e.target.dataset.i, fld = e.target.dataset.f; if (fld == null) return;
  if (fld === 'move') S.wps[i].move = e.target.value;
  else { const v = parseFloat(e.target.value); if (v > 0.05) S.wps[i].dur = v; }
});
$('wpList').addEventListener('click', (e) => {
  const b = e.target.closest('button[data-act]'); if (!b) return;
  const i = +b.dataset.i;
  if (b.dataset.act === 'del') { S.wps.splice(i, 1); renderWps(); } else animateJoints(S.wps[i].theta, 1);
});
$('addWp').addEventListener('click', () => {
  S.wps.push({ theta: S.th.slice(), T: S.arm.fk(S.th), move: S.wps.length ? 'screw' : 'joint', dur: 1.5 });
  renderWps();
});
$('play').addEventListener('click', () => {
  if (S.play) { stopMotion(); return; }
  if (!S.wps.length) return;
  S.anim = null;
  S.play = { k: 0, t: 0, fromTh: S.th.slice(), fromT: S.arm.fk(S.th), maxErr: 0, msgs: [] };
  $('play').textContent = 'Stop';
});
function stopMotion() {
  if (S.play) { S.play = null; $('play').textContent = 'Play'; markWp(-1); }
  S.anim = null;
}
function markWp(k) { document.querySelectorAll('#wpList li').forEach((li, i) => li.classList.toggle('now', i === k)); }
function animateJoints(to, dur) { stopMotion(); S.anim = { from: S.th.slice(), to: S.arm.clamp(to), t: 0, dur }; }

// pillars editor
function renderPillars() {
  $('pillarList').innerHTML = S.pillars.map((p, i) => `<div class="pillar"><b>${LETTERS[i]}</b>
    ${['x', 'y', 'r'].map((k) => `<input data-i="${i}" data-k="${k}" value="${+p[k].toFixed(3)}" inputmode="decimal" aria-label="Pillar ${LETTERS[i]} ${k}" title="${k} (m)">`).join('')}
    <button class="ghost" data-del="${i}" aria-label="Remove pillar">✕</button></div>`).join('')
    || '<p class="empty">No pillars: every path is null-homotopic.</p>';
}
$('pillarList').addEventListener('change', (e) => {
  const i = +e.target.dataset.i, v = parseFloat(e.target.value); if (!isFinite(v)) return;
  S.pillars[i][e.target.dataset.k] = e.target.dataset.k === 'r' ? Math.max(0.01, v) : v; buildPillars();
});
$('pillarList').addEventListener('click', (e) => {
  const b = e.target.closest('[data-del]'); if (!b) return;
  S.pillars.splice(+b.dataset.del, 1); buildPillars(); renderPillars();
});
$('addPillar').addEventListener('click', () => {
  if (S.pillars.length >= 26) return;
  const r = S.arm.maxReach(), a = S.pillars.length * 2.1;
  S.pillars.push({ x: 0.55 * r * Math.cos(a), y: 0.55 * r * Math.sin(a), r: 0.06, h: 0.3 });
  buildPillars(); renderPillars();
});
function clearTrail() { S.trail = []; }
$('clearTrail').addEventListener('click', () => { clearTrail(); });
$('setRef').addEventListener('click', () => { S.ref = S.trail.map((p) => [p[0], p[1]]); });

// ------------------------------------------------------------------ S^3 lift
function resetLift() {
  const R = se3.rot(S.arm.fk(S.th));
  S.R0 = R; S.liftQ0 = so3.matrixToQuat(R); S.liftQ = S.liftQ0.slice();
}
$('resetLift').addEventListener('click', resetLift);
$('validate').addEventListener('click', () => {
  const t0 = performance.now(), e = S.arm.validate(100);
  $('valOut').textContent = `max |J_analytic − J_finite-diff| = ${e.toExponential(2)} over 100 random configurations (${(performance.now() - t0).toFixed(0)} ms). ${e < 1e-5 ? 'exp, log and Ad agree.' : 'Mismatch!'}`;
});

// ------------------------------------------------------------------ simulation step
function step(dt) {
  const arm = S.arm;
  if (S.anim) {
    const a = S.anim; a.t += dt / a.dur; const s = smooth(Math.min(1, a.t));
    S.th = a.from.map((v, i) => v + (a.to[i] - v) * s);
    if (a.t >= 1) S.anim = null;
    if (S.mode === 'ik') snapTarget();
  } else if (S.play) {
    const P = S.play, w = S.wps[P.k];
    P.t += dt / w.dur; const s = smooth(Math.min(1, P.t));
    markWp(P.k);
    if (w.move === 'joint') S.th = P.fromTh.map((v, i) => v + (w.theta[i] - v) * s);
    else {
      const Td = w.move === 'screw' ? se3.screwInterpolate(P.fromT, w.T, s) : se3.decoupledInterpolate(P.fromT, w.T, s);
      const mode = arm.dof < 6 ? 'position' : 'pose';
      const r = arm.ikTrack(S.th, Td, { mode, iters: 25, lambda: 0.01 });
      S.th = r.theta; P.maxErr = Math.max(P.maxErr, r.err);
    }
    if (S.mode === 'ik') snapTarget();
    if (P.t >= 1) {
      if (w.move !== 'joint' && P.maxErr > 2e-3) P.msgs.push(`Segment ${P.k + 1} left the reachable path (max error ${(P.maxErr * 1000).toFixed(0)} mm).`);
      if (w.move === 'joint') S.th = w.theta.slice();
      P.k++; P.t = 0; P.fromTh = S.th.slice(); P.fromT = arm.fk(S.th); P.maxErr = 0;
      if (P.k >= S.wps.length) { if ($('loop').checked) P.k = 0; else { stopMotion(); } }
    }
  } else if (S.mode === 'ik' && S.target) {
    const r = arm.ikTrack(S.th, S.target, { mode: S.ikMode, iters: 10 });
    S.th = r.theta; S.ikErr = r.err;
  } else if (S.mode === 'jog' && (norm(S.jogV) || norm(S.jogW))) {
    const sp = +$('jogSpeed').value;
    let v = scale(S.jogV, sp), w = scale(S.jogW, sp * 4);
    if ($('jogFrame').value === 'tool') { const R = se3.rot(arm.fk(S.th)); v = matvec(R, v); w = matvec(R, w); }
    let qd = arm.resolvedRate(S.th, v, w);
    const n = norm(qd); if (n > 3) qd = scale(qd, 3 / n);
    S.th = arm.clamp(add(S.th, scale(qd, dt)));
  }
  S.thDot = S.th.map((v, i) => (v - S.thPrev[i]) / Math.max(dt, 1e-3));
  S.thPrev = S.th.slice();
}

function collisions(pts, tip) {
  const hits = new Set();
  S.pillars.forEach((p, k) => {
    const near = (q, rad) => q[2] <= p.h + rad && Math.hypot(q[0] - p.x, q[1] - p.y) < p.r + rad;
    for (let i = 0; i + 1 < pts.length && !hits.has(k); i++)
      for (let s = 0; s <= 12; s++) {
        const t = s / 12, q = add(pts[i], scale(sub(pts[i + 1], pts[i]), t));
        if (near(q, 0.035)) { hits.add(k); break; }
      }
    if (near(tip, 0.06)) hits.add(k);
  });
  return [...hits];
}

// ------------------------------------------------------------------ drawing
function draw() {
  const arm = S.arm, G = arm.frames(S.th), pts = arm.skeleton(S.th, G), axes = arm.axesWorld(S.th, G);
  const Tee = matmul(G[arm.dof], arm.M), tip = se3.pos(Tee);
  for (let k = 0; k < R3.links.length; k++) {
    const a = v3(pts[k]), b = v3(pts[k + 1]), d = b.clone().sub(a), L = d.length(), m = R3.links[k];
    m.visible = L > 1e-4;
    if (m.visible) { m.position.copy(a).addScaledVector(d, 0.5); m.quaternion.setFromUnitVectors(Y, d.normalize()); m.scale.set(1, L, 1); }
  }
  const showAxes = $('vAxes').checked;
  R3.joints.forEach((m, i) => {
    const p = v3(pts[i + 1]), d = v3(axes[i]);
    m.position.copy(p); m.quaternion.setFromUnitVectors(Y, d);
    const l = R3.axes[i]; l.visible = showAxes;
    if (showAxes) {
      const pa = l.geometry.attributes.position;
      const A = p.clone().addScaledVector(d, -0.45), B = p.clone().addScaledVector(d, 0.45);
      pa.setXYZ(0, A.x, A.y, A.z); pa.setXYZ(1, B.x, B.y, B.z); pa.needsUpdate = true;
      l.computeLineDistances(); l.geometry.computeBoundingSphere();
    }
  });
  R3.ee.matrix.copy(toM4(Tee)); R3.ee.matrixWorldNeedsUpdate = true;
  R3.eeTriad.visible = R3.world.visible = $('vFrames').checked;

  const info = arm.analysis(S.th); S.info = info;
  R3.ell.visible = $('vEll').checked;
  if (R3.ell.visible) {
    const { radii, axes: E } = info.ellipsoid, k = 0.25;
    const col = (j) => v3([E[0][j], E[1][j], E[2][j]]).multiplyScalar(Math.max(radii[j] * k, 1e-3));
    const m = new THREE.Matrix4().makeBasis(col(0), col(1), col(2)); m.setPosition(v3(tip));
    R3.ell.matrix.copy(m); R3.ell.matrixWorldNeedsUpdate = true;
  }

  targetObj.visible = gizmo.visible = gizmo.enabled = S.mode === 'ik';
  if (S.mode === 'ik' && !S.dragging) {
    const m = toM4(S.target); m.decompose(targetObj.position, targetObj.quaternion, targetObj.scale);
  }

  // trail
  const last = S.trail[S.trail.length - 1];
  if (!last || norm(sub(last, tip)) > 0.002) { S.trail.push(tip); if (S.trail.length > MAXT) S.trail.shift(); }
  const show = $('vTrail').checked;
  [trail3, trailFloor].forEach((l, j) => {
    l.visible = show;
    const a = l.geometry.attributes.position;
    S.trail.forEach((p, i) => a.setXYZ(i, p[0], p[1], j ? 0.002 : p[2]));
    a.needsUpdate = true; l.geometry.setDrawRange(0, S.trail.length);
  });

  S.liftQ = so3.liftStep(S.liftQ, se3.rot(Tee));
  S.hits = collisions(pts, tip);
  S.pillars.forEach((p, k) => { if (p.mesh) p.mesh.material = S.hits.includes(k) ? mat.pillarHit : mat.pillar; });
  return { Tee, tip, info };
}

// ------------------------------------------------------------------ readouts (throttled)
let lastUI = 0;
function readouts({ Tee, tip, info }) {
  syncSliders(false);
  const arm = S.arm;
  const Vs = matvec(info.Js, S.thDot);
  const vTip = sub(Vs.slice(0, 3), so3.hat(Vs.slice(3)).map((r) => dot(r, tip)));      // point velocity v + ω×p
  const rv = so3.log(se3.rot(Tee));
  $('hud').innerHTML = `<div><b>tool x</b>${f(tip[0] * 1000, 1)} mm</div><div><b>tool y</b>${f(tip[1] * 1000, 1)} mm</div>
    <div><b>tool z</b>${f(tip[2] * 1000, 1)} mm</div><div><b>rotation</b>${f(norm(rv) * DEG, 1)}° about (${unit(rv).map((x) => f(x, 2)).join(', ')})</div>
    <div><b>speed</b>${f(norm(vTip), 3)} m/s</div><div><b>w(θ)</b>${info.manipulability.toExponential(2)}</div>`;

  const chips = [];
  const svMin = S.mode === 'ik' && S.ikMode === 'position' || arm.dof < 6 ? info.pointSv[2] : info.sv[info.sv.length - 1];
  if (S.play) chips.push(`<span class="chip">Playing waypoint ${S.play.k + 1} of ${S.wps.length}</span>`);
  if (S.mode === 'ik') chips.push(S.ikErr < 1e-3 ? '<span class="chip ok">On target</span>' : `<span class="chip warn">Target out of reach · ${(S.ikErr * 1000).toFixed(0)} mm off</span>`);
  if (svMin < 0.02) chips.push(`<span class="chip warn">Near a singularity · σ_min ${svMin.toFixed(3)}</span>`);
  const atLim = S.th.map((v, i) => i).filter((i) => S.th[i] <= arm.limits[i][0] + 1e-3 || S.th[i] >= arm.limits[i][1] - 1e-3);
  if (atLim.length) chips.push(`<span class="chip warn">Joint limit: ${atLim.map((i) => i + 1).join(', ')}</span>`);
  if (S.hits.length) chips.push(`<span class="chip warn">Collision with pillar ${S.hits.map((k) => LETTERS[k]).join(', ')}</span>`);
  if (S.play?.msgs.length) chips.push(`<span class="chip warn">${esc(S.play.msgs[S.play.msgs.length - 1])}</span>`);
  $('status').innerHTML = chips.join('');

  if (!$('math').hidden) mathTab(Tee, info, Vs);
  if (!$('program').hidden) topoPanel();
}

function mathTab(Tee, info, Vs) {
  $('Tmat').innerHTML = Tee.flat().map((v) => `<span>${f(v, 3)}</span>`).join('');
  const J = info.Js, mx = Math.max(maxAbs(J), 1e-9), rows = ['v_x', 'v_y', 'v_z', 'ω_x', 'ω_y', 'ω_z'];
  $('Jtab').innerHTML = `<tr><th></th>${S.th.map((_, i) => `<th>J${i + 1}</th>`).join('')}<th>V<sub>s</sub></th></tr>` +
    J.map((r, i) => `<tr><th>${rows[i]}</th>${r.map((v) => `<td style="background:color-mix(in srgb,#c8371e ${Math.round((Math.abs(v) / mx) * 38)}%,transparent)">${f(v, 3)}</td>`).join('')}<td>${f(Vs[i], 3)}</td></tr>`).join('');
  const s0 = info.sv[0] || 1;
  $('svBars').innerHTML = info.sv.map((s, i) => `<div class="bar${s < 0.02 ? ' low' : ''}"><span>σ${i + 1}</span><i style="width:${Math.max(0.5, (s / s0) * 100)}%"></i><span>${s.toFixed(3)}</span></div>`).join('');
  const rank = info.sv.filter((s) => s > 1e-6).length;
  $('manip').innerHTML = `<b>w = √det(JJᵀ)</b><span>${info.manipulability.toExponential(3)}</span>
    <b>condition κ</b><span>${isFinite(info.cond) ? info.cond.toFixed(1) : '∞ (singular)'}</span>
    <b>rank J<sub>s</sub></b><span>${rank} of ${Math.min(6, S.arm.dof)}${S.arm.dof > 6 ? ` · ${S.arm.dof - 6}-dim self-motion` : ''}</span>
    <b>tool ellipsoid</b><span>radii ${info.ellipsoid.radii.map((r) => r.toFixed(3)).join(', ')} (m/s per rad/s)</span>`;
  const q = S.liftQ, back = so3.geodesicDistance(S.R0, se3.rot(Tee)) * DEG, sg = dot(q, S.liftQ0);
  $('lift').innerHTML = `<b>lift q(t)</b><span>(${q.map((x) => f(x, 3)).join(', ')})</span>
    <b>start q₀</b><span>(${S.liftQ0.map((x) => f(x, 3)).join(', ')})</span>
    <b>d(R, R₀)</b><span>${back.toFixed(1)}°</span>
    <b>class</b><span>${back < 2 ? (sg > 0 ? 'back at +q₀ · contractible loop' : 'back at −q₀ · non-contractible loop (the belt trick)') : 'away from the start orientation'}</span>`;
}

function topoPanel() {
  const obs = S.pillars.map((p) => [p.x, p.y]);
  const path = S.trail.map((p) => [p[0], p[1]]);
  if (!obs.length || path.length < 2) { $('topo').innerHTML = '<p class="empty">Move the tool to draw a path.</p>'; return; }
  const word = hom.reducedWord(path, obs), wind = hom.windingSignature(path, obs), ab = hom.abelianize(word, obs.length);
  let cmp = '';
  if (S.ref && S.ref.length > 1) {
    const ends = Math.hypot(...sub(S.ref[0], path[0])) < 0.02 && Math.hypot(...sub(S.ref.at(-1), path.at(-1))) < 0.02;
    const wr = hom.reducedWord(S.ref, obs);
    const same = wr.join() === word.join();
    const sameH = hom.windingSignature(S.ref, obs).every((v, i) => Math.abs(v - wind[i]) < 1e-3);
    cmp = ends ? `<b>vs reference</b><span>${same ? 'homotopic' : 'not homotopic'}, ${sameH ? 'homologous' : 'not homologous'} (reference word ${esc(hom.wordToStr(wr))})</span>`
      : `<b>vs reference</b><span>endpoints differ — move the tool back to compare</span>`;
  }
  $('topo').innerHTML = `<div class="hint">Reduced word of the floor path</div><div class="word">${esc(hom.wordToStr(word))}</div>
    <div class="kv"><b>winding</b><span>${wind.map((v, i) => `${LETTERS[i]}: ${v.toFixed(2)}`).join(' · ')}</span>
    <b>abelianised</b><span>(${ab.join(', ')}) ∈ ℤ<sup>${obs.length}</sup></span>${cmp}</div>`;
}

// ------------------------------------------------------------------ main loop
let tPrev = performance.now();
function frame(t) {
  const dt = Math.min(0.05, (t - tPrev) / 1000); tPrev = t;
  step(dt);
  const st = draw();
  if (t - lastUI > 100) { lastUI = t; readouts(st); }
  orbit.update();
  renderer.render(scene, camera);
  requestAnimationFrame(frame);
}

applyTheme();
loadPreset('didactic6');
setMode('fk');
$('loading').remove();
requestAnimationFrame(frame);
window.__armlab = S;   // handy for the console
}
