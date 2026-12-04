// robots.js : preset arms, all written as joint lists {type, axis w, point q on the axis, limits} + home pose M.
// Lengths in metres, angles in radians. Any of them can be edited in the Build tab.
const d = Math.PI / 180;
const R = (axis, point, lo = -180, hi = 180, name) => ({ type: 'R', axis, point, limits: [lo * d, hi * d], name });
const P = (axis, point, lo, hi, name) => ({ type: 'P', axis, point, limits: [lo, hi], name });

export const PRESETS = {
  didactic6: {
    name: 'Didactic 6R',
    note: 'The practice_6dof arm from animations.py: shoulder, elbow, spherical wrist.',
    joints: [
      R([0, 0, 1], [0, 0, 0], -180, 180, 'base'),
      R([0, 1, 0], [0, 0, 0.4], -120, 120, 'shoulder'),
      R([0, 1, 0], [0, 0, 0.8], -150, 150, 'elbow'),
      R([0, 0, 1], [0, 0, 1.0], -180, 180, 'wrist 1'),
      R([0, 1, 0], [0, 0, 1.0], -120, 120, 'wrist 2'),
      R([0, 0, 1], [0, 0, 1.0], -180, 180, 'wrist 3'),
    ],
    home: { position: [0, 0, 1.1], rotvec: [0, 0, 0] },
    start: [0, 30, 60, 0, 60, 0].map((v) => v * d),
  },
  ur5: {
    name: 'UR5-style 6R',
    note: 'Universal Robots UR5 screw axes, Modern Robotics Example 4.5 (offset wrist, no closed-form spherical wrist).',
    joints: [
      R([0, 0, 1], [0, 0, 0], -360, 360, 'base'),
      R([0, 1, 0], [0, 0, 0.089], -360, 360, 'shoulder'),
      R([0, 1, 0], [0.425, 0, 0.089], -180, 180, 'elbow'),
      R([0, 1, 0], [0.817, 0, 0.089], -360, 360, 'wrist 1'),
      R([0, 0, -1], [0.817, 0.109, 0.089], -360, 360, 'wrist 2'),
      R([0, 1, 0], [0.817, 0.109, -0.006], -360, 360, 'wrist 3'),
    ],
    home: { position: [0.817, 0.191, -0.006], rotvec: [0, Math.PI / Math.SQRT2, Math.PI / Math.SQRT2] }, // log of [[-1,0,0],[0,0,1],[0,1,0]]
    start: [0, -60, 90, -30, 90, 0].map((v) => v * d),
    baseZ: 0,
  },
  panda7: {
    name: '7-DOF redundant',
    note: 'Panda-style 7R arm: one more joint than SE(3) needs, so IK has a 1-D family of solutions.',
    joints: [
      R([0, 0, 1], [0, 0, 0.333], -166, 166, 'j1'),
      R([0, 1, 0], [0, 0, 0.333], -101, 101, 'j2'),
      R([0, 0, 1], [0, 0, 0.649], -166, 166, 'j3'),
      R([0, -1, 0], [0.0825, 0, 0.649], -176, -4, 'j4'),
      R([0, 0, 1], [0, 0, 1.033], -166, 166, 'j5'),
      R([0, -1, 0], [0, 0, 1.033], -1, 215, 'j6'),
      R([0, 0, -1], [0.088, 0, 1.033], -166, 166, 'j7'),
    ],
    home: { position: [0.088, 0, 0.926], rotvec: [Math.PI, 0, 0] },
    start: [0, -20, 0, -120, 0, 100, 45].map((v) => v * d),
  },
  scara: {
    name: 'SCARA (RRPR)',
    note: 'Two horizontal revolute links, a vertical prismatic quill and a tool roll.',
    joints: [
      R([0, 0, 1], [0, 0, 0.45], -150, 150, 'j1'),
      R([0, 0, 1], [0.35, 0, 0.45], -145, 145, 'j2'),
      P([0, 0, -1], [0.6, 0, 0.45], 0, 0.3, 'quill'),
      R([0, 0, 1], [0.6, 0, 0.3], -180, 180, 'roll'),
    ],
    home: { position: [0.6, 0, 0.25], rotvec: [Math.PI, 0, 0] },
    start: [30 * d, -60 * d, 0.1, 0],
  },
  rrr: {
    name: '3R articulated',
    note: 'Position-only arm: 3 joints cannot reach all of SE(3), so IK runs in position mode.',
    joints: [
      R([0, 0, 1], [0, 0, 0], -180, 180, 'base'),
      R([0, 1, 0], [0, 0, 0.3], -100, 100, 'shoulder'),
      R([0, 1, 0], [0, 0, 0.65], -150, 150, 'elbow'),
    ],
    home: { position: [0, 0, 0.95], rotvec: [0, 0, 0] },
    start: [0, 35, 70].map((v) => v * d),
  },
};

export const clone = (o) => JSON.parse(JSON.stringify(o));
