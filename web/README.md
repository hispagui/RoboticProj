# Arm Lab — browser simulator

Interactive front end for the maths in this repo. Open `index.html` through any static server
(`python3 -m http.server` from this folder, then http://localhost:8000). Three.js loads from jsDelivr.

The kinematics in `js/` is a line-by-line port of the Python modules:

| Python | JavaScript | What it does |
|---|---|---|
| `maths/so3.py` | `js/so3.js` | hat/vee, exp/log, quaternions, slerp, lift to S³ |
| `maths/se3.py` | `js/se3.js` | exp/log, adjoint, screw and decoupled interpolation |
| `kinematics.py` | `js/kinematics.js` | PoE forward kinematics, space/body Jacobians, Newton–Raphson IK, plus DLS tracking, resolved-rate control, manipulability |
| `maths/homotopy.py` | `js/homotopy.js` | reduced words in F_n, winding signature |

`tests/cross_check.py` runs both versions on the same inputs; they agree to ~1e-15.

Features: preset arms (didactic 6R, UR5-style, 7-DOF redundant, SCARA, 3R) or your own revolute/prismatic
chain (Build tab, JSON import/export); joint sliders, draggable IK target, Cartesian jogging (θ̇ = J⁺V);
waypoint programs with joint / screw (SE(3) geodesic) / linear+slerp moves; pillar obstacles with collision
checks and the homotopy word of the tool path; live J_s, singular values, manipulability ellipsoid; the
S³ lift of the tool orientation (the 360° belt trick).
