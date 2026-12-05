# Arm Lab


This repositery consists of two parts; the first one is a topological Motion Planner and the second one is a Rigid Body Motion tracker. 
The main documentation used for this project is the book _Modern Robotics, Mechanics, Planning, and Control_ by Kevin M. Lynch and Frank C. Park.

Both parts of this project rely on the group structures (and methods) of the Lie groups $SO(3)$ and $SE(3)$

The end product is a browser simulator accessible on [text](https://www.lorisdevos.com/RoboticProj/) that displays all of the theory.

## Topological Motion Planner

This part studies the geometry and topology of the configuration space, how the free space arround obstacles splits trajectories into distinct homotopy classes, and wetheer that topological structure actually helps a planner.

Here a configuration space is an orientation $\mathcal{C} = SO(3)$ or a full pose $\mathcal{C} = SE(3)$.
These spaces are curved and topologically non trivial, $SO(3) \cong \mathbb{RP}^3$ and $S^3$ sits above it as its universal cover, already $\pi_1(SO(3)) = \mathbb{Z}/2$.




## Rigid Body Motion

This part computes the kinematics of serial manipulators: _forward kinematics_, _inverse kinematics_ (analytic and numerical), _Jacobians_ and _trajectories_.
Everything is written in the product-of-exponentials (PoE) form of _Modern Robotics_ (chapters 3 to 6), so a robot is nothing more than a list of screw axes and a home pose.
The theory behind each function is summarised in [`documentation/Rigid_Body_Motion.md`](documentation/Rigid_Body_Motion.md).
 
All the code builds on `maths/so3.py` and `maths/se3.py`; they are the bedrock of this project.

### Conventions
 
- A pose is a $4\times 4$ numpy array $T = \begin{bmatrix} R & p \\ 0 & 1 \end{bmatrix} \in SE(3)$, built with `se3.make(R, p)` and taken apart with `se3.split(T)`.
- Twists and screw axes are 6-vectors ordered **$(v, \omega)$**, linear part first. _Modern Robotics_ orders them $(\omega, v)$, so the adjoint matrix and the rows of the Jacobians appear here with their blocks swapped compared with the book.
- Angles are in radians; lengths in whatever unit you use for the robot (metres in the examples).

### The building blocks: `maths/so3.py` and `maths/se3.py`
 
| Function | What it does | _Modern Robotics_ |
|---|---|---|
| `so3.hat`, `so3.vee` | $\mathbb{R}^3 \leftrightarrow \mathfrak{so}(3)$, the skew-symmetric matrix $[\omega]$ | §3.2.2 |
| `so3.exp`, `so3.log` | Rodrigues' formula and its inverse, with the $\theta \approx 0$ and $\theta \approx \pi$ cases handled | §3.2.3 |
| `so3.matrix_to_quat`, `quat_slerp`, `loop_lift` | unit quaternions, the double cover $S^3 \to SO(3)$ | Appendix B |
| `se3.exp`, `se3.log` | $\mathfrak{se}(3) \leftrightarrow SE(3)$, through the left Jacobian $V(\phi)$ (`se3.left_jacobian`) | §3.3.3 |
| `se3.inverse` | $T^{-1} = \begin{bmatrix} R^T & -R^Tp \\ 0 & 1 \end{bmatrix}$ without a general matrix inverse | §3.3.1 |
| `se3.adjoint` | $[\mathrm{Ad}_T] = \begin{bmatrix} R & [p]R \\ 0 & R \end{bmatrix}$, changes the frame a twist is written in | §3.3.2 |
| `se3.screw_interpolate` | $T_0\, e^{t \log(T_0^{-1}T_1)}$, the constant-twist (screw) path from $T_0$ to $T_1$ | §9.2.1 |
| `se3.decoupled_interpolate` | straight line for the position, slerp for the rotation | §9.2.1 |
| `se3.geodesic_distance` | weighted norm of $\log(T_0^{-1}T_1)$ (no bi-invariant metric exists on $SE(3)$) | |

### `kinematics.py`: the `Manipulator` class
 
A manipulator is stored as its screw axes $\mathcal{S}_1, \dots, \mathcal{S}_n$ (expressed in the base frame at the zero configuration) and its home pose $M$.
For a revolute joint with unit axis $\hat\omega$ passing through a point $q$, `screw_axis(omega, q)` returns $\mathcal{S} = (-\hat\omega \times q,\ \hat\omega)$, so a revolute arm is described by one pair $(\hat\omega, q)$ per joint:
```python
import numpy as np
from maths import se3
import kinematics
 
L1, L2, L3, L4 = 0.40, 0.40, 0.20, 0.10          # the didactic arm of animations.py
joints = [([0, 0, 1], [0, 0, 0]),                # base
          ([0, 1, 0], [0, 0, L1]),               # shoulder
          ([0, 1, 0], [0, 0, L1 + L2]),          # elbow
          ([0, 0, 1], [0, 0, L1 + L2 + L3]),     # spherical wrist: z, y, z axes
          ([0, 1, 0], [0, 0, L1 + L2 + L3]),     #   through one point,
          ([0, 0, 1], [0, 0, L1 + L2 + L3])]     #   the wrist centre
M = se3.make(np.eye(3), [0, 0, L1 + L2 + L3 + L4])
arm = kinematics.Manipulator.from_revolute(joints, M, name="didactic_6dof")
 
theta = np.radians([0, 30, 60, 0, 60, 0])
T = arm.fk(theta)                                # end-effector pose in SE(3)
J = arm.space_jacobian(theta)                    # 6 x 6, rows (v, w)
arm.validate()                                   # analytic vs finite-difference Jacobian, ~1e-9
theta_ik, ok = arm.numerical_ik(T, seed=1)       # Newton-Raphson back to a configuration
path = arm.cartesian_trajectory(theta, np.zeros(6), n=20)   # 20 poses along a screw motion
```
Run it from the root of the repository (so that `maths` is importable).
Optional constructor arguments: `joint_limits`, an $n \times 2$ array of $[\theta_{\min}, \theta_{\max}]$ used by the IK and reachability checks, and `draw_points`, the points `skeleton()` draws.
Prismatic joints work too: build them with `Manipulator(screws, M)` and the screw $(\hat v, 0)$. Note that `numerical_ik` wraps every joint value to $[-\pi, \pi)$.

| Method | What it computes | _Modern Robotics_ |
|---|---|---|
| `fk(theta)` | $T(\theta) = e^{[\mathcal{S}_1]\theta_1} \cdots e^{[\mathcal{S}_n]\theta_n} M$, one `se3.exp` per joint | §4.1.1 |
| `ee_position(theta)` | the translation part of `fk` | |
| `skeleton(theta)` | the arm's drawing points carried along by the partial products $e^{[\mathcal{S}_1]\theta_1}\cdots e^{[\mathcal{S}_k]\theta_k}$ | |
| `max_reach()` | sum of the link lengths: a sphere no pose outside of can be reached | |
| `space_jacobian(theta)` | $J_{s,i} = [\mathrm{Ad}_{e^{[\mathcal{S}_1]\theta_1}\cdots e^{[\mathcal{S}_{i-1}]\theta_{i-1}}}]\,\mathcal{S}_i$, so that $\mathcal{V}_s = J_s\dot\theta$ | §5.1.1 |
| `body_jacobian(theta)` | $J_b = [\mathrm{Ad}_{T^{-1}}]\,J_s$ | §5.1.2, §5.1.4 |
| `finite_diff_space_jacobian(theta)` | column $i$ is $\log\big(T(\theta + \varepsilon e_i)\,T(\theta)^{-1}\big)/\varepsilon$ | |
| `validate()` | largest gap between the two Jacobians above over random configurations: one test of `exp`, `log` and `adjoint` together | |
| `puma_6r(T, L1, a2, a3, tool_offset)` | analytic IK for a PUMA-type arm (no shoulder offset, spherical wrist): up to 8 solutions | §6.1.1 |
| `numerical_ik(T, theta_init, seed)` | Newton–Raphson in the body frame, $\theta \leftarrow \theta + J_b^{\dagger}(\theta)\,\mathcal{V}_b$ with $[\mathcal{V}_b] = \log(T(\theta)^{-1}T_d)$; returns `(theta, converged)` | §6.2 |
| `is_reachable(T)` | reach-sphere test, then `numerical_ik` from several seeds, checked against `fk` and the joint limits | |
| `geodesic_distance(theta_a, theta_b)` | distance between the two end-effector poses on $SE(3)$ | |
| `cartesian_trajectory(theta_a, theta_b, n)` | `n` poses of the screw motion between the two end-effector poses | §9.2.1 |



A few implementation details worth knowing:
 
- **Jacobian columns** are built in a single pass: the loop keeps the running product $e^{[\mathcal{S}_1]\theta_1}\cdots e^{[\mathcal{S}_{i-1}]\theta_{i-1}}$ and applies its adjoint to $\mathcal{S}_i$ before multiplying in the next exponential.
- **Analytic IK** decouples position and orientation. It removes the tool offset to get the wrist centre, solves the base angle and the elbow (law of cosines) for the left/right and up/down branches, then reads the wrist angles as $ZYZ$ Euler angles of $R_{03}^T\, R\, M_R^T$. That gives $2 \times 2 \times 2 = 8$ solutions away from wrist singularities.
- **Numerical IK** uses `np.linalg.pinv`, so it also handles arms with $n \ne 6$. It clamps each step to `max_step` (0.5 rad by default) to stay in the region where the linearisation holds, and finishes by wrapping the angles and clipping them to the joint limits.
- **Singularities** show up as a drop in the rank of $J_s$. For the didactic arm above, $\theta_3 = 0$ (elbow fully stretched) and $\theta_5 = 0$ (wrist axes 4 and 6 aligned) each remove one rank; the zero configuration combines both with a shoulder singularity and has rank 3.
 
`animations.py` uses all of this to render two GIFs with matplotlib: a pose interpolation on $SE(3)$ and an IK tracking demo on the didactic arm.

## Browser simulator

Interactive front end for the maths in this repo. 
Most of the `js` files are line-by-line ports of the Python modules.
The rest is a `js` file to replace numpy and standard `css` & `js` for website:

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
