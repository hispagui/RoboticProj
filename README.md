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

This section focuses on the kinematics of manipulators (with $n$ rotational joints), it computes _forward kinematics_, _inverse kinematics_ and _jacobians_, ...

All the code builds on `se3.py` and `so3.py`, they are the bedrock of this project. 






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
