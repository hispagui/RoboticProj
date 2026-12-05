These notes are inspired by the incredibly weel written book _Modern Robotics : Mechanics, Plannning and Control_ by Kevin M. Lynch and Frank C. Park.
(freely available on [https://hades.mech.northwestern.edu/images/7/7f/MR.pdf](https://hades.mech.northwestern.edu/images/7/7f/MR.pdf))

Use of $SE(3)$ and $SO(3)$ Lie groups to encode some of the key concepts of rotations and rigid-body motions in 3D.

__Notations :__ Suppose we have a robot consisting of $n$ links. 

$\cdot$ The link reference frames are respectively labeled $\{1\}, \{2\}, ..., \{n\}$, with $\{0\} = \{b\}$ being the base frame and $\{e\}$ being the end-effector's frame attached to the last link. The link lengths are denoted by $L_1, L_2, ..., L_n$, and the joint angles are given by $\theta_1, \theta_2, ..., \theta_n$.

$\cdot$ The matrices $T_{bm} \in SE(3)$ denotes the configuration of the (body) frame $\{m\}$ as seen from the base frame $\{b\}$. 
The pose $T$ (often $T = T_{0n}$) of the end-effector frame is a function of all of $L_i$ and $\theta_i$ for $i \in [1,n]$. 
We denote $M \in SE(3)$ the configuration of the end-effector relative to the base frame when the robot is in its zero position (all the joint angles have value zero).

$\cdot$ Joints are often described as _screws_ and denoted $\mathcal{S} = \{\omega, v\} \in \mathbb{R}^6$.
For a revolute joint, $\omega$ is a unit vector in the direction of the joint axis and $v = -\omega \times q$, where $q$ is any point on the axis.
For a prismatic joint, $\omega = 0$ and $v$ is a unit vector in the direction of motion.
In the code the linear part comes first (_Modern Robotics_ writes $\mathcal{S} = (\omega, v)$).

$\cdot$ We will denote the _skew-symmetric matrix_ associated with $\omega\in\mathbb{R}^3$ and $\mathcal{S}$ respectively by $[w]$ and $[\mathcal{S}]$.
```math
[\mathcal{S}] = \begin{bmatrix} [\omega] & v \\ 0 & 0 \end{bmatrix} \in se(3).
```

$\cdot$ A _twist_ $\mathcal{V} = (v, \omega)$ is the velocity of a rigid body: $\omega$ is its angular velocity and $v$ the linear velocity of the point of the body currently at the origin of the frame it is written in. A screw axis is a twist normalised to unit speed, and a twist is a screw axis times a joint velocity: $\mathcal{V} = \mathcal{S}\dot\theta$.

$\cdot$ The _adjoint map_ of $T = (R, p)$ changes the frame a twist is written in, $\mathcal{V}_a = [\mathrm{Ad}_{T_{ab}}]\mathcal{V}_b$, with (in our $(v,\omega)$ ordering)
```math
[\mathrm{Ad}_T] = \begin{bmatrix} R & [p]R \\ 0 & R \end{bmatrix} \in \mathbb{R}^{6\times 6}.
```
Equivalently, $[\mathrm{Ad}_T]\mathcal{S}$ is the 6-vector whose $4\times4$ matrix is $T[\mathcal{S}]T^{-1}$.



In the following we will use the exponential coordinate representation : 

```math
\exp :  [\mathcal{S}]\theta \longrightarrow T \in SE(3)
```

```math
\log : T \longrightarrow [\mathcal{S}]\theta \in se(3).
```

And we have $\exp([\mathcal{S}]\theta) = e^{[\mathcal{S}]\theta} = I + [\mathcal{S}]\theta + [\mathcal{S}]^2\frac{\theta^2}{2!} + [\mathcal{S}]^3\frac{\theta^3}{3!} + ...$

For $\|\omega\| = 1$ the series sums in closed form (_Modern Robotics_ §3.3.3):
```math
e^{[\mathcal{S}]\theta} = \begin{bmatrix} e^{[\omega]\theta} & \big(I\theta + (1-\cos\theta)[\omega] + (\theta - \sin\theta)[\omega]^2\big)v \\ 0 & 1 \end{bmatrix},
\qquad e^{[\omega]\theta} = I + \sin\theta\,[\omega] + (1-\cos\theta)[\omega]^2 .
```
The second formula is Rodrigues' formula. The matrix in front of $v$ is $\theta$ times the _left Jacobian_ $V(\omega\theta)$ of $SO(3)$. 

# Forward Kinematics
Answers the question, what is the end effector's pose $T$ given the joint angles $\theta_i$ and the link lengths $L_i$ ?

Idea : One can combine consecutive transformations, $T_{01} T_{12} T_{23} = T_{03}$

## The Product of Exponentials Formula
There exist two formulations of this formula; in the base frame and in the end-effector frame.

In the base frame, we call this equation the _space form_ :

$\cdot$ Suppose joint $n$ is displaced by to some joint value $\theta_n$. The end-effector frame $M$ then undergoes a displacement of the form 
```math 
T = e^{[\mathcal{S}_n]\theta_n}M, \: where \: T \in SE(3)
``` 
is the new configuration of the end-effector frame.

$\cdot$ If we assume that the joint $n-1$ is also allowed to move, then the end-effector undergoes a displacement of the form 
```math
T = e^{[\mathcal{S}_{n-1}]\theta_{n-1}}(e^{[\mathcal{S}_n]\theta_n}M)
```

$\cdot$ Continuing this reasonning and allowing all joints to move, it follows that 
```math
T(\theta) =  e^{[\mathcal{S}_{1}]\theta_{1}} ... e^{[\mathcal{S}_{n-1}]\theta_{n-1}} e^{[\mathcal{S}_n]\theta_n}M.
```

The order matters: moving a distal joint does not move the axes of the proximal joints, so every $\mathcal{S}_i$ can be written once and for all in the base frame at the zero configuration (_Modern Robotics_ §4.1.1).

In the end-effector frame, this representation is called the _body form_:
Using $e^{M^{-1}PM} = M^{-1}e^P M$, the above formula yields
```math
\begin{aligned}
T(\theta)
    &= e^{[\mathcal{S}_{1}]\theta_{1}} ... e^{[\mathcal{S}_n]\theta_n}M \\
    &= e^{[\mathcal{S}_{1}]\theta_{1}} ... Me^{M^{-1}[\mathcal{S}_n]M\theta_n} \\
    &= e^{[\mathcal{S}_{1}]\theta_{1}} ... Me^{M^{-1}[\mathcal{S}_{n-1}]M\theta_{n-1}} e^{M^{-1}[\mathcal{S}_n]M\theta_n}\\
    &= M e^{M^{-1}[\mathcal{S}_{1}]M\theta_{1}} ... e^{M^{-1}[\mathcal{S}_n]M\theta_n}\\
    &= M e^{[\mathcal{B}_{1}]\theta_{1}} ... e^{[\mathcal{B}_{n}]\theta_{n}}
\end{aligned}
```

where each 
```math 
[\mathcal{B}_i] = [Ad_{M^{-1}}]\mathcal{S}_i
``` 
represents the joint axes as screws axes in the end-effector frame (_Modern Robotics_ §4.1.3).


# Jacobians
We want to find the twist $\mathcal{V}$ of the end-effector from the joint velocities $\dot\theta$.
The map is linear in $\dot\theta$, and its matrix is the _Jacobian_:
```math
\mathcal{V} = J(\theta)\,\dot\theta, \qquad J(\theta) \in \mathbb{R}^{6 \times n}.
```
Column $i$ of $J$ is the twist of the end-effector when $\dot\theta_i = 1$ and every other joint is still (_Modern Robotics_ chapter 5).
 

## Space Jacobian
Differentiating the space form, $\dot T T^{-1} = [\mathcal{V}_s]$, gives
```math
J_{s,1} = \mathcal{S}_1, \qquad
J_{s,i}(\theta) = \big[\mathrm{Ad}_{e^{[\mathcal{S}_1]\theta_1} \cdots e^{[\mathcal{S}_{i-1}]\theta_{i-1}}}\big]\,\mathcal{S}_i \quad (i = 2, \dots, n).
```
In words: column $i$ is screw axis $i$ carried to where the joints _before_ it have moved it.
It does not depend on the joints after it (_Modern Robotics_ §5.1.1).

## Body Jacobian
The twist written in the end-effector frame, $T^{-1}\dot T = [\mathcal{V}_b]$, comes from the body form; the two Jacobians are related by the adjoint of the end-effector pose:
```math
J_b(\theta) = [\mathrm{Ad}_{T^{-1}(\theta)}]\,J_s(\theta), \qquad J_s(\theta) = [\mathrm{Ad}_{T(\theta)}]\,J_b(\theta).
```

## Checking the Jacobian numerically
Write $A = e^{[\mathcal{S}_1]\theta_1}\cdots e^{[\mathcal{S}_{i-1}]\theta_{i-1}}$. Everything after joint $i$ cancels in
```math
T(\theta + \varepsilon e_i)\,T(\theta)^{-1} = A\,e^{[\mathcal{S}_i]\varepsilon}A^{-1} = e^{[\mathrm{Ad}_A\mathcal{S}_i]\,\varepsilon} = e^{[J_{s,i}]\,\varepsilon},
\qquad\text{so}\qquad
J_{s,i}(\theta) = \frac{1}{\varepsilon}\,\log\!\big(T(\theta + \varepsilon e_i)\,T(\theta)^{-1}\big)
```
for _any_ $\varepsilon$ small enough for the log to be defined, not only in the limit.
In code, `finite_diff_space_jacobian` computes the right-hand side and `validate` compares it with the analytic Jacobian on random configurations.
The two agree up to about $10^{-9}$, which is floating-point rounding magnified by $1/\varepsilon$. 

## Singularities and manipulability
A configuration is _singular_ when $J(\theta)$ loses rank: some twist direction can no longer be produced, whatever the joint velocities (_Modern Robotics_ §5.3).
For the didactic 6R arm (base, shoulder, elbow, spherical wrist):
 
- _elbow singularity_: $\theta_3 = 0$, the arm is fully stretched;
- _wrist singularity_: $\theta_5 = 0$, the axes of joints 4 and 6 are aligned and do the same thing;
- _shoulder singularity_: the wrist centre lies on the base axis.
 
Each of the first two removes one rank. The zero configuration has all three and $J_s$ has rank 3 there.
 
How far we are from a singularity is read off the singular values $\sigma_1 \ge \dots \ge \sigma_6$ of $J$ (_Modern Robotics_ §5.4):
 
- the _manipulability ellipsoid_ $\{J\dot\theta : \|\dot\theta\| = 1\}$ has semi-axes $\sigma_i$ along the left singular vectors, i.e. along the eigenvectors of $JJ^T$;
- the _manipulability measure_ is $w = \sqrt{\det(JJ^T)} = \sigma_1 \cdots \sigma_6$, which is zero exactly at singularities;
- the _condition number_ $\sigma_1 / \sigma_6$ is $1$ for an isotropic arm and $\infty$ at a singularity.
 
The simulator shows these live in its Math tab, and draws the ellipsoid of the tool-tip velocity.

# Inverse Kinematics
Given the end-effector's pose $X \in SE(3)$, what are the valid joints angles that such that $T(\theta) = X$?
There can be no solution (out of reach), finitely many (a 6R arm: up to 8 for the PUMA type, up to 16 in general), or a whole family (a redundant arm, $n > 6$).

## Analytic Inverse Kinematics
For the famous PUMA 6R arm (see _Modern Robotics_, 6.1.1). The idea is to _decouple_ position and orientation: the last three axes meet at one point, the _wrist centre_, whose position depends only on $\theta_1, \theta_2, \theta_3$.
In code, `puma_6r` follows these steps (no shoulder offset, upper arm $a_2$, forearm $a_3$, shoulder at height $L_1$, tool at distance $d$ from the wrist centre along the tool's $z$-axis):

1. __Wrist centre.__ With $X = (R, p)$, the wrist centre is $p_w = p - d\,R\hat z$.
 
2. __Base angle.__ The arm lies in the vertical plane through $p_w$, so $\theta_1 = \operatorname{atan2}(p_{w,y}, p_{w,x})$.
The second solution reaches over the shoulder: $\theta_1 + \pi$, with the horizontal distance $r = \sqrt{p_{w,x}^2 + p_{w,y}^2}$ replaced by $-r$.
 
3. __Elbow.__ In that plane the shoulder, the elbow and the wrist centre form a triangle with sides $a_2$, $a_3$ and $\sqrt{r^2 + s^2}$, where $s = p_{w,z} - L_1$. The law of cosines gives
```math
\cos\theta_3 = D = \frac{r^2 + s^2 - a_2^2 - a_3^2}{2a_2a_3}, \qquad \theta_3 = \operatorname{atan2}\big(\pm\sqrt{1 - D^2},\ D\big),
```
elbow-up and elbow-down. If $|D| > 1$ the target is out of reach.

4. Shoulder.__ $\theta_2 = \operatorname{atan2}(r, s) - \operatorname{atan2}\big(a_3\sin\theta_3,\ a_2 + a_3\cos\theta_3\big)$, measured from the vertical.

5. __Wrist.__ Only the rotations of the PoE formula matter here. Writing $R_{03}$ for the rotation of $e^{[\mathcal{S}_1]\theta_1}e^{[\mathcal{S}_2]\theta_2}e^{[\mathcal{S}_3]\theta_3}$ and $R_M$ for that of $M$, the wrist must produce
```math
\mathrm{Rot}(\hat z, \theta_4)\,\mathrm{Rot}(\hat y, \theta_5)\,\mathrm{Rot}(\hat z, \theta_6) = R_{03}^T\, R\, R_M^T ,
```
so $(\theta_4, \theta_5, \theta_6)$ are the $ZYZ$ Euler angles of the right-hand side (`_wrist_zyz`, _Modern Robotics_ Appendix B).
There are two of them, $(\alpha, \beta, \gamma)$ and $(\alpha + \pi, -\beta, \gamma + \pi)$, except when $\sin\beta = 0$ (wrist singularity): there only $\theta_4 + \theta_6$ (if $\beta = 0$) or $\theta_4 - \theta_6$ (if $\beta = \pi$) is determined, and the code returns one representative.

Two base angles, two elbows and two wrists: $2 \times 2 \times 2 = 8$ solutions in general.

## Numerical Inverse Kinematics
When no closed form exists (an offset wrist like the UR5, a redundant arm), we use the Newton–Raphson method:
make an initial guess, tweak the guess through iterations and get closer to the actual solution.
The tweaking makes use of the (pseudo-)inverse of the Jacobian (so we need $T(\theta)$ to be differentiable, which a PoE product is).

__Newton–Raphson in one line.__ To solve $f(\theta) = x_d$, linearise $f$ around the current guess, $x_d \approx f(\theta^i) + J(\theta^i)\,\Delta\theta$, and take $\theta^{i+1} = \theta^i + J^\dagger(\theta^i)\,(x_d - f(\theta^i))$.
 
__On $SE(3)$__ the error $x_d - f(\theta)$ makes no sense (poses can't be subtracted), so it is replaced by the twist that takes the current pose to the target in one unit of time, written in the end-effector frame:
```math
[\mathcal{V}_b] = \log\!\big(T(\theta^i)^{-1}\,X\big).
```
Since $\mathcal{V}_b$ is written in the body frame, it pairs with the body Jacobian. The algorithm (`numerical_ik`, _Modern Robotics_ §6.2) is:

1. __Initialisation:__ an initial guess $\theta^0$ (given, or random from a `seed`); set $i = 0$.
2. __Error:__ $[\mathcal{V}_b] = \log(T(\theta^i)^{-1}X)$. Stop if $\|\omega_b\| < \varepsilon_\omega$ and $\|v_b\| < \varepsilon_v$.
3. __Step:__ $\Delta\theta = J_b^\dagger(\theta^i)\,\mathcal{V}_b$, scaled down to length `max_step` if it is longer (the linearisation only holds near $\theta^i$).
4. $\theta^{i+1} = \theta^i + \Delta\theta$, increment $i$, go back to 2.
 
The _Moore–Penrose pseudo-inverse_ $J^\dagger$ covers every shape of Jacobian:
 
- $n = 6$ and full rank: $J^\dagger = J^{-1}$;
- $n > 6$ (redundant): $J^\dagger = J^T(JJ^T)^{-1}$, the _smallest_ joint step that produces $\mathcal{V}_b$;
- $n < 6$: $J^\dagger = (J^TJ)^{-1}J^T$, the step that comes _closest_ to $\mathcal{V}_b$ in the least-squares sense.

Remarks:
 
- Newton–Raphson converges fast (quadratically) near a solution, but only to the solution closest to the initial guess, and it can fail from a bad one. `is_reachable` therefore restarts from several random seeds, then checks the result with `fk` and against the joint limits.
- Near a singularity $J^\dagger$ blows up (it divides by small singular values). The simulator uses _damped least squares_ instead, $\Delta\theta = J^T(JJ^T + \lambda^2 I)^{-1}\mathcal{V}$, which trades a little accuracy for bounded steps.


### From velocities back to joints: resolved-rate control
The same inversion drives the arm at a commanded velocity. To move the tool with twist $\mathcal{V}_s$, integrate
```math
\dot\theta = J_s^\dagger(\theta)\,\mathcal{V}_s .
```
To move the tool tip $p$ with linear velocity $\dot p$ and angular velocity $\omega$, use the twist $\mathcal{V}_s = (\dot p - \omega \times p,\ \omega)$, because the point of the body at $p$ moves with velocity $v_s + \omega_s \times p$.
This is the _Jog_ mode of the simulator.

# Trajectories
Between two poses $T_0$ and $T_1$, the natural path on $SE(3)$ is the _screw motion_ that follows a constant twist (_Modern Robotics_ §9.2.1):
```math
T(t) = T_0\,e^{\log(T_0^{-1}T_1)\,t}, \qquad t \in [0, 1].
```
It is the $SE(3)$ analogue of a straight line: the tool rotates about and slides along one fixed screw axis, so in general the tool tip does _not_ move in a straight line.
The _decoupled_ alternative interpolates the position linearly and the rotation with slerp, so the tip _does_ move in a straight line.
 
A path only says _where_ to go. A _time scaling_ $s(t)$ says how fast: the simulator uses the cubic $s(t) = 3t^2 - 2t^3$, which starts and ends at rest ($\dot s(0) = \dot s(1) = 0$) (_Modern Robotics_ §9.2.2).
 



