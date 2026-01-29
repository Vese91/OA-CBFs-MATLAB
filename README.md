# OA-CBFs-MATLAB

*INTRODUCTION*

MATLAB class for simulating a differential-drive mobile robot. Includes PID control, CBF-based obstacle avoidance using a novel repulsive potential that avoids higher-order CBFs, friction modeling, and 2D visualization for research and education.

*MATHEMATICS*

CBFs are applied in the context of (nonlinear) dynamic systems of the form $\dot{x} = f(x) + g(x)u$ where $x\in R^n$ is the system state, $u \in R^m$ is a bounded piecewise constant input, and $f,g:R^n \rightarrow R^n$ are assumed to be Lipschitz-continuous. In this case, the system is represented by the robot kinematics given by

$\dot{x} = v \cos\theta, \dot{y} = v\sin\theta, \dot{\theta} = \omega$

therefore $f(x) = 0$, $g(x) = [\cos\theta \, 0; \sin\theta \, 0; 0 \, 1]^\top$ and $u = [v, \omega]^\top$. Obstacle are equipped with artificial repulsive potentials, in particular <em> Standard potential </em> $U_{sota}(x)$, <em> Superquadric potential </em> $U_{sq}(x)$ and <em> Novel potential </em> $U_{new}(x)$, and suitable CBFs are computed according to [1]. An article describing the entire framework for the code will be available soon.

[1] Singletary et al. (2021) "Comparative analysis of control barrier functions and artificial potential fields for obstacle avoidance" in 2021 IEEE/RSJ International Conference on Intelligent Robots and Systems (IROS), pp. 8129–8136. IEEE, 2021.

# Dependencies
MATLAB R2024 or newer version. The following toolboxes are required.

Optimization Toolbox: to use "fmincon".

Robotics Systems Toolbox: to use "controllerPurePursuit" and "rateControl".

# Usage 
1) Open and launch "traj_multiobs_newpot.m" and uncomment the last row to save a .mat file with trajectory data.
2) Do the same thing with "traj_multiobs_oldpot.m" and "traj_multiobs_superquad.m".
3) Open and launch "traj_multiobs_pics.m" to get the picture below.


# Simulated Scenario
Obstacles are assumed to be circular and static. The reference trajectory is sinusoidal. 

<img width="653" height="512" alt="comparison_OA_CBFs" src="https://github.com/user-attachments/assets/92a30479-8d6d-4bbc-b3f3-b7d21739980c" />

Caption: Comparison of the trajectories obtained using CBFs with $U_{sota}(x)$ (red line), with potential $U_{sq}(x)$ (orange line) and new potential $U_{new}(x)$ (blue line). The reference trajectory (dashed black line) is tracked with a PPA controller combined with a PID, with $d_{la} = 0.50$.

# Contacts

federico.vesentini91@gmail.com

federico.vesentini@univr.it
