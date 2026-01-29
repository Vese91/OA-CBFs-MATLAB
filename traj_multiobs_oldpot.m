%% TRAJECTORY TRACKING WITH THREE OBSTACLES
% Mobile robot tracks a sinusoidal path while avoiding three circular obstacles
% using Control Barrier Functions with an Old Repulsive Potential.
% The robot is controlled via a Pure Pursuit Algorithm combined with a PID.

% Author: Federico Vesentini
% Date: January 2026

% WARNINGS
% 1: this script requires the "mobile_robot.m" class file in the same folder.

% 2: 'kin_par' parameters (wheel radius, axle length, robot length) are necessary
% for the robot visualization with quivers along the trajectory.

% 3: the robot dynamics are implented as hybrid switching system, as in 
% https://doi.org/10.1016/j.ejcon.2022.100771, with noise set to zero and 'mus_lat' parameter
% to a relatively high value to lock the system in grip mode.

% 4: with MATLAB R2025 you might be required to switch to light mode for proper visualization.

clear 
close all
clc

% g_fun - Constraint function for control barrier function (CBF) based obstacle avoidance
%
% SYNTAX:
%   [c, ceq] = g_fun(u1, u2, pose, k_rep, delta_0, obstacles, alphas, d0)
%
% INPUTS:
%   u1          - Linear velocity control input (scalar)
%   u2          - Angular velocity control input (scalar)
%   pose        - Robot pose [x, y, theta] where x, y are position and theta is orientation (1x3 vector)
%   k_rep       - Repulsive potential gain parameter (scalar)
%   delta_0     - Safety threshold parameter for CBF (scalar)
%   obstacles   - Array of obstacle structures, each with fields:
%                 .xO - x-coordinate of obstacle center
%                 .yO - y-coordinate of obstacle center
%                 .rO - radius of obstacle
%   alphas      - Control parameters [alpha_1, alpha_2] (1x2 vector)
%                 alpha_1 - CBF linear gain
%                 alpha_2 - CBF exponential gain
%   d0          - Distance threshold for constraint activation (scalar)
%
% OUTPUTS:
%   c           - Inequality constraints (num_obs x 1 vector)
%                 Each element represents the CBF constraint for the corresponding obstacle
%   ceq         - Equality constraints (empty, not used in this implementation)
%
% DESCRIPTION:
%   This function computes control barrier function (CBF) constraints to ensure the robot
%   maintains a safe distance from obstacles. The constraint is based on a repulsive
%   potential field and is only active when the robot is within distance d0 of an obstacle.
%   The constraint ensures that the time derivative of the barrier function is negative,
%   guaranteeing forward invariance of the safe set.
%
% NOTES:
%   - The constraint is enforced only when distance to obstacle (rho) <= d0
%   - The expression is complex due to symbolic differentiation of the potential field
%   - Designed for use with fmincon or similar constrained optimization solvers

function [c,ceq] = g_fun(u1,u2,pose,k_rep,delta_0,obstacles,alphas,d0)
    % g_fun
    x = pose(1);
    y = pose(2);
    theta = pose(3);
    alpha_1 = alphas(1);
    alpha_2 = alphas(2);

    num_obs = size(obstacles,2);  % number of obstacles
    c = zeros(num_obs,1);  % memory preallocation for constraints
    for i = 1:num_obs
        % Obstacle (i-th)
        xO = obstacles(i).xO;
        yO = obstacles(i).yO;
        rO = obstacles(i).rO;

        % Distance robot <-> i-th obstacles
        rho = sqrt((xO-x)^2+(yO-y)^2)-rO;
        if rho <= d0
            constraint = - alpha_2*(delta_0 - 1/((k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2)/2 + 1)) - u1*(u1*cos(theta)*((4*k_rep*cos(theta)*(x - xO)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^4*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)) + (4*k_rep*cos(theta)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(1/2)) + (8*k_rep*cos(theta)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)*(x - xO)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^3*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)) - (4*k_rep*cos(theta)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)*(x - xO)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(3/2)) + (k_rep*sin(theta)*(2*x - 2*xO)*(2*y - 2*yO))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^4*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)) - (16*k_rep^2*cos(theta)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2*(x - xO)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^4*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^3*((x - xO)^2 + (y - yO)^2)) + (2*k_rep*sin(theta)*(2*x - 2*xO)*(2*y - 2*yO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^3*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)) - (k_rep*sin(theta)*(2*x - 2*xO)*(2*y - 2*yO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(3/2)) - (4*k_rep^2*sin(theta)*(2*x - 2*xO)*(2*y - 2*yO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^4*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^3*((x - xO)^2 + (y - yO)^2))) + u1*sin(theta)*((4*k_rep*sin(theta)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(1/2)) + (4*k_rep*sin(theta)*(y - yO)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^4*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)) + (8*k_rep*sin(theta)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)*(y - yO)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^3*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)) - (4*k_rep*sin(theta)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)*(y - yO)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(3/2)) + (k_rep*cos(theta)*(2*x - 2*xO)*(2*y - 2*yO))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^4*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)) - (16*k_rep^2*sin(theta)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2*(y - yO)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^4*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^3*((x - xO)^2 + (y - yO)^2)) + (2*k_rep*cos(theta)*(2*x - 2*xO)*(2*y - 2*yO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^3*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)) - (k_rep*cos(theta)*(2*x - 2*xO)*(2*y - 2*yO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(3/2)) - (4*k_rep^2*cos(theta)*(2*x - 2*xO)*(2*y - 2*yO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2)/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^4*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^3*((x - xO)^2 + (y - yO)^2)))) - alpha_1*u1*((2*k_rep*cos(theta)*(2*x - 2*xO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(1/2)) + (2*k_rep*sin(theta)*(2*y - 2*yO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(1/2))) - u1*u2*((2*k_rep*cos(theta)*(2*y - 2*yO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(1/2)) - (2*k_rep*sin(theta)*(2*x - 2*xO)*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0))/((rO - ((x - xO)^2 + (y - yO)^2)^(1/2))^2*(k_rep*(1/(rO - ((x - xO)^2 + (y - yO)^2)^(1/2)) + 1/d0)^2 + 2)^2*((x - xO)^2 + (y - yO)^2)^(1/2)));
            c(i) = constraint;            
        end
    end
    ceq = [];
end

% Path to be tracked
m = 100;  % number of points
A = 2;  % amplitude
x = linspace(0,2*pi+pi/4,m);  % x-coord
y = A*sin(x);  % y-coord

% Mobile robot initialization
ref_path = [transpose(x), transpose(y)]; % reference trajectory
mode = 'grip';  % initial mode (standard)
mode_val = 1;  % initial mode value (standard)
kin_par = [0.127, 0.650, 0.760];  % wheel radius [r] & axle length [b] & robot length [L]
robot = mobile_robot('mass',15,'inertia',1.2764,'kin_par',kin_par,'mus_lat',10,'dt',0.005);  % to lock the system in grip mode
robot.set_initial_state(ref_path);  % set robot initial state

% Obstacle 1 - 2 - 3
xO = [1.50, 3.00, 5.50];  % obstacles x-coords
yO = [2.25, 0.00, -1.75];  % obstacles y-coords
rO = [0.35, 0.40, 0.45];  % obstacles radii
obs_1 = robot.define_obstacle(xO(1),yO(1),rO(1));  % define obstacle 1
obs_2 = robot.define_obstacle(xO(2),yO(2),rO(2));  % define obstacle 2
obs_3 = robot.define_obstacle(xO(3),yO(3),rO(3));  % define obstacle 3
[x_obs_1,y_obs_1] = robot.vis_obstacle(obs_1);  % vis 1
[x_obs_2,y_obs_2] = robot.vis_obstacle(obs_2);  % vis 2
[x_obs_3,y_obs_3] = robot.vis_obstacle(obs_3);  % vis 3

total_obstacles = [obs_1, obs_2, obs_3]; % array of structs for obstacles

% Scenario
figure(1)
plot(x,y,'b--','LineWidth',1.5), hold on,
scatter(x(1),y(1),'filled','blue'), hold on,
scatter(x(end),y(end),'filled','red'), hold on,
fill(x_obs_1,y_obs_1,'k'), hold on,
fill(x_obs_2,y_obs_2,'k'), hold on,
fill(x_obs_3,y_obs_3,'k')
xlabel('$x$ [m]','Interpreter','latex','FontSize',12)
ylabel('$y$ [m]','Interpreter','latex','FontSize',12)
xlim([-0.5,6.8])
axis equal
grid on

% Pure Pursuit Controller initialization
vx_ref = 1.15;  % reference forward velocity [m/s]
omega_max = 3.80;  % maximum sustainable angular velocity [rad/s]
dl = 0.50;  % look ahead parameter (to be tuned)
PPA = controllerPurePursuit;  % PPA initialization
PPA.DesiredLinearVelocity = vx_ref;  % give desired linear velocity
PPA.Waypoints = ref_path(2:end,:);  % give waypoints to the PPA
PPA.LookaheadDistance = dl;  % look ahead parameter (to be tuned)
PPA.MaxAngularVelocity = omega_max;  % max angular velocity (rad/s)

% Control Loop
goal_tol = 0.15;  % goal reaching tolerance
time_scale = 10;  % time rescaling constant
Ts = time_scale*robot.dt;  % sample-time (10 times larger than "real" time)
rate = rateControl(1/Ts);  % control rate
t = 0;  % time counter 
counter = 1;  % iteration counter
e1_PID = [0, 0]; e2_PID = [0, 0]; u0_PID = [0, 0];
Kp = [1.50, 1.25]; Ki = [0, 0]; Kd = [0, 0];  % PID gain (default: Kp = [1.50, 1.25]; Ki = [0, 0]; Kd = [0, 0];
alpha_1 = 1;  % class-K function (straight line)
alpha_2 = 1;  % class-K function (straight line)
delta_0 = 0.1;  % constant > 0
k_rep = 1;  % repulsive gain
d0 = 1;  % radius of influence of the obstacle potential
trj_list = zeros(1000,2);  % memory preallocation
trj_list(1,:) = [robot.x, robot.y]; 
v_list = zeros(1000,2);  % memory preallocation
theta_list = zeros(1000,1); % memory preallocation
theta_list(1,:) = robot.theta; 
T_safe = zeros(1000,1);
pg = ref_path(end,:);  % goal 
% Optimization
opts = optimoptions('fmincon', ...
    'Algorithm','sqp', ...
    'Display','final-detailed', ...              % turn off verbose output inside control loop
    'TolFun',1e-10, ...
    'TolX',1e-10, ...
    'MaxIterations',10, ...           % keep small for real-time loop
    'MaxFunctionEvaluations',100);
while norm([robot.x,robot.y]-pg,2)>= goal_tol
    % Constraint parameters
    pose = [robot.x, robot.y, robot.theta];
    alphas = [alpha_1, alpha_2];

    % PPA controller
    current_pose = transpose([robot.x,robot.y,robot.theta]);  % current robot position
    [vx_ref, omega_ref] = PPA(current_pose);  % pure pursuit algorithm in current position

    % Second-order Control Barrier Function
    tic 
    u_des = [vx_ref; omega_ref];  % desired velocity
    W = diag([10, 0.01]);  % prioritize omega, i.e. steering maneuvers
    obj = @(u)0.5*(u - u_des)'*W*(u - u_des);
    nonlcon = @(u) deal(-g_fun(u(1),u(2),pose,k_rep,delta_0,total_obstacles,alphas,d0), []);
    u0 = u_des;  % Initial guess: start from u_des
    
    % Solve with fmincon
    lb = [-vx_ref; -omega_max];
    ub = [vx_ref; omega_max];
    [u_opt,fval,exitflag,output,lambda] = fmincon(obj,u0,[],[],[],[],lb,ub,nonlcon,opts);
    T_safe(counter) = toc;

    % Robot Dynamics
    error = [u_opt(1)-robot.vx, u_opt(2)-robot.omega];  % error in velocity
    [u1,u2,u0_PID,e1_PID,e2_PID] = robot.PID_controller(Kp,Ki,Kd,Ts,error,u0_PID,e1_PID,e2_PID);  % PID
    for j = 1:time_scale
        inputs = [u1,u2];  % controls are u1 = F, u2 = tau
        [state,mode,mode_val] = robot.robot_dynamics_step(mode,mode_val,inputs(1),inputs(2));  % system dynamics step
        robot.update_robot_state(state);  % update system state
    end
    t = t + Ts;  % time update
    counter = counter + 1;  % update counter
    trj_list(counter,:) = [robot.x, robot.y];  % save trajectory
    theta_list(counter) = robot.theta;  % save orientation
    v_list(counter,:) = [robot.vx, robot.omega];  % save velocity
    u = kin_par(3)*cos(robot.theta);
    v = kin_par(3)*sin(robot.theta);

    % Visualize robot current state
    clf
    % Plot trajectory and obstacles
    plot(x, y, 'k--', 'LineWidth', 1.5), hold on
    scatter(x(1), y(1), 'filled', 'blue')
    scatter(x(end), y(end), 'filled', 'red')
    fill(x_obs_1, y_obs_1, 'k')
    fill(x_obs_2, y_obs_2, 'k')
    fill(x_obs_3, y_obs_3, 'k')
    scatter(robot.x, robot.y, 'red', 'filled')
    quiver(robot.x, robot.y, u, v, 0, 'LineWidth', 2, 'MaxHeadSize', 1, 'Color', 'r')
    
    xlabel('$x$ [m]', 'Interpreter', 'latex', 'FontSize', 12)
    ylabel('$y$ [m]', 'Interpreter', 'latex', 'FontSize', 12)
    grid on
    axis equal
    
    % --- FIXED FRAME SETTINGS (critical part) ---
    x_fixed = [-0.5, 7.60];
    y_fixed = [-3.0, 3.3];
    axis([x_fixed y_fixed]);   % explicitly set limits
    title('Sota Repulsive Potential $U_{sota}$','Interpreter','latex','FontSize',12)
    set(gca, 'XLimMode', 'manual', 'YLimMode', 'manual');  % lock them

    % wait for control rate
    waitfor(rate);
end

% Elapsed time of control loop
T_safe = T_safe(1:counter);

% Graphs
tVec = linspace(0,t,counter); 
trj_list = trj_list(1:counter,:);
theta_list = theta_list(1:counter);  % for quivers
U_list = kin_par(3)*cos(theta_list);  % for quivers
V_list = kin_par(3)*sin(theta_list);  % for quivers
v_list = v_list(1:counter,:);

figure(3)
scatter(ref_path(1,1),ref_path(1,2),'g','filled','MarkerEdgeColor','k') 
hold on 
scatter(ref_path(end,1),ref_path(end,2),'r','filled','MarkerEdgeColor','k') % initial and final position
hold on
fill(x_obs_1,y_obs_1,'k'), hold on,
fill(x_obs_2,y_obs_2,'k'), hold on,
fill(x_obs_3,y_obs_3,'k'), hold on,
plot(trj_list(:,1),trj_list(:,2),'k--','LineWidth',1.5)
title('Sota Repulsive Potential $U_{sota}$','Interpreter','latex','FontSize',12)
axis equal
grid on

% --- Add arrows along the trajectory ---
% Extract x and y
x = trj_list(:,1);
y = trj_list(:,2);
theta = theta_list;

% Pick arrow positions (e.g., every 10th point)
idx = 1:10:length(x);

% Compute direction vectors
u = kin_par(3)*cos(theta(idx));
v = kin_par(3)*sin(theta(idx));

% Plot arrows
quiver(x(idx), y(idx), u, v, 0, 'LineWidth', 2, 'MaxHeadSize', 1, 'Color', 'r');

% Save 
pose_list = [trj_list, theta_list];
%save('traj_multiobs_oldpot.mat','pose_list')  % uncomment this to save data for plot


