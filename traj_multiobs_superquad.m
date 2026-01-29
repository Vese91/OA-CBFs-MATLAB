%% TRAJECTORY TRACKING WITH THREE OBSTACLES
% Mobile robot tracks a sinusoidal path while avoiding three circular obstacles
% using Control Barrier Functions with a Superquadric Repulsive Potential.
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

%{
g_fun - Nonlinear constraint function for control barrier functions (CBFs) with multiple obstacles.

This function computes the nonlinear inequality constraints for a control system subject to multiple obstacle avoidance constraints, using superquadric-shaped obstacles and CBFs.

Inputs:
    u1        - Control input 1 (e.g., linear velocity)
    u2        - Control input 2 (e.g., angular velocity)
    pose      - Current pose of the agent [x; y; theta]
    k1        - CBF parameter (gain)
    k2        - CBF parameter (gain)
    delta_0   - Safety margin parameter
    obstacles - Array of obstacle structures, each with fields:
                  xO: x-coordinate of obstacle center
                  yO: y-coordinate of obstacle center
                  rO: obstacle "radius" (superquadric parameter)
    alphas    - Vector of CBF tuning parameters [alpha_1; alpha_2]

Outputs:
    c   - Vector of nonlinear inequality constraints (one per obstacle).
          The constraints are satisfied when c <= 0.
    ceq - Empty array (no equality constraints).

Notes:
    - The function is intended for use with MATLAB's nonlinear constraint solvers (e.g., fmincon).
    - The constraints are derived from the time derivative of a CBF for each obstacle, ensuring safety.
    - The function supports multiple obstacles by looping over the provided obstacle array.
%}

function [c,ceq] = g_fun(u1,u2,pose,k1,k2,delta_0,obstacles,alphas)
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
        
        constraint = u1*(u1*cos(theta)*((2*cos(theta)*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))^2)/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^3 - (sin(theta)*((2*k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)*(2*y - 2*yO))/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^3) + (2*k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)*(2*y - 2*yO))/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2^2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)*(2*y - 2*yO))/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^2 - (cos(theta)*((2*k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)^2)/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^3) - (2*k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)) - (2*k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2^2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)^2)/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)) + (2*k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)^2)/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2)))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^2 + (2*sin(theta)*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^3) - u1*sin(theta)*((sin(theta)*((2*k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO)^2)/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^3) - (2*k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)) - (2*k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2^2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO)^2)/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)) + (2*k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO)^2)/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2)))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^2 - (2*sin(theta)*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))^2)/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^3 + (cos(theta)*((2*k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)*(2*y - 2*yO))/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^3) + (2*k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)*(2*y - 2*yO))/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2^2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO)*(2*y - 2*yO))/(rO^4*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^2 - (2*cos(theta)*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^3)) - alpha_2*(delta_0 - 1/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)) + alpha_1*u1*((cos(theta)*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^2 + (sin(theta)*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^2) + u1*u2*((cos(theta)*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*y - 2*yO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^2 - (sin(theta)*((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)^2) + (k1*k2*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))*(2*x - 2*xO))/(rO^2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1))))/((k1*exp(-k2*((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1)))/((x - xO)^2/rO^2 + (y - yO)^2/rO^2 - 1) + 1)^2);
        c(i) = constraint; 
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
PPA.LookaheadDistance = dl;
PPA.MaxAngularVelocity = omega_max;  % max angular velocity (rad/s)

% Control Loop
goal_tol = 0.10;  % goal reaching tolerance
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
k1 = 1.0;  % repulsive gain 1
k2 = 0.1;  % repulsive gain 2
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
arancio = '#FFA500';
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
    nonlcon = @(u) deal(-g_fun(u(1),u(2),pose,k1,k2,delta_0,total_obstacles,alphas), []);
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
    scatter(robot.x,robot.y,'filled','MarkerFaceColor',arancio)
    quiver(robot.x, robot.y, u, v, 0, 'LineWidth', 2, 'MaxHeadSize', 1, 'Color', arancio)
    
    xlabel('$x$ [m]', 'Interpreter', 'latex', 'FontSize', 12)
    ylabel('$y$ [m]', 'Interpreter', 'latex', 'FontSize', 12)
    grid on
    axis equal
    
    % --- FIXED FRAME SETTINGS (critical part) ---
    x_fixed = [-0.5, 7.60];
    y_fixed = [-3.0, 3.3];
    axis([x_fixed y_fixed]);   % explicitly set limits
    title('Superquadric Repulsive Potential $U_{sq}$','Interpreter','latex','FontSize',12)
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
title('Superquadric Repulsive Potential $U_{sq}$','Interpreter','latex','FontSize',12)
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
quiver(x(idx), y(idx), u, v, 0, 'LineWidth', 2, 'MaxHeadSize', 1, 'Color', arancio);

% Save 
pose_list = [trj_list, theta_list];
%save('traj_multiobs_superquad.mat','pose_list') % uncomment this to save data for plot