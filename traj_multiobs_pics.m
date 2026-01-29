%% PICTURES
% This script generates comparative visualizations of robot trajectory planning
% using three different potential field methods: old potential, super quadric potential,
% and new potential. The script loads pre-computed trajectory data and overlays them
% with environment elements including obstacles and reference path.
%
% SETUP:
%   - Defines a reference sinusoidal path with 100 points
%   - Initializes a mobile robot with specified kinematic and dynamic parameters
%   - Creates three circular obstacles with defined positions and radii
%
% TRAJECTORY VISUALIZATION:
%   - Plots three trajectory solutions in different colors (red, orange, blue)
%   - Overlays directional arrows (every 10th point) to indicate robot orientation
%   - Shows initial position (green), goal position (red), and reference path (black dashed)
%   - Displays obstacles as filled black circles
%
% PERFORMANCE METRICS:
%   - Computes and displays elapsed time for each method based on number of steps
%   - Uses sample time Ts = robot.dt * time_scale (time_scale = 10)
%
% OUTPUTS:
%   - Figure 1: Comparative trajectory plot with legend and grid
%   - Console output: Elapsed times for all three potential methods
%
% DEPENDENCIES:
%   - mobile_robot class with methods: set_initial_state, define_obstacle, vis_obstacle
%   - MAT files: traj_multiobs_oldpot.mat, traj_multiobs_superquad.mat, traj_multiobs_newpot.mat


clear
close all
clc

% New simulation environment
m = 100;  % number of points
A = 2;  % amplitude
x_span = linspace(0,2*pi+pi/4,m);  % x-coord
y_span = A*sin(x_span);  % y-coord
ref_path = [transpose(x_span), transpose(y_span)]; % reference trajectory

% Robot initialization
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

figure(1)

% Old potential data
old_pot = load('traj_multiobs_oldpot.mat');
pose_list_old = old_pot.pose_list;
x = pose_list_old(:,1);
y = pose_list_old(:,2);
theta = pose_list_old(:,3);

% Pick arrow positions (e.g., every 10th point)
idx = 1:10:length(x);

% Compute direction vectors
u = 0.30*cos(theta(idx));
v = 0.30*sin(theta(idx));

% Plot arrows
plot(x,y,'r-','LineWidth',1.5)
hold on
quiver(x(idx),y(idx),u,v,0,'LineWidth',2,'MaxHeadSize',1.5,'Color','r','HandleVisibility','off');

% Super potential data
super_pot = load('traj_multiobs_superquad.mat');
pose_list_super = super_pot.pose_list;
x = pose_list_super(:,1);
y = pose_list_super(:,2);
theta = pose_list_super(:,3);

% Pick arrow positions (e.g., every 10th point)
idx = 1:10:length(x);

% Compute direction vectors
u = 0.30*cos(theta(idx));
v = 0.30*sin(theta(idx));

% Plot arrows
arancio = '#FFA500';
plot(x,y,'color',arancio,'LineWidth',1.5)
hold on
quiver(x(idx),y(idx),u,v,0,'LineWidth',2,'MaxHeadSize',1.5,'Color',arancio,'HandleVisibility','off');

% New potential
new_pot = load('traj_multiobs_newpot.mat');
pose_list_new = new_pot.pose_list;
x = pose_list_new(:,1);
y = pose_list_new(:,2);
theta = pose_list_new(:,3);

% Pick arrow positions (e.g., every 10th point)
idx = 1:10:length(x);

% Compute direction vectors
u = 0.30*cos(theta(idx));
v = 0.30*sin(theta(idx));

% Plot arrows
plot(x,y,'b-','LineWidth',1.5)
hold on
quiver(x(idx),y(idx),u,v,0,'LineWidth',2,'MaxHeadSize',1.5,'Color','b','HandleVisibility','off');

% Environment
hold on
scatter(ref_path(1,1),ref_path(1,2),'g','filled','MarkerEdgeColor','k'); hold on; scatter(ref_path(end,1),ref_path(end,2),'r','filled','MarkerEdgeColor','k') % initial and final position
hold on
plot(x_span,y_span,'k--','LineWidth',1), hold on  % trajectory
fill(x_obs_1,y_obs_1,'k'), hold on,
fill(x_obs_2,y_obs_2,'k','HandleVisibility','off'), hold on,
fill(x_obs_3,y_obs_3,'k','HandleVisibility','off'), hold on,
legend('sota pot.','super pot.','new pot.','init. pos.','goal pos.','ref. traj.','obstacles','location','southeast','interpreter','latex','location','southwest','fontsize',10)
xlabel('$x[m]$','Interpreter','latex','FontSize',12)
ylabel('$y[m]$','Interpreter','latex','FontSize',12)
xlim([-0.5,6.8])
axis equal
grid on

% Elapsed time
time_scale = 10;
Ts = robot.dt * time_scale;  % sample-time
step_old = numel(pose_list_old);
step_new = numel(pose_list_new);
step_super = numel(pose_list_super);

disp('>> Elapsed time (old potential):')
Tf = Ts * step_old

disp('>> Elapsed time (new potential):')
Tf = Ts * step_new

disp('>> Elapsed time (super potential):')
Tf = Ts * step_super
