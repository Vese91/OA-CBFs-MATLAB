% MOBILE_ROBOT Differential-drive wheeled mobile robot class
%
% This class models a differential-drive wheeled mobile robot with hybrid
% dynamics (grip and slip modes). It includes obstacle avoidance using
% Control Barrier Functions (CBF), PID control, and visualization.
%
% PROPERTIES:
%   x              - Position x-coordinate (m)
%   y              - Position y-coordinate (m)
%   theta          - Orientation angle (rad)
%   vx             - Forward velocity (m/s)
%   vy             - Lateral velocity (m/s)
%   omega          - Angular velocity (rad/s)
%   kin_par        - Kinematic parameters [wheel_radius, axle_length, robot_length]
%   mass           - Total mass (kg)
%   inertia        - Rotational inertia (kg*m^2)
%   mus_lat        - Lateral static friction coefficient
%   mud_lat        - Lateral dynamic friction coefficient
%   dt             - Time step for simulation (s)
%
% METHODS:
%   mobile_robot(varargin)           - Constructor with optional name-value pairs
%   set_initial_state(ref_path)      - Initialize robot state from reference path
%   update_robot_state(state)        - Update robot state from state vector
%   robot_dynamics_step(mode,mode_val,u1,u2) - Forward dynamics with hybrid modes
%   define_obstacle(xO,yO,rO)       - Create circular obstacle structure
%   vis_obstacle(obstacle)           - Generate obstacle visualization points
%   CBF_single_obstacle(obstacle,alpha,k_rep,rho_0,vx_ref,omega_ref) - Single obstacle avoidance
%   CBF_multi_obstacle(obstacles,alpha,k_rep,d0,vx_ref,omega_ref) - Multiple obstacles avoidance
%   PID_controller(Kp,Ki,Kd,Ts,error,u0,e1,e2) - Discrete PID controller
%   vis()                            - Generate robot visualization components
%
% EXAMPLE:
%   robot = mobile_robot('x', 0, 'y', 0, 'theta', 0, 'mass', 1, 'dt', 0.01);
%   robot.set_initial_state(ref_path);
%   [state, mode, mode_val] = robot.robot_dynamics_step(mode, mode_val, u1, u2);
%
% NOTES:
%   - Hybrid dynamics switch between 'grip' and 'slip' modes based on friction limits
%   - CBF methods use relative heading angle and repulsive potential for safety
%   - All angles are in radians
%   - Uses Explicit Euler for dynamics integration
%
% CREDITS:
% Federico Vesentini, January 2026. 

classdef mobile_robot < handle
    % DIFFERENTIAL-DRIVE WHEELED MOBILE ROBOT
    % 
    % Methods List
    %
    % "mobile_robot"  <- constructor method
    % "set_initial_state"  <- set the robot initial state
    % "robot_dynamics_step"  <- one forward step of robot's dynamics
    % "control_barrier_function"  <- control barrier function for safety 
    % "PID_controller"  <- PID controller 
    % "vis"  <- robot visualizer 

    properties
        x  % position (x-coord)
        y  % position (y-coord)
        theta  % orientation (rad)
        vx  % forward vel (m/s)
        vy  % lateral vel (m/s)
        omega  % angular vel (rad/s)
        kin_par  % kinematic parameters (wheel radius [r] & axle length [b] & robot length [L])
        mass  % total mass (Kg)
        inertia  % total inertial (Kg*m^2)
        mus_lat  % static friction coefficient
        mud_lat  % dynamic friction coefficient
        dt  % time-step (s)
    end

    methods
        % Constructor method
        function self = mobile_robot(varargin)
            % self = mobile_robot(x,y,theta,vx,vy,omega,m,I,mus_lat,mud_lat,dt)
            % function that initialize the differential-drive wheeled.
            % mobile robot.
            %
            % Input
            % (x,y,theta)  <- robot pose
            % vx  <- linear velocity
            % vy  <- lateral velocity
            % omega  <- angular velocity
            % kin_par  <- kinematic parameters (wheel radius [r] & axle length [b] & robot length [L])
            % m  <- total mass
            % I  <- total inertia
            % mus_lat  <- lateral static friction coefficient
            % mud_lat  <- lateral dynamic friction coefficient
            % dt  <- time-step

            % Default values
            default_x = 0;
            default_y = 0;
            default_theta = 0;
            default_vx = 0;
            default_vy = 0;
            default_omega = 0;
            default_kin_par = [0.1, 0.5, 0.5];  % Example [r, b, L]
            default_mass = 1;
            default_inertia = 1;
            default_mus_lat = 0.70;
            default_mud_lat = 0.75*default_mus_lat;  % tyres on asphalt
            default_dt = 0.01;

            % Input Parser setup
            p = inputParser;
            addParameter(p, 'x', default_x);
            addParameter(p, 'y', default_y);
            addParameter(p, 'theta', default_theta);
            addParameter(p, 'vx', default_vx);
            addParameter(p, 'vy', default_vy);
            addParameter(p, 'omega', default_omega);
            addParameter(p, 'kin_par', default_kin_par);
            addParameter(p, 'mass', default_mass);
            addParameter(p, 'inertia', default_inertia);
            addParameter(p, 'mus_lat', default_mus_lat);
            addParameter(p, 'mud_lat', default_mud_lat);
            addParameter(p, 'dt', default_dt);

            % Parse input arguments
            parse(p, varargin{:});
            
            % Assign properties based on parsed values
            self.x = p.Results.x;
            self.y = p.Results.y;
            self.theta = p.Results.theta;
            self.vx = p.Results.vx;
            self.vy = p.Results.vy;
            self.omega = p.Results.omega;
            self.kin_par = p.Results.kin_par;
            self.mass = p.Results.mass;
            self.inertia = p.Results.inertia;
            self.mus_lat = p.Results.mus_lat;
            self.mud_lat = p.Results.mud_lat;
            self.dt = p.Results.dt;
        end
        
        % Set robot initial state
        function set_initial_state(self,ref_path)
            % set_initial_state(ref_path)
            % function that sets the robot's initial state.
            %
            % Input
            % self  <- robot (MATLAB class)
            % ref_path  <- reference path (Nx2 matrix)
            %
            % Output
            % self  <- robot (MATLAB class)

            x0 = ref_path(1,1);  % first point (x-coord)
            x1 = ref_path(2,1);  % second point (x-coord)
            y0 = ref_path(1,2);  % first point (y-coord)
            y1 = ref_path(2,2);  % second point (x-coord)
            theta0 = atan2(y1-y0,x1-x0);  % initial orientation
            
            % Set robot state
            self.x = x0;
            self.y = y0;
            self.theta = theta0;
            self.vx = 0;
            self.vy = 0;
            self.omega = 0;
        end

        function update_robot_state(self,state)
            % update_robot_state(self,state)
            % function that updates the robot's state.
            %
            % Input
            % self  <- robot (MATLAB class)
            % state  <- state (6x1 vector)
            % 
            % Output
            % self  <- robot (MATLAB class)
            
            % State update
            self.x = state(1);
            self.y = state(2);
            self.theta = state(3);
            self.vx = state(4);
            self.vy = state(5);
            self.omega = state(6);
        end
        
        %% SYSTEMS STATE =====================================================================
        % System dynamics (deterministic)
        function [state,mode,mode_val] = robot_dynamics_step(self,mode,mode_val,u1,u2)
            % [state, mode, mode_val] = robot_dynamics_step(self,mode,mode_val,u1,u2)
            % function that calculates one step of the differential-drive
            % mobile robot dynamics. This has to be used inside a control loop. 
            % 
            % Input
            % self  <- robot (MATLAB class)
            % mode  <- robot mode (string)
            % mode_val  <- robot mode value (int)
            % u1  <- driving force (scalar)
            % u2  <- driving torque (scalar)
            %
            % Output
            % state  <- robot state (6x1 vector)
            % mode  <- robot current mode (string)
            % mode_val  <- robot mode value (int)
            
            % Construct the system state
            state = zeros(6,1);  % memory preallocation for system state
            state(1) = self.x;  
            state(2) = self.y;
            state(3) = self.theta; 
            state(4) = self.vx; 
            state(5) = self.vy;
            state(6) = self.omega; 

            % Coefficients for friction contribution
            crr = 0.08;  % rolling resistance coefficient
            srr = 0.05;  % steering resistance
            g = 9.81;  % gravity (m/s^2)
            vy_crit = 0.01;  % critical value for switch back to grip (0 may create problems)
            
            % System inputs
            F = u1;  % driving force
            tau = u2;  % driving torque

            % Hybrid system switching
            switch lower(mode)
                case {'grip'}
                    % Grip dynamics
                    f = [self.vx*cos(self.theta);...
                         self.vx*sin(self.theta);...
                         self.omega;...
                         0;...
                         0;...
                         0];  % system dynamics (drift)

                    B = [0 0;...
                         0 0;...
                         0 0;...
                         1/self.mass 0;...
                         0 0;...
                         0 1/self.inertia];  % input matrix
                    
                    % Friction forces
                    F_roll = sign(state(4))*crr*self.mass*g;  % rolling resistance
                    tau_roll = sign(state(6))*srr*self.inertia;  % steering resistance

                    % Grip state equations (Explicti Euler appr. scheme)
                    state = state + self.dt*(f + B*[F - F_roll; tau - tau_roll]);
                    state(5) = 0;  % force lateral velocity to be zero

                    % Transition condition
                    F_cf = self.mass*state(4)*state(6);  % centrifugal force due to robot "inertia"
                    F_cp = sign(state(4)*state(6))*self.mus_lat*self.mass*g;  % centripetal force due to lateral force friction
                    if abs(F_cf) > abs(F_cp)
                        mode = 'slip';
                        mode_val = 2;
                    end

                case {'slip'}
                    % Slip dynamics
                    f = [self.vx*cos(self.theta)-self.vy*sin(self.theta);...
                         self.vx*sin(self.theta)+self.vy*cos(self.theta);...
                         self.omega;...
                         self.vy*self.omega;...
                         -self.vx*self.omega;...
                         0];  % dynamics vector field
                    B = [0 0 0;...
                         0 0 0;...
                         0 0 0;...
                         1/self.mass 0 0;...
                         0 1/self.mass 0;...
                         0 0 1/self.inertia];  % input matrix
                    
                    % Friction forces
                    F_roll = sign(state(4))*crr*self.mass*g;  % rolling resistance
                    tau_roll = sign(state(6))*srr*self.inertia;  % steering resistance
                    F_lat = -sign(state(5))*self.mud_lat*self.mass*g;  % lateral friction

                    % Slip dynamics
                    state = state + self.dt *(f + B * [F - F_roll; F_lat; tau - tau_roll]); 
                    % Transition condition
                    if abs(state(5)) < vy_crit
                        mode = 'grip';
                        mode_val = 1;
                    end
            end
        end
        
        %% ===== OBSTACLE AVOIDANCE METHODS =========================================
        % Methods for obstacle (circle) avoidance with CBFs and Repulsive Potential.
        function obstacle = define_obstacle(self,xO,yO,rO)
            % obstacle = define_obstacle(self,xO,yO,rO)
            % function that creates an obstacle as structure.
            %
            % Input
            % self <- robot (MATLAB class) (non serve, ma ci deve essere)
            % xO <- center x-coord.
            % yO <- center y-coord.
            % rO <- radius (scalar > 0)
            %
            % Output
            % obstacle <- obstacle with three field 

            obstacle.xO = xO;
            obstacle.yO = yO;
            obstacle.rO = rO;
        end

        function [x_obs,y_obs] = vis_obstacle(self,obstacle)
            % [x_obs,y_obs] = vis_obstacle(self,obstacle)
            % function that creates the arrays containing the points of
            % circle defining the obstacle edge.
            %
            % Input
            % self <- robot (MATLAB class) (non serve, ma ci deve essere)
            % obstacle <- MATLAB struct containing obstacle parameters
            %
            % Output
            % x_obs <- array containing x-coord
            % y_obs <- array containing y-coord
            
            m = 100;  
            t = linspace(0,2*pi,m);  
            x_obs = obstacle.xO + obstacle.rO*cos(t);
            y_obs = obstacle.yO + obstacle.rO*sin(t);
        end

        % New repulsive (static) potential U_rep for a single obstacle simulation.
        function v_safe = CBF_single_obstacle(self,obstacle,alpha,k_rep,rho_0,vx_ref,omega_ref)
            % v_safe = CBF_single_obstacle(self,obstacle,alpha,k_rep,rho_0,vx_ref,omega_ref)
            % function that calculates the collision-free reference
            % velocities that the robot needs to track, by using the CBFs.
            % 
            % Input
            % self <- robot (MATLAB class) (non serve, ma ci deve essere)
            % obstacle <- MATLAB struct containing obstacle parameters
            % alpha <- class K-function slope (scalar > 0)
            % a  <- heading angle term gain (scalar > 0)
            % vx_ref <- linear reference velocity from PPA (scalar > 0)
            % omega_ref <- angular reference velocity from PPA (scalar)
            % 
            % Output
            % v_safe(1) <- linear reference velocity from CBFs (scalar)
            % v_safe(2) <- angular reference velocity from CBFs (scalar)

            % System drift vector field: if you consider only the robot kinematics as control
            % system, then you have no drift vector field.
            f1 = 0;
            f2 = 0;
            f3 = 0;

            % Input vector field
            B = [cos(self.theta), 0;
                 sin(self.theta), 0;
                 0, 1];

            % Control barrier candidate
            xi = 0.95;  % regularization constant
            rO = obstacle.rO;  % obstacle radius
            xO = obstacle.xO;  % x-coord of the center
            yO = obstacle.yO;  % y-coord of the center
            delta_0 = 0.1;  % constant
            rho = sqrt((xO-self.x)^2+(yO-self.y)^2);
            cos_alpha = (cos(self.theta)*(xO-self.x)+sin(self.theta)*(yO-self.y))/rho;  % heading angle            
            alfa = acos(cos_alpha);  % relative heading angle
            if (rho <= rho_0) && (alfa > -pi/2) && (alfa < pi/2)
                U_rep = (1/(2-(cos_alpha + xi))-1)*(k_rep/(rho-rO)^2);
                h = 1/(1+U_rep)-delta_0;  % constraint
                 
                % Gradient of the control barrier candidate 
                chain_rule_term = -1/(1+U_rep)^2;                
                dh1 = chain_rule_term * ((k_rep*(2*self.x - 2*xO)*(1/((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2) - 1))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^3*((self.x - xO)^2 + (self.y - yO)^2)^(1/2)) - (k_rep*(cos(self.theta)/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - ((2*self.x - 2*xO)*(cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO)))/(2*((self.x - xO)^2 + (self.y - yO)^2)^(3/2))))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^2*((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2)^2));
                dh2 = chain_rule_term * ((k_rep*(2*self.y - 2*yO)*(1/((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2) - 1))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^3*((self.x - xO)^2 + (self.y - yO)^2)^(1/2)) - (k_rep*(sin(self.theta)/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - ((2*self.y - 2*yO)*(cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO)))/(2*((self.x - xO)^2 + (self.y - yO)^2)^(3/2))))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^2*((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2)^2));
                dh3 = chain_rule_term * (-(k_rep*(cos(self.theta)*(self.y - yO) - sin(self.theta)*(self.x - xO)))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^2*((self.x - xO)^2 + (self.y - yO)^2)^(1/2)*((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2)^2));

                % Lie derivatives of h
                Lfh = dh1*f1 + dh2*f2 + dh3*f3;  % this should be zero
                Lgh = [dh1, dh2, dh3]*B;  % 1x2 vector
                Lghu = Lgh * [vx_ref, omega_ref]';  % scalar
                psi = Lfh + Lghu + alpha*h;  % psi function 
                
                % u_safe control
                alpha_coeff = 0.1;
                beta_coeff = 100;
                if psi >= 0 
                    v_safe = [0,0]';
                else
                    %v_safe = - (Lgh')/(Lgh*Lgh')*psi;
                    v_safe = -(psi)/(alpha_coeff*Lgh(1)^2 + beta_coeff*Lgh(2)^2)*[alpha_coeff*Lgh(1), beta_coeff*Lgh(2)]';
                end
            else
                v_safe = [0,0]';
            end  
        end

        % New repulsive (static) potential U_rep for a single obstacle simulation.
        function u_safe = CBF_multi_obstacle(self,obstacles,alpha,k_rep,d0,vx_ref,omega_ref)
            % v_safe = CBF_multi_obstacle(self,obstacle,alpha,k_rep,rho_0,vx_ref,omega_ref)
            % function that calculates the collision-free reference
            % velocities that the robot needs to track, by using the CBFs.
            % 
            % Input
            % self <- robot (MATLAB class) (non serve, ma ci deve essere)
            % obstacles <- array of MATLAB structs containing obstacles parameters
            % alpha <- class K-function slope (scalar > 0)
            % a  <- heading angle term gain (scalar > 0)
            % vx_ref <- linear reference velocity from PPA (scalar > 0)
            % omega_ref <- angular reference velocity from PPA (scalar)
            % 
            % Output
            % v_safe(1) <- linear reference velocity from CBFs (scalar)
            % v_safe(2) <- angular reference velocity from CBFs (scalar)

            % System drift vector field: if you consider only the robot kinematics as control
            % system, then you have no drift vector field.
            f1 = 0;
            f2 = 0;
            f3 = 0;

            % Input vector field
            B = [cos(self.theta), 0;
                 sin(self.theta), 0;
                 0, 1];

            % Control barrier candidate parameters
            delta_0 = 0.1;  % constant for h
            xi = 0.95;  % regularization constant for repulsive potential

            % Unpack obstacles parameters
            num_obs = size(obstacles,2);
            U_rep = zeros(1,num_obs);  % repulsive potential vector (mem. preallocation)
            dU1 = zeros(1,num_obs);  % gradient first component (mem. preallocation)
            dU2 = zeros(1,num_obs);  % gradient second component (mem. preallocation)
            dU3 = zeros(1,num_obs);  % gradient third component (mem. preallocation)
            for i = 1:num_obs
                % i-th obstacle
                xO = obstacles(i).xO;  % x-coord 
                yO = obstacles(i).yO;  % y-coord
                rO = obstacles(i).rO;  % obstacle radius

                rho = sqrt((xO-self.x)^2+(yO-self.y)^2);  % robot <-> obstacle distance
                cos_alpha = (cos(self.theta)*(xO-self.x)+sin(self.theta)*(yO-self.y))/rho;  % relative orientation w.r.t to the ith obstacle
                alfa = acos(cos_alpha);  % relative heading angle

                % i-th repulsive potential
                if (rho <= d0) && (alfa > -pi/2) && (alfa < pi/2)
                    % Repulsive potential
                    U_rep(i) = (1/(2-(cos_alpha + xi))-1)*(k_rep/(rho-rO)^2);

                    % Gradient of repulsive potential 
                    dU1(i) = (k_rep*(2*self.x - 2*xO)*(1/((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2) - 1))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^3*((self.x - xO)^2 + (self.y - yO)^2)^(1/2)) - (k_rep*(cos(self.theta)/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - ((2*self.x - 2*xO)*(cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO)))/(2*((self.x - xO)^2 + (self.y - yO)^2)^(3/2))))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^2*((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2)^2);
                    dU2(i) = (k_rep*(2*self.y - 2*yO)*(1/((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2) - 1))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^3*((self.x - xO)^2 + (self.y - yO)^2)^(1/2)) - (k_rep*(sin(self.theta)/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - ((2*self.y - 2*yO)*(cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO)))/(2*((self.x - xO)^2 + (self.y - yO)^2)^(3/2))))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^2*((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2)^2);
                    dU3(i) = -(k_rep*(cos(self.theta)*(self.y - yO) - sin(self.theta)*(self.x - xO)))/((rO - ((self.x - xO)^2 + (self.y - yO)^2)^(1/2))^2*((self.x - xO)^2 + (self.y - yO)^2)^(1/2)*((cos(self.theta)*(self.x - xO) + sin(self.theta)*(self.y - yO))/((self.x - xO)^2 + (self.y - yO)^2)^(1/2) - xi + 2)^2);
                else
                    % Repulsive potential
                    U_rep(i) = 0;

                    % Gradient of repulsive potential
                    dU1(i) = 0;
                    dU2(i) = 0;
                    dU3(i) = 0;
                end
            end
            % Total Control Barrier Candidate
            h = 1/(1+sum(U_rep))-delta_0;

            % Gradient of control barrier function
            chain_rule_term = -1/(1+sum(U_rep))^2;   
            dh1 = chain_rule_term * sum(dU1);
            dh2 = chain_rule_term * sum(dU2);
            dh3 = chain_rule_term * sum(dU3);

            % Lie derivatives
            Lfh = dh1*f1 + dh2*f2 + dh3*f3;  % this should be zero
            Lgh = [dh1, dh2, dh3]*B;  % 1x2 vector
            Lghu = Lgh * [vx_ref, omega_ref]';  % scalar
            psi = Lfh + Lghu + alpha*h;  % psi function 

            % u_safe control
            alpha_coeff = 0.1;
            beta_coeff = 100;
            if psi >= 0 
                u_safe = [0,0]';
            else
                %u_safe = - (Lgh')/(Lgh*Lgh')*psi;
                u_safe = -(psi)/(alpha_coeff*Lgh(1)^2 + beta_coeff*Lgh(2)^2)*[alpha_coeff*Lgh(1), beta_coeff*Lgh(2)]';
            end
        end

        %% ====== CONTROL ALGORITHMS =========================================
        % Controller PID
        function [u1,u2,u0,e1,e2] = PID_controller(self,Kp,Ki,Kd,Ts,error,u0,e1,e2)
            % [u1,u2,u0,e1,e2] = PID_controller(self,Kp,Ki,Kd,Ts,error,u0,e1,e2)
            % PID controller on reference velocities to be tracked. (Kp,Ki,Kd) are
            % the PID gains, (Ts) is the sample-time, (error) is the current error,
            % (u0) is the PID output at the previous step, (e1) error at time k-1
            % (e2) error at time k-2. See Franklin-Powell-Workman 1998. 
            % 
            % INPUT
            % Kp, Ki, Kd  <- proportional, integrative and derivative gains K = [K(1), K(2)]
            % Ts  <- sample-time
            % error <- error with respect the reference to be tracked
            % u0  <- PID output at time k-1
            % e1  <- error at time k-1
            % e2  <- error at time k-2
            %
            % OUTPUT
            % u1  <- driving force
            % u2  <- steering torque
            % u0  <- PID output at time k-1
            % e1  <- error at time k-1
            % e2  <- error at time k-2

            % PID constants
            alpha1 = (Kp(1) + Ki(1)*Ts + Kd(1)/Ts);   
            alpha2 = (Kp(2) + Ki(2)*Ts + Kd(2)/Ts);   
            beta1 = (Kp(1) + 2*Kd(1)/Ts);     
            beta2 = (Kp(2) + 2*Kd(2)/Ts);
            gamma1 = Kd(1)/Ts;                                                     
            gamma2 = Kd(2)/Ts;

            % Discrete PID transfer function 
            uv = u0(1) + alpha1*error(1) - beta1*e1(1) + gamma1*e2(1);
            uw = u0(2) + alpha2*error(2) - beta2*e1(2) + gamma2*e2(2);

            % Robot Inverse Dynamics
            u1 = self.mass*uv/Ts;
            u2 = self.inertia*uw/Ts;
    
            % Updated the error: values shifting: the current error becomes the previous, 
            % the previous becomes e(k-2)
            e2 = [e1(1) e1(2)];
            e1 = [error(1) error(2)];
            u0 = [uv uw];
        end
        
        %% ======= VISUALIZER ===============================================
        % A fancy visualizer for the differential-drive mobile robot. 
        function [body, orient, wheel_1, wheel_2] = vis(self)
            % [body, orient, wheel_1, wheel_2] = vis(self)
            % function that creates the object to be plotted in order to
            % visualize the differential drive mobile robot.
            %
            % Input
            % self  <- robot (MATLAB class)
            % 
            % Output
            % body  <- "plot(body,'FaceColor',[0.68,0.85,0.9],'FaceAlpha',1)"
            % orient  <- "plot(orient,'FaceColor','red','FaceAlpha',1)"
            % wheel_1  <- "plot(wheel_1,'FaceColor','black','FaceAlpha',1)"
            % wheel_2  <- "plot(wheel_2,'FaceColor','black','FaceAlpha',1)"
            
            r = self.kin_par(1);
            b = self.kin_par(2);
            L = self.kin_par(3);
            wt = r/3;
        
            % Construct the triangle that shows the orient of the robot/rb
            frontPoint = [self.x + 0.5*L*cos(self.theta), self.y + 0.5*L*sin(self.theta)];
            rearPoint = [self.x - 0.5*L*cos(self.theta), self.y - 0.5*L*sin(self.theta)];
            
            frontRight = [frontPoint(1) + b/2*cos(self.theta + 3*pi/2), frontPoint(2) + b/2*sin(self.theta + 3*pi/2)];
            frontLeft = [frontPoint(1) + b/2*cos(self.theta + pi/2), frontPoint(2) + b/2*sin(self.theta + pi/2)];
            rearRight = [rearPoint(1) + b/2*cos(self.theta + 3*pi/2), rearPoint(2) + b/2*sin(self.theta + 3*pi/2)];
            rearLeft = [rearPoint(1) + b/2*cos(self.theta + pi/2), rearPoint(2) + b/2*sin(self.theta + pi/2)];
            
            %% Body 
            % Arrow displaying the orient
            shape = [frontRight; rearRight; rearLeft; frontLeft];
            body = polyshape(shape);
            triangle = [frontPoint; rearRight; rearLeft];
            orient = polyshape(triangle);
        
            %% Wheels
            W1centerX = self.x + 1.2*b/2*cos(self.theta + 3*pi/2); 
            W1centerY = self.y + 1.2*b/2*sin(self.theta + 3*pi/2);
            W2centerX = self.x + 1.2*b/2*cos(self.theta + pi/2); 
            W2centerY = self.y + 1.2*b/2*sin(self.theta + pi/2);
            
            W1frontPointX = W1centerX + r*cos(self.theta);       W1rearPointX = W1centerX - r*cos(self.theta);
            W1frontPointY = W1centerY + r*sin(self.theta);       W1rearPointY = W1centerY - r*sin(self.theta);
            W2frontPointX = W2centerX + r*cos(self.theta);       W2rearPointX = W2centerX - r*cos(self.theta);
            W2frontPointY = W2centerY + r*sin(self.theta);       W2rearPointY = W2centerY - r*sin(self.theta);
            
            % Right wheel reference points
            W1front1 = [W1frontPointX + wt*cos(self.theta + pi/2), W1frontPointY + wt*sin(self.theta + pi/2)];
            W1front2 = [W1frontPointX + wt*cos(self.theta + 3*pi/2), W1frontPointY + wt*sin(self.theta + 3*pi/2)];
            W1rear2 = [W1rearPointX + wt*cos(self.theta + 3*pi/2), W1rearPointY + wt*sin(self.theta + 3*pi/2)];
            W1rear1 = [W1rearPointX + wt*cos(self.theta + pi/2), W1rearPointY + wt*sin(self.theta + pi/2)];
            
            
            % Left wheel reference points
            W2front1 = [W2frontPointX + wt*cos(self.theta + pi/2), W2frontPointY + wt*sin(self.theta + pi/2)];
            W2front2 = [W2frontPointX + wt*cos(self.theta + 3*pi/2), W2frontPointY + wt*sin(self.theta + 3*pi/2)];
            W2rear2 = [W2rearPointX + wt*cos(self.theta + 3*pi/2), W2rearPointY + wt*sin(self.theta + 3*pi/2)];
            W2rear1 = [W2rearPointX + wt*cos(self.theta + pi/2), W2rearPointY + wt*sin(self.theta + pi/2)];
            
            % Wheels point stored in two array by rows
            wheel_1 = [W1front1;W1front2;W1rear2;W1rear1]; % right wheel
            wheel_2 = [W2front1;W2front2;W2rear2;W2rear1]; % left wheel
        
            wheel_1 = polyshape(wheel_1);
            wheel_2 = polyshape(wheel_2);
        end
    end
end

