%Modelling and Control of the Crazyflie Quadrotor 
% for Aggressive and Autonomous Flight by Optical Flow Driven State Estimation
%Marcus Greiff

import casadi.*

%eta = [phi theta psi]' -- angles roll, pitch, yaw; how the drone is
%oriented compared to the global system
eta   = SX.sym('eta',3,1);
[R_GB,R_BG] = rotation_matrices(eta);

%p = [x y z]'; -- position in global coordinate system
p = SX.sym('p',3,1);

%w_B= [wx wy wz]'; -- angular velocities of the body but compared to its own
%axes
w_B = SX.sym('w',3,1);

%for the global system
w_G = R_BG*w_B;

%omega = [omega1 omega2 omega3 omega4]'; omegai -- angular speed of each
%rotor i
omega = SX.sym('omega',4,1);
%(2.6)
W_eta = angular_velocity_mapping(eta);
eta_dot = W_eta\w_B;

%% state 
p_G = SX.sym('p_G', 3, 1);
v_G = SX.sym('v_G', 3, 1);
eta = SX.sym('eta', 3, 1);
w_B = SX.sym('w_B', 3, 1);

x = vertcat(p_G, v_G, eta, w_B);

%% get torque vector
[tau_B,T_B]=thrust_and_torque(omega);



