%there is a difference between the chosen states
%last element for my implementation is wb while
%for the greiff one it is eta_dot
%but due to the mapping the same matrices A and B are obtained
%this script compares theoretical matrices obtained from the reference vs
%the ones with jacobian obtained with casadi
params = quadrotor_parameters();

[x_hover, omega_hover] = hover([0;0;1]);

[tau_B, T_B] = thrust_and_torque(omega_hover);
u_hover = [T_B(3); tau_B];

[Ac, Bc] = linearize_at_hover(x_hover, u_hover);

Z = zeros(3);
I = eye(3);

G = [0 params.g 0;
    -params.g 0 0;
     0 0 0];

A_theoretical = [
    Z I Z Z;
    Z -params.D_B/params.m G Z;
    Z Z Z I;
    Z Z Z Z
];

B_theoretical = [
    zeros(3,1) Z;
    [0;0;1/params.m] Z;
    zeros(3,1) Z;
    zeros(3,1) (params.I_B \ I)
];

error_A = norm(Ac - A_theoretical)
error_B = norm(Bc - B_theoretical)