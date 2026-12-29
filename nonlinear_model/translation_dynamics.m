function [p_dot_G,p_ddot_G] = translation_dynamics(x, omega)

    z_G_hat = [0; 0; 1];
    p_dot_G = x(4:6);
    eta = x(7:9);

    % Implementation of (2.17)
    params = quadrotor_parameters();

    [~, R_BG] = rotation_matrices(eta);
    [~, T_B] = thrust_and_torque(omega);
   
    %this is p_G'' from 2.17
    p_ddot_G = (R_BG*T_B - params.D_B*p_dot_G- params.m*params.g*z_G_hat) / params.m;

end