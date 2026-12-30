function x_dot = quadrotor_dynamics(x, omega)

    [p_dot_G, p_ddot_G] = translation_dynamics(x, omega);

    [eta_dot, wb_dot] = rotation_dynamics(x, omega);

    x_dot = [p_dot_G;
             p_ddot_G;
             eta_dot;
             wb_dot];

end