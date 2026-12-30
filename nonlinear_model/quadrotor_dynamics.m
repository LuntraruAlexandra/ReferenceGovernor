function x_dot = quadrotor_dynamics(x, u)
    T_B = [0; 0; u(1)];
    tau_B = u(2:4);
    [p_dot_G, p_ddot_G] = translation_dynamics(x, T_B);

    [eta_dot, wb_dot] = rotation_dynamics(x, tau_B);

    x_dot = [p_dot_G;p_ddot_G;eta_dot;wb_dot];

end