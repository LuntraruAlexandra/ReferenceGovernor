function[tau_B,T_B]=thrust_and_torque(omega)
    params = quadrotor_parameters();
    
    %implementation for "+" configuration of the drone
    %roll torque
     tau_phi = params.k * params.l *(-omega(2)^2 + omega(4)^2);

    %pitch torque
    tau_theta = params.k * params.l *(-omega(1)^2 + omega(3)^2);

    %yaw torque
    tau_psi = params.b*...
    (-omega(1)*omega(1)+omega(2)*omega(2)-omega(3)*omega(3)+omega(4)*omega(4));

    %torque vector
    tau_B = [tau_phi tau_theta tau_psi]';

    %thrust vector
    T_B = [0 0 params.k*sum(omega.^2)]';
end