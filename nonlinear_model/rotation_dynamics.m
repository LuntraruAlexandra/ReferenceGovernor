function [eta_dot, wb_dot]=rotation_dynamics(x,omega)
    %used Laborator_drona.pdf Newton-Euler --> eq (8) + (12)
    params = quadrotor_parameters();
    [tau_B,~]=thrust_and_torque(omega)
    Ixx = params.I_B(1,1);
    Iyy = params.I_B(2,2);
    Izz = params.I_B(3,3);
    eta = x(7:9);
    wb = x(10:12);
    wb_dot = [(Iyy - Izz)/Ixx * wb(2)*wb(3);
              (Izz - Ixx)/Iyy * wb(3)*wb(1);
              (Ixx - Iyy)/Izz * wb(1)*wb(2)] ...
              + [tau_B(1)/Ixx;
                 tau_B(2)/Iyy;
                 tau_B(3)/Izz];

    % eq (10) from lab; (2.6) from Greiff
    W_eta = angular_velocity_mapping(eta);
    eta_dot = W_eta \ wb;
    
end