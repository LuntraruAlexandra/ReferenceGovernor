function[f, x, u, x_dot] = build_nonlinear_model()
    %Modelling and Control of the Crazyflie Quadrotor 
    % for Aggressive and Autonomous Flight by Optical Flow Driven State Estimation
    %Marcus Greiff
    import casadi.*

    %omega = [omega1 omega2 omega3 omega4]'; omegai -- angular speed of each
    %rotor i
    %omega = SX.sym('omega',4,1);
    
    %% state 
    %p = [x y z]'; -- position in global coordinate system
    p_G = SX.sym('p_G', 3, 1);
    v_G = SX.sym('v_G', 3, 1);
    %eta = [phi theta psi]' -- angles roll, pitch, yaw; how the drone is
    %oriented compared to the global system
    eta = SX.sym('eta', 3, 1);
    %w_B= [wx wy wz]'; -- angular velocities of the body but compared to its own
    %axes
    w_B = SX.sym('w_B', 3, 1);
    
    x = vertcat(p_G, v_G, eta, w_B);
    
    
    %%
    % u = [T tau_phi tau_theta tau_psi]'
    u = SX.sym('u', 4, 1);
    x_dot = quadrotor_dynamics(x, u);
    
    f = Function('f', {x, u}, {x_dot});
end