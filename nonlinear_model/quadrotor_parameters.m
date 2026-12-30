function params = quadrotor_parameters()

    % Physical parameters
    params.m = 0.029; 
    params.g = 9.81; 
    params.l = 0.046; %distance between motor and centre of mass

    % Rotor parameters
    params.k = 2.2e-8; %
    params.b = 1e-9; %b = bi assumption as drag coefficients of rotors
    params.I_M = 1e-9;

    % Moments of inertia
    params.I11 = 1.4e-5;    
    params.I22 = 1.4e-5;
    params.I33 = 2.17e-5;

    % intertia tensor (body coordinate system)
    params.I_B = diag([params.I11, params.I22, params.I33]);

    
    % Drag matrix
    %chose them all eqaul according to the paper for simplified results
    params.D11 = 0.001; %drag coefficients at translation
    params.D22 = 0.001;
    params.D33 = 0.001;

    params.D_B = diag([params.D11, params.D22, params.D33]);

    params.beta1_pwm = 0.35;
    params.beta2_pwm = 0.26;
    params.V_battery = 3.7;

end