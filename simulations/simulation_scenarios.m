clc;
clear;
close all;

dt = 0.01;
T_sim = 5;
N = round(T_sim / dt);

%% Scenario 1 - Hover

[x_hover, omega_hover] = hover([0; 0; 1]); %initial conditions

Omega = repmat(omega_hover, 1, N);
U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 1 - Hover');

%% Scenario 2 - Motors off

T_sim = 0.4;
N = round(T_sim / dt);

Omega = zeros(4, N);
U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 2 - Motors off');

%% Scenario 3 - Increased thrust

T_sim = 3;
N = round(T_sim / dt);

Omega = repmat(omega_hover, 1, N);

k_step = round(1 / dt) + 1;

Omega(:, k_step:end) = 1.1 * omega_hover * ones(1, N-k_step+1);

U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 3 - Increased thrust');

%% Scenario 4 - Rotor imbalance

T_sim = 0.4;
N = round(T_sim / dt);

Omega = repmat(omega_hover, 1, N);

Omega(4,:) = 1.1 * Omega(4,:);

U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 4 - Rotor imbalance');

%% Scenario 5 - Pure roll

T_sim = 0.3;
N = round(T_sim / dt);

Omega = repmat(omega_hover, 1, N);

delta = 0.05;

Omega(2,:) = sqrt(1-delta) * omega_hover(2);
Omega(4,:) = sqrt(1+delta) * omega_hover(4);

U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 5 - Pure roll');

%% Scenario 6 - Pure pitch

T_sim = 0.3;
N = round(T_sim / dt);

Omega = repmat(omega_hover, 1, N);

delta = 0.05;

Omega(1,:) = sqrt(1-delta) * omega_hover(1);
Omega(3,:) = sqrt(1+delta) * omega_hover(3);

U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 6 - Pure pitch');

%% Scenario 7 - Pure yaw

T_sim = 0.3;
N = round(T_sim / dt);

Omega = repmat(omega_hover, 1, N);

delta = 0.05;

Omega(1,:) = sqrt(1-delta) * omega_hover(1);
Omega(2,:) = sqrt(1+delta) * omega_hover(2);
Omega(3,:) = sqrt(1-delta) * omega_hover(3);
Omega(4,:) = sqrt(1+delta) * omega_hover(4);

U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 7 - Pure yaw');

%% Scenario 8 - Initial inclination

T_sim = 0.5;
N = round(T_sim / dt);

x0 = x_hover;
x0(7) = deg2rad(10);

Omega = repmat(omega_hover, 1, N);
U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x0, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 8 - Initial inclination');

%% Scenario 9 - Initial linear velocity

T_sim = 30;
N = round(T_sim / dt);

x0 = x_hover;
x0(4) = 1;

Omega = repmat(omega_hover, 1, N);
U = rotor_to_control(Omega);

[t, X] = simulate_nonlinear_model(x0, U, dt);

plot_simulation(t, X, U, Omega, 'Scenario 9 - Initial linear velocity');


function U = rotor_to_control(Omega)

    N = size(Omega, 2);
    U = zeros(4, N);

    for k = 1:N
        [tau_B, T_B] = thrust_and_torque(Omega(:,k));
        U(:,k) = [T_B(3); tau_B];
    end

end