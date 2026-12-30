clc;
clear;
close all;
dt = 0.01;
T_sim = 5;
N = round(T_sim / dt);

%% Scenario 1 - Hover


[x_hover, omega_hover] = hover([0; 0; 1]);%initial conditions
U = repmat(omega_hover, 1, N);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X,U, 'Scenario 1 - Hover');
%% Scenario 2 - Motors off

T_sim = 0.4;
N = round(T_sim / dt);

U = zeros(4, N);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X,U, 'Scenario 2 - Motors off');

%% Scenario 3 - Increased thrust

T_sim = 3;
N = round(T_sim / dt);

U = repmat(omega_hover, 1, N);

k_step = round(1 / dt) + 1;

U(:, k_step:end) = 1.1 * omega_hover * ones(1, N-k_step+1);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, 'Scenario 3 - Increased thrust');
%% Scenario 4 - Rotor imbalance

T_sim = 0.4;
N = round(T_sim / dt);

U = repmat(omega_hover, 1, N);

U(4,:) = 1.1 * U(4,:);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);
%% Scenario 5 - Pure roll

T_sim = 0.3;
N = round(T_sim / dt);

U = repmat(omega_hover, 1, N);

delta = 0.05;

U(2,:) = sqrt(1-delta) * omega_hover(2);
U(4,:) = sqrt(1+delta) * omega_hover(4);

[t, X] = simulate_nonlinear_model(x_hover, U, dt);

plot_simulation(t, X, U, 'Scenario 5 - Pure roll');
plot_simulation(t, X, U, 'Scenario 4 - Rotor imbalance');