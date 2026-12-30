function plot_simulation(t, X, U, Omega, scenario_name)

    figure('Name', scenario_name, ...
           'NumberTitle', 'off', ...
           'Position', [100 50 1300 900]);

    tiledlayout(4,2, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    % position
    nexttile;
    plot(t, X(1:3,:), 'LineWidth', 1.5);
    legend('x', 'y', 'z');
    xlabel('Time [s]');
    ylabel('Position [m]');
    title('Position - Global');
    grid on;

    % linear velocity
    nexttile;
    plot(t, X(4:6,:), 'LineWidth', 1.5);
    legend('v_x', 'v_y', 'v_z');
    xlabel('Time [s]');
    ylabel('Velocity [m/s]');
    title('Linear velocity - Global');
    grid on;

    yl = ylim;
    ylim([min(yl(1), -0.01), max(yl(2), 0.01)]);

    % orientation
    nexttile;
    plot(t, rad2deg(X(7:9,:)), 'LineWidth', 1.5);
    legend('\phi', '\theta', '\psi');
    xlabel('Time [s]');
    ylabel('Angle [deg]');
    title('Orientation - Body vs Global');
    grid on;

    % angular velocity of the drone
    nexttile;
    plot(t, X(10:12,:), 'LineWidth', 1.5);
    legend('\omega_x', '\omega_y', '\omega_z');
    xlabel('Time [s]');
    ylabel('Angular velocity [rad/s]');
    title('Angular velocity - Body');
    grid on;

    yl = ylim;
    ylim([min(yl(1), -0.01), max(yl(2), 0.01)]);

    % total thrust
    nexttile;
    stairs(t, [U(1,:) U(1,end)], 'LineWidth', 1.5);
    legend('T');
    xlabel('Time [s]');
    ylabel('Thrust [N]');
    title('Control input - Total thrust');
    grid on;
    ylim([0, max(0.01, 1.2*max(U(1,:)))]);

    %torques
    nexttile;
    stairs(t, [U(2:4,:) U(2:4,end)]', 'LineWidth', 1.5);
    legend('\tau_\phi', '\tau_\theta', '\tau_\psi');
    xlabel('Time [s]');
    ylabel('Torque [N m]');
    title('Control inputs - Torques');
    grid on;
    tau_max = max(abs(U(2:4,:)), [], 'all');
    tau_max = max(tau_max, 1e-4);
    ylim(1.2 * [-tau_max, tau_max]);

    % angular velocity of each rotor
    nexttile([1 2]);
    stairs(t, [Omega Omega(:,end)]', 'LineWidth', 1.5);
    legend('\Omega_1', '\Omega_2', '\Omega_3', '\Omega_4');
    xlabel('Time [s]');
    ylabel('Rotor speed [rad/s]');
    title('Rotor speeds');
    grid on;
    sgtitle(scenario_name, 'FontSize', 16, 'FontWeight', 'bold');

end