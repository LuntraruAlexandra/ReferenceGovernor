function plot_simulation(t, X, U, scenario_name)

    figure('Name', scenario_name, 'NumberTitle', 'off');

    %position
    subplot(3,2,1);
    plot(t, X(1:3,:), 'LineWidth', 1.5);
    legend('x', 'y', 'z');
    xlabel('Time [s]');
    ylabel('Position [m]');
    title('Position - Global');
    grid on;

    %linear velocity
    subplot(3,2,2);
    plot(t, X(4:6,:), 'LineWidth', 1.5);
    legend('v_x', 'v_y', 'v_z');
    xlabel('Time [s]');
    ylabel('Velocity [m/s]');
    title('Linear velocity - Global');
    grid on;

    yl = ylim;
    ylim([min(yl(1), -0.01), max(yl(2), 0.01)]);

    %orientation
    subplot(3,2,3);
    plot(t, rad2deg(X(7:9,:)), 'LineWidth', 1.5);
    legend('\phi', '\theta', '\psi');
    xlabel('Time [s]');
    ylabel('Angle [deg]');
    title('Orientation - Body vs Global');
    grid on;

    %angular velocity of the drone on each axis
    subplot(3,2,4);
    plot(t, X(10:12,:), 'LineWidth', 1.5);
    legend('\omega_x', '\omega_y', '\omega_z');
    xlabel('Time [s]');
    ylabel('Angular velocity [rad/s]');
    title('Angular velocity - Body');
    grid on;

    yl = ylim;
    ylim([min(yl(1), -0.01), max(yl(2), 0.01)]);

    %angular velocity of each motor
    subplot(3,2,[5 6]);
    stairs(t, [U U(:,end)]', 'LineWidth', 1.5);
    legend('\Omega_1', '\Omega_2', '\Omega_3', '\Omega_4');
    xlabel('Time [s]');
    ylabel('Rotor speed [rad/s]');
    title('Control inputs - Rotor speeds');
    grid on;

    % General title
    sgtitle(scenario_name, 'FontSize', 16, 'FontWeight', 'bold');

end