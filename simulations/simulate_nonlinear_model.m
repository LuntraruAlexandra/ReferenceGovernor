function [t, X] = simulate_nonlinear_model(x0, U, dt)

    import casadi.*
    [~, x, omega, x_dot] = build_nonlinear_model();

    ode = struct('x', x, 'p', omega, 'ode', x_dot);
    F = integrator('F', 'cvodes', ode, 0, dt);
    %dt is the step for calling the integrator!

    N = size(U, 2);

    t = (0:N) * dt;

    X = zeros(12, N+1);

    X(:,1) = x0;

    for k = 1:N

        res = F('x0', X(:,k), 'p', U(:,k));

        X(:,k+1) = full(res.xf);

    end

end