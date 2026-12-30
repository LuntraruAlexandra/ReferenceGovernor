[f, ~, ~, ~] = build_nonlinear_model();

[x_hover, omega_hover] = hover([0; 0; 1]);

x_dot_hover = full(f(x_hover, omega_hover));

disp(x_dot_hover);

assert(norm(x_dot_hover, inf) < 1e-10);
