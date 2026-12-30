function [Ac, Bc] = linearize_at_hover(x_hover, u_hover)

    import casadi.*

    [~, x, u, x_dot] = build_nonlinear_model();

    A = jacobian(x_dot, x);
    B = jacobian(x_dot, u);

    A_fun = Function('A_fun', {x, u}, {A});
    B_fun = Function('B_fun', {x, u}, {B});

    Ac = full(A_fun(x_hover, u_hover));
    Bc = full(B_fun(x_hover, u_hover));

end