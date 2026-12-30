function [x_hover, omega_hover] = hover(p_hover)

    params = quadrotor_parameters();

    x_hover = [p_hover; zeros(9,1)];

    omega_h = sqrt(params.m * params.g / (4*params.k));

    omega_hover = omega_h * ones(4,1);

end