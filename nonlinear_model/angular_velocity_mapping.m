function W_eta = angular_velocity_mapping(eta)
    phi = eta(1);
    theta = eta(2);

    W_eta = [1  0          -sin(theta);
             0  cos(phi)    cos(theta)*sin(phi);
             0 -sin(phi)    cos(theta)*cos(phi)];
end