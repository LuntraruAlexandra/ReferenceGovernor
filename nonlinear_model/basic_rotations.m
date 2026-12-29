function[R_psi, R_theta, R_phi] = basic_rotations(eta)
    %eta = [phi theta psi]'
    
    phi = eta(1);
    theta = eta(2);
    psi = eta(3);
    
    R_psi = [cos(psi), sin(psi), 0;
            -sin(psi), cos(psi), 0;
            0,        0,        1];
    
    R_theta = [cos(theta), 0, -sin(theta);
               0,          1,  0;
               sin(theta), 0,  cos(theta)];
    
    R_phi = [1,  0,         0;
            0,  cos(phi),  sin(phi);
            0, -sin(phi),  cos(phi)];
end