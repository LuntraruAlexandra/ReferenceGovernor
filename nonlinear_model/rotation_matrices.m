function [R_GB, R_BG] = rotation_matrices(eta)    
    [R_psi, R_theta, R_phi] = basic_rotations(eta);

    %global(fixed) to body transform
    R_GB = R_phi * R_theta * R_psi;
    
    %body to global transform
    
    R_BG = R_GB';
end