function [A, B, E] = disc_servo_model(J, B_fric, K_t, K_b, R_a, L_a, T_s)
% DISC_SERVO_MODEL Exact zero-order hold (ZOH) discretization of the 3rd-order
% permanent-magnet DC servomotor electromechanical model.
    A_c = [0,             1,           0;
           0, -B_fric / J,   K_t / J;
           0, -K_b / L_a,   -R_a / L_a];
    B_c = [0; 0; 1 / L_a];
    E_c = [0; -1 / J; 0];

    M_aug = [A_c, B_c, E_c; zeros(2, 5)];
    M_d   = expm(M_aug * T_s);

    A = M_d(1:3, 1:3);
    B = M_d(1:3, 4);
    E = M_d(1:3, 5);
end
