function [P_sol, K_sol] = solve_dare_kleinman(A, B, Q, R, P_init, n_iter)
% SOLVE_DARE_KLEINMAN Solve the discrete algebraic Riccati equation (DARE)
% via Hewer's quadratically convergent policy iteration. Requires zero
% Control System Toolbox calls.

    if nargin < 6
        n_iter = 4;
    end
    n = size(A, 1);

    % Ensure a stabilizing initial gain before starting Hewer's iteration
    P = 0.5 * (P_init + P_init');
    K = -(R + B' * P * B) \ (B' * P * A);
    if max(abs(eig(A + B * K))) >= 0.999
        P = Q;
        for k = 1:40
            P = A' * P * A - (A' * P * B) * ((R + B' * P * B) \ (B' * P * A)) + Q;
            P = 0.5 * (P + P');
        end
    end

    % Quadratically convergent Hewer iterations (9x9 linear system for n=3)
    I_n2 = eye(n * n);
    for it = 1:n_iter
        K      = -(R + B' * P * B) \ (B' * P * A);
        Acl    = A + B * K;
        rhs    = -(Q + K' * R * K);
        M_lyap = kron(Acl', Acl') - I_n2;
        p_vec  = M_lyap \ rhs(:);
        P_new  = reshape(p_vec, n, n);
        P      = 0.5 * (P_new + P_new');
    end

    P_sol = P;
    K_sol = -(R + B' * P_sol * B) \ (B' * P_sol * A);
end
