function [u_opt, J_opt, is_feasible] = solve_ellipsoidal_mpc( ...
    x_t, N, A, B, d_vec, Q, R, P0, x_e, u_e, alpha_0, cfg)
% SOLVE_ELLIPSOIDAL_MPC Conventional MPC with exact quadratic ellipsoidal
% terminal constraint (x_N - x_e)' * P0 * (x_N - x_e) <= alpha_0, solved
% as a convex QCQP via fmincon (SQP with exact analytical gradients).

    nx = 3;
    Phi = zeros(N * nx, nx);
    Gam = zeros(N * nx, N);
    D_c = zeros(N * nx, 1);

    A_pow = eye(nx);
    for i = 1:N
        A_pow = A_pow * A;
        Phi((i-1)*nx + (1:nx), :) = A_pow;
        d_acc = zeros(nx, 1);
        A_j = eye(nx);
        for j = i:-1:1
            Gam((i-1)*nx + (1:nx), j) = A_j * B;
            d_acc = d_acc + A_j * d_vec;
            A_j = A_j * A;
        end
        D_c((i-1)*nx + (1:nx)) = d_acc;
    end

    if N > 1
        Q_bar = blkdiag(kron(eye(N - 1), Q), P0);
    else
        Q_bar = P0;
    end
    R_bar = R * eye(N);

    u_e_vec   = u_e * ones(N, 1);
    x_free_ue = Phi * x_t + D_c + Gam * u_e_vec - repmat(x_e, N, 1);

    H_qp = 2.0 * (R_bar + Gam' * Q_bar * Gam);
    H_qp = 0.5 * (H_qp + H_qp');
    f_qp = 2.0 * (Gam' * Q_bar * x_free_ue);

    lb = (cfg.u_tilde_min - u_e) * ones(N, 1);
    ub = (cfg.u_tilde_max - u_e) * ones(N, 1);

    Hx_bar = kron(eye(N), cfg.Hx_phys);
    hx_bar = repmat(cfg.hx_phys, N, 1);
    x_nom  = Phi * x_t + D_c + Gam * u_e_vec;
    G_lin  = Hx_bar * Gam;
    W_lin  = hx_bar - Hx_bar * x_nom;

    idx_N    = (N - 1) * nx + (1:nx);
    Gam_N    = Gam(idx_N, :);
    x_err_N0 = x_free_ue(idx_N);

    obj_fn = @(du) qp_objective(du, H_qp, f_qp);
    nlc_fn = @(du) ellip_constraint(du, x_err_N0, Gam_N, P0, alpha_0);

    du_init = zeros(N, 1);
    [du_sol, fval, ef] = fmincon(obj_fn, du_init, G_lin, W_lin, [], [], lb, ub, nlc_fn, cfg.nlp_opts);

    c_val       = ellip_constraint(du_sol, x_err_N0, Gam_N, P0, alpha_0);
    lin_viol    = max([0; G_lin * du_sol - W_lin]);
    is_feasible = (ef >= 1) && (c_val <= 1e-5) && (lin_viol <= 1e-5);

    u_opt  = du_sol + u_e_vec;
    x0_err = x_t - x_e;
    J_opt  = fval + x0_err' * Q * x0_err + x_free_ue' * Q_bar * x_free_ue;
end

function [f, g] = qp_objective(du, H_qp, f_qp)
    f = 0.5 * du' * H_qp * du + f_qp' * du;
    if nargout > 1
        g = H_qp * du + f_qp;
    end
end

function [c, ceq, gc, gceq] = ellip_constraint(du, x_err_N0, Gam_N, P0, alpha_0)
    xN  = x_err_N0 + Gam_N * du;
    c   = xN' * P0 * xN - alpha_0;
    ceq = [];
    if nargout > 2
        gc   = 2.0 * Gam_N' * (P0 * xN);
        gceq = [];
    end
end
