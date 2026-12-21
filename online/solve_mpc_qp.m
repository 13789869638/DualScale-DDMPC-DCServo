function [u_opt, J_opt, is_feasible, slack_val] = solve_mpc_qp( ...
    x_t, N, A, B, d_vec, Q, R, P_term, x_e, u_e, rci, use_multistep_rci, cfg)
% SOLVE_MPC_QP Strictly convex quadratic program for polyhedral MPC in
% physical coordinates.
%
% When use_multistep_rci == true (Proposed DD-MPC & Static Polyhedral N=2):
%   Enforces exact all-horizon multi-vertex safe input constraints
%     u_{i|k} in U_safe(x_{i|k}),  for all i = 0, ..., N-1,
%   using scalar box compression at i=0 and precomputed vectorized linear
%   inequalities at i = 1, ..., N-1. This automatically implies
%   x_{i+1|k} in X_f^{RCI} subseteq X_phys for all i = 0, ..., N-1 and
%   guarantees strict feasibility of shifted sequences across all vertices.
%
% When use_multistep_rci == false (Long-Horizon Benchmark N=15):
%   Enforces standard state box constraints on i=1..N-1 and terminal
%   polytope constraint H*x_{N|k} <= h.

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
        Q_bar = blkdiag(kron(eye(N - 1), Q), P_term);
    else
        Q_bar = P_term;
    end
    R_bar = R * eye(N);

    % Shifted decision variable du = u_tilde - u_e * ones(N, 1)
    u_e_vec   = u_e * ones(N, 1);
    x_free_ue = Phi * x_t + D_c + Gam * u_e_vec - repmat(x_e, N, 1);

    H_qp = 2.0 * (R_bar + Gam' * Q_bar * Gam);
    H_qp = 0.5 * (H_qp + H_qp');
    f_qp = 2.0 * (Gam' * Q_bar * x_free_ue);

    % Base box bounds on shifted inputs
    lb = (cfg.u_tilde_min - u_e) * ones(N, 1);
    ub = (cfg.u_tilde_max - u_e) * ones(N, 1);

    G_list = [];
    W_list = [];

    if use_multistep_rci
        % Step i = 0: exact analytical scalar safe interval U_safe(x_t)
        [u_lo, u_hi] = safe_u0_interval(x_t, rci, cfg.u_tilde_min, cfg.u_tilde_max);
        if u_lo <= u_hi + 1e-6
            lb(1) = max(lb(1), u_lo - u_e);
            ub(1) = min(ub(1), u_hi - u_e);
            if lb(1) > ub(1)
                mid = 0.5 * (lb(1) + ub(1));
                lb(1) = mid; ub(1) = mid;
            end
        end

        % Steps i = 1, ..., N-1: exact all-horizon multi-vertex safe input
        % constraints H*(A^(v)*x_{i|k} + B^(v)*u_{i|k} + d^(v)) <= h_shr
        if N > 1
            n_rows = size(rci.H_A_all, 1);
            G_list = zeros((N - 1) * n_rows, N);
            W_list = zeros((N - 1) * n_rows, 1);
            for i = 1:(N - 1)
                idx_x   = (i - 1) * nx + (1:nx);
                Gam_i   = Gam(idx_x, :);
                x_nom_i = Phi(idx_x, :) * x_t + D_c(idx_x) + Gam_i * u_e_vec;

                G_i = rci.H_A_all * Gam_i;
                G_i(:, i + 1) = G_i(:, i + 1) + rci.H_B_all;
                W_i = rci.h_rhs_all - rci.H_A_all * x_nom_i - rci.H_B_all * u_e;

                r_out = (i - 1) * n_rows + (1:n_rows);
                G_list(r_out, :) = G_i;
                W_list(r_out)    = W_i;
            end
        end
    else
        % Standard long-horizon polyhedral MPC formulation
        if N > 1
            Hx_bar    = kron(eye(N - 1), cfg.Hx_phys);
            hx_bar    = repmat(cfg.hx_phys, N - 1, 1);
            idx_int   = 1 : (N - 1) * nx;
            x_nom_int = Phi(idx_int, :) * x_t + D_c(idx_int) + Gam(idx_int, :) * u_e_vec;
            G_list    = [G_list; Hx_bar * Gam(idx_int, :)];
            W_list    = [W_list; hx_bar - Hx_bar * x_nom_int];
        end
        idx_N   = (N - 1) * nx + (1:nx);
        x_nom_N = Phi(idx_N, :) * x_t + D_c(idx_N) + Gam(idx_N, :) * u_e_vec;
        G_list  = [G_list; rci.H * Gam(idx_N, :)];
        W_list  = [W_list; rci.h - rci.H * x_nom_N];
    end

    [du_sol, fval, ef] = quadprog(H_qp, f_qp, G_list, W_list, [], [], lb, ub, [], cfg.qp_opts);

    if ef >= 1
        is_feasible = true;
        slack_val   = 0.0;
        u_opt       = du_sol + u_e_vec;
        x0_err      = x_t - x_e;
        J_opt       = fval + x0_err' * Q * x0_err + x_free_ue' * Q_bar * x_free_ue;
    else
        % Exact-penalty soft relaxation fallback (only under severe noise excursions)
        is_feasible = false;
        rho1 = 1e4; rho2 = 1e5;
        H_sl  = blkdiag(H_qp, 2.0 * rho2);
        f_sl  = [f_qp; rho1];
        G_sl  = [G_list, -ones(size(G_list, 1), 1)];
        lb_sl = [lb; 0.0];
        ub_sl = [ub; inf];
        [sol_sl, ~, ef_sl] = quadprog(H_sl, f_sl, G_sl, W_list, [], [], lb_sl, ub_sl, [], cfg.qp_opts);
        if ef_sl >= 1
            du_sol    = sol_sl(1:N);
            slack_val = sol_sl(N + 1);
        else
            du_sol    = min(max(-H_qp \ f_qp, lb), ub);
            slack_val = inf;
        end
        u_opt  = du_sol + u_e_vec;
        x0_err = x_t - x_e;
        J_opt  = 0.5 * du_sol' * H_qp * du_sol + f_qp' * du_sol + ...
                 x0_err' * Q * x0_err + x_free_ue' * Q_bar * x_free_ue;
    end
end
