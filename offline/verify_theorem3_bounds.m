function thm3 = verify_theorem3_bounds(cfg, rci, s1)
% VERIFY_THEOREM3_BOUNDS Numerically evaluate the Theorem 3 local UUB
% constants (alpha*, d0, c_u, w_bar_res, eq_shift, and local ellipsoid
% volume) at the post-drift locked operating point in Scenario 1.

    rp = s1.res.proposed2;
    Ra_lock = rp.Ra_hist(end);
    J_lock  = rp.J_hist(end);
    TL_lock = rp.TL_hist(end);

    [A_hat, B_hat, E_hat] = disc_servo_model(J_lock, cfg.B_m, cfg.K_t, cfg.K_b, ...
                                             Ra_lock, cfg.L_a, cfg.T_s);
    d_hat  = E_hat * TL_lock;
    xe_hat = [cfg.theta_ref; 0.0; TL_lock / cfg.K_t];
    ue_hat = Ra_lock * (TL_lock / cfg.K_t);
    [P_star, K_star] = solve_dare_kleinman(A_hat, B_hat, cfg.Q, cfg.R, cfg.Q, 20);

    % True post-drift model
    [A_tr, B_tr, E_tr] = disc_servo_model(cfg.J_drift_s1, cfg.B_m, cfg.K_t, cfg.K_b, ...
                                          cfg.Ra_drift_s1, cfg.L_a, cfg.T_s);
    d_tr  = E_tr * cfg.TL_drift_s1;
    xe_tr = [cfg.theta_ref; 0.0; cfg.TL_drift_s1 / cfg.K_t];

    % 1. Exact maximal local invariant ellipsoid E* = {e : e'*P*e <= alpha*}
    % satisfying xe_hat + e in X_f^{RCI} and ue_hat + K*e in U_safe(xe_hat + e)
    P_inv = inv(P_star);
    A_ineq = [rci.H;
              K_star;
             -K_star;
              rci.H_A_all + rci.H_B_all * K_star];
    b_ineq = [rci.h - rci.H * xe_hat;
              cfg.u_tilde_max - ue_hat;
              ue_hat - cfg.u_tilde_min;
              rci.h_rhs_all - rci.H_A_all * xe_hat - rci.H_B_all * ue_hat];

    alphas = inf(size(A_ineq, 1), 1);
    for i = 1:size(A_ineq, 1)
        ai = A_ineq(i, :)';
        denom = ai' * P_inv * ai;
        if denom > 1e-14
            if b_ineq(i) <= 0
                alphas(i) = 0.0;
            else
                alphas(i) = (b_ineq(i)^2) / denom;
            end
        end
    end
    alpha_star = min(alphas);
    vol_Estar  = (4.0 / 3.0) * pi * (alpha_star^1.5) / sqrt(det(P_star));

    lmin_Q = min(eig(cfg.Q));
    lmax_P = max(eig(P_star));
    d0     = (lmin_Q / lmax_P) * alpha_star;
    c_u    = lmax_P + cfg.N_short * lmin_Q;

    % 2. Exact supremum of one-step model mismatch w_bar_res over X_f^{RCI} x U
    % (convex norm over polytope attains maximum at extreme vertices)
    dA = A_tr - A_hat;
    dB = B_tr - B_hat;
    dd = d_tr - d_hat;
    w_res_max = 0.0;
    u_ext = [cfg.u_tilde_min, cfg.u_tilde_max];
    for iv = 1:size(rci.V, 1)
        xv = rci.V(iv, :)';
        for iu = 1:2
            val = norm(dA * xv + dB * u_ext(iu) + dd, 2);
            if val > w_res_max
                w_res_max = val;
            end
        end
    end

    % 3. Local mismatch evaluated on actual post-lock trajectory
    k_lock = find(rp.did_update, 1, 'last') + 1;
    if isempty(k_lock) || k_lock > cfg.N_sim_s1
        k_lock = cfg.k_drift_s1 + 1;
    end
    w_res_traj = 0.0;
    for k = k_lock:cfg.N_sim_s1
        val = norm(dA * rp.x_tr(:, k) + dB * rp.u_tr(k) + dd, 2);
        if val > w_res_traj
            w_res_traj = val;
        end
    end

    % Check whether x0 and post-lock state lie inside Gamma_2
    e0_val   = (cfg.x0_tilde - xe_hat)' * P_star * (cfg.x0_tilde - xe_hat);
    elock    = rp.x_tr(:, k_lock) - xe_hat;
    [~, V_lock] = solve_mpc_qp(rp.x_tr(:, k_lock), cfg.N_short, A_hat, B_hat, d_hat, ...
                               cfg.Q, cfg.R, P_star, xe_hat, ue_hat, rci, true, cfg);

    thm3.alpha_star      = alpha_star;
    thm3.vol_Estar       = vol_Estar;
    thm3.lmin_Q          = lmin_Q;
    thm3.lmax_P          = lmax_P;
    thm3.d0              = d0;
    thm3.c_u             = c_u;
    thm3.gamma2_level    = cfg.N_short * d0 + alpha_star;
    thm3.w_bar_res       = w_res_max;
    thm3.w_res_traj      = w_res_traj;
    thm3.eq_shift_norm   = norm(xe_hat - xe_tr, 2);
    thm3.e0_Pnorm2       = e0_val;
    thm3.V_at_lock       = V_lock;
    thm3.lock_in_gamma2  = (V_lock <= thm3.gamma2_level);
    thm3.k_lock          = k_lock;

    fprintf('  [Theorem 3 Check] alpha* = %.4f (Vol(E*) = %.2f), d0 = %.4f, 2*d0+alpha* = %.4f\n', ...
            alpha_star, vol_Estar, d0, thm3.gamma2_level);
    fprintf('  [Theorem 3 Check] w_bar_res (global RCI) = %.4f, w_res (post-lock traj) = %.4e, ||xe_hat - xe|| = %.4e\n', ...
            w_res_max, w_res_traj, thm3.eq_shift_norm);
    fprintf('  [Theorem 3 Check] V(e_lock) = %.4e <= 2*d0+alpha* = %.4f -> In Gamma_2 at lock-in: %s\n', ...
            V_lock, thm3.gamma2_level, string(thm3.lock_in_gamma2));
end
