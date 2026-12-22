function est = adaptive_rls_update(est, xm_k, u_k, xm_next, cfg)
% ADAPTIVE_RLS_UPDATE Slow-scale event-triggered closed-loop physical
% parameter identification using trapezoidal-quadrature conditional-forgetting
% RLS with exact P_{m,k}^{-1}-metric projection onto P_mech, followed by
% Hewer's discrete Riccati policy iteration.

    lam = cfg.lam_rls;
    enable_hewer   = ~isfield(est, 'enable_hewer')   || est.enable_hewer;
    enable_trigger = ~isfield(est, 'enable_trigger') || est.enable_trigger;

    % 1. One-step prediction residual with exponential moving average smoothing
    x_pred = est.A_hat * xm_k + est.B_hat * u_k + est.d_hat;
    res_k  = norm(xm_next - x_pred, 2);
    est.r_filt        = cfg.ema_beta * est.r_filt + (1.0 - cfg.ema_beta) * res_k;
    est.last_residual = est.r_filt;

    % 2. Event-triggered reactivation when filtered residual exceeds threshold
    if ~enable_trigger
        est.Flag = 0;
    elseif est.Flag == 1 && est.r_filt > cfg.delta_trig
        est.Flag       = 0;
        est.settle_cnt = 0;
        est.P_rls_e    = cfg.P_rls_e0;
        est.P_rls_m    = cfg.P_rls_m0;
    end

    % 3. Slow-scale conditional-forgetting metric-projected RLS + certified P^t
    est.did_update = false;
    if est.Flag == 0
        est.did_update = true;
        prev_vec = [est.Ra_hat; 1.0 / est.p_mech(1); est.p_mech(2) / est.p_mech(1)];

        % Midpoint/trapezoidal quadrature over [k*Ts, (k+1)*Ts]
        i_avg = 0.5 * (xm_k(3) + xm_next(3));
        w_avg = 0.5 * (xm_k(2) + xm_next(2));

        % Electrical loop: conditional-forgetting scalar RLS for R_a
        phi_e = cfg.T_s * i_avg;
        y_e   = cfg.T_s * u_k - cfg.K_b * cfg.T_s * w_avg - cfg.L_a * (xm_next(3) - xm_k(3));
        if abs(phi_e) > 2e-3
            K_e_try = (est.P_rls_e * phi_e) / (lam + phi_e^2 * est.P_rls_e);
            P_e_try = (1.0 - K_e_try * phi_e) * est.P_rls_e / lam;
            if P_e_try <= cfg.cov_cap_e
                lam_e_k = lam;
                K_e     = K_e_try;
                P_e_new = P_e_try;
            else
                lam_e_k = 1.0;
                K_e     = (est.P_rls_e * phi_e) / (lam_e_k + phi_e^2 * est.P_rls_e);
                P_e_new = (1.0 - K_e * phi_e) * est.P_rls_e;
            end
            Ra_raw      = est.Ra_hat + K_e * (y_e - phi_e * est.Ra_hat);
            est.Ra_hat  = min(max(Ra_raw, cfg.Ra_bounds(1)), cfg.Ra_bounds(2));
            est.P_rls_e = P_e_new;
        end

        % Mechanical loop: conditional-forgetting 2D RLS + exact P_m^{-1}-metric projection
        phi_m = [cfg.T_s * (cfg.K_t * i_avg - cfg.B_m * w_avg); -cfg.T_s];
        y_m   = xm_next(2) - xm_k(2);

        K_m_try = (est.P_rls_m * phi_m) / (lam + phi_m' * est.P_rls_m * phi_m);
        P_m_try = (est.P_rls_m - K_m_try * (phi_m' * est.P_rls_m)) / lam;
        if trace(P_m_try) <= cfg.cov_cap_m
            K_m     = K_m_try;
            P_m_new = P_m_try;
        else
            K_m     = (est.P_rls_m * phi_m) / (1.0 + phi_m' * est.P_rls_m * phi_m);
            P_m_new = est.P_rls_m - K_m * (phi_m' * est.P_rls_m);
        end
        P_m_new = 0.5 * (P_m_new + P_m_new');
        est.P_rls_m = P_m_new;

        p_raw = est.p_mech + K_m * (y_m - phi_m' * est.p_mech);
        est.p_mech = project_p_mech_metric(p_raw, P_m_new, cfg.J_bounds, cfg.TL_bounds);

        % Reconstruct discrete prediction model and shifted equilibrium
        est.J_hat  = 1.0 / est.p_mech(1);
        est.TL_hat = est.p_mech(2) / est.p_mech(1);
        [est.A_hat, est.B_hat, est.E_hat] = disc_servo_model( ...
            est.J_hat, cfg.B_m, cfg.K_t, cfg.K_b, est.Ra_hat, cfg.L_a, cfg.T_s);
        est.d_hat  = est.E_hat * est.TL_hat;
        i_e_hat    = est.TL_hat / cfg.K_t;
        est.xe_hat = [cfg.theta_ref; 0.0; i_e_hat];
        est.ue_hat = est.Ra_hat * i_e_hat;

        % Terminal weighting matrix update via Hewer's discrete Riccati iteration
        if enable_hewer
            [est.P_hat, ~] = solve_dare_kleinman( ...
                est.A_hat, est.B_hat, cfg.Q, cfg.R, est.P_hat, cfg.n_pi);
        end

        % Hysteresis lock-in criterion to return to steady-state (Flag = 1)
        if enable_trigger
            curr_vec = [est.Ra_hat; est.J_hat; est.TL_hat];
            rel_diff = norm((curr_vec - prev_vec) ./ max(abs(prev_vec), 1e-3), 2);
            if rel_diff < cfg.eps_param && est.r_filt < cfg.delta_lock
                est.settle_cnt = est.settle_cnt + 1;
                if est.settle_cnt >= cfg.settle_steps
                    est.Flag = 1;
                end
            else
                est.settle_cnt = 0;
            end
        end
    end
end
