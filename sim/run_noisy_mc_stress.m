function s2 = run_noisy_mc_stress(cfg, rci, ellip)
% RUN_NOISY_MC_STRESS Scenario 2: 50-trial Monte Carlo compound stress test
% under simultaneous Gaussian sensor noise, continuous thermal resistance
% ramp (+45% R_a), step inertia increase (+30% J_m), and sinusoidal + step
% time-varying load torque.

    modes = {'long15', 'static_rci2', 'offset_free2', ...
             'ablation_fixedP2', 'ablation_notrig2', 'proposed2'};
    N_sim = cfg.N_sim_s2;
    n_mc  = cfg.n_mc_trials;

    Ra_prof = zeros(1, N_sim);
    J_prof  = zeros(1, N_sim);
    TL_prof = zeros(1, N_sim);
    for k = 1:N_sim
        frac = min(max(((k - 1) - 30) / 80.0, 0.0), 1.0);
        Ra_prof(k) = cfg.R_a * (1.0 + 0.45 * frac);
        if (k - 1) >= 50
            J_prof(k) = cfg.J_m * 1.30;
            TL_base   = 0.65;
        else
            J_prof(k) = cfg.J_m;
            TL_base   = 0.40;
        end
        TL_prof(k) = TL_base + 0.08 * sin(2 * pi * (k - 1) * cfg.T_s / 0.80);
    end

    stats    = struct();
    rep_traj = struct();

    for m_idx = 1:length(modes)
        mode      = modes{m_idx};
        costs     = zeros(1, n_mc);
        itaes     = zeros(1, n_mc);
        rmses     = zeros(1, n_mc);
        max_i     = zeros(1, n_mc);
        max_u     = zeros(1, n_mc);
        viols     = zeros(1, n_mc);
        slacks    = zeros(1, n_mc);
        mean_ms   = zeros(1, n_mc);
        wcet_ms   = zeros(1, n_mc);
        act_pct   = zeros(1, n_mc);
        ra_rmses  = zeros(1, n_mc);
        tl_rmses  = zeros(1, n_mc);

        for tr = 1:n_mc
            rng(100 + tr, 'twister');
            noise_mat = cfg.noise_std .* randn(3, N_sim + 1);
            out = simulate_single_s2(mode, cfg, rci, ellip, Ra_prof, J_prof, TL_prof, noise_mat);
            costs(tr)    = out.acc_cost;
            itaes(tr)    = out.itae;
            rmses(tr)    = out.rmse_post;
            max_i(tr)    = out.max_i;
            max_u(tr)    = out.max_u;
            viols(tr)    = out.viol_steps;
            slacks(tr)   = out.slack_steps;
            mean_ms(tr)  = mean(out.step_time_ms);
            wcet_ms(tr)  = max(out.step_time_ms);
            act_pct(tr)  = 100.0 * mean(out.did_update);
            ra_rmses(tr) = sqrt(mean((out.Ra_hist(2:end) - Ra_prof).^2));
            tl_rmses(tr) = sqrt(mean((out.TL_hist(2:end) - TL_prof).^2));
            if tr == 1
                rep_traj.(mode) = out;
            end
        end

        st.cost_mean    = mean(costs);    st.cost_std    = std(costs);
        st.itae_mean    = mean(itaes);    st.itae_std    = std(itaes);
        st.rmse_mean    = mean(rmses);    st.rmse_std    = std(rmses);
        st.max_i        = max(max_i);
        st.max_u        = max(max_u);
        st.viol_avg     = mean(viols);    st.viol_max    = max(viols);
        st.slack_avg    = mean(slacks);   st.slack_max   = max(slacks);
        st.mean_ms      = mean(mean_ms);  st.wcet_ms     = max(wcet_ms);
        st.active_pct   = mean(act_pct);
        st.ra_rmse_mean = mean(ra_rmses); st.tl_rmse_mean = mean(tl_rmses);
        stats.(mode)    = st;
    end

    s2.stats    = stats;
    s2.rep_traj = rep_traj;
    s2.Ra_prof  = Ra_prof;
    s2.J_prof   = J_prof;
    s2.TL_prof  = TL_prof;
    s2.t_x      = (0 : N_sim) * cfg.T_s;
    s2.t_u      = (0 : N_sim - 1) * cfg.T_s;
end

function out = simulate_single_s2(mode, cfg, rci, ellip, Ra_prof, J_prof, TL_prof, noise_mat)
    N_sim = cfg.N_sim_s2;
    x_tr  = zeros(3, N_sim + 1);
    x_tr(:, 1)   = cfg.x0_tilde;
    u_tr         = zeros(1, N_sim);
    slack_hist   = zeros(1, N_sim);
    step_time_ms = zeros(1, N_sim);
    did_update   = false(1, N_sim);

    est.Ra_hat         = cfg.R_a;
    est.J_hat          = cfg.J_m;
    est.TL_hat         = cfg.T_L0;
    est.p_mech         = [1.0 / cfg.J_m; cfg.T_L0 / cfg.J_m];
    est.P_rls_e        = cfg.P_rls_e0;
    est.P_rls_m        = cfg.P_rls_m0;
    est.A_hat          = cfg.A0;
    est.B_hat          = cfg.B0;
    est.E_hat          = cfg.E0;
    est.d_hat          = cfg.d0;
    est.P_hat          = ellip.P0;
    est.xe_hat         = cfg.x_e0;
    est.ue_hat         = cfg.u_e0;
    est.Flag           = 1;
    est.r_filt         = 0.0;
    est.settle_cnt     = 0;
    est.last_residual  = 0.0;
    est.did_update     = false;
    est.enable_hewer   = ~strcmp(mode, 'ablation_fixedP2');
    est.enable_trigger = ~strcmp(mode, 'ablation_notrig2');
    if ~est.enable_trigger
        est.Flag = 0;
    end

    dob.delta_hat = zeros(3, 1);
    dob.d_hat     = cfg.d0;
    dob.xe_hat    = cfg.x_e0;
    dob.ue_hat    = cfg.u_e0;

    is_rls_mode = ismember(mode, {'proposed2', 'ablation_fixedP2', 'ablation_notrig2'});

    Ra_hist = zeros(1, N_sim + 1); Ra_hist(1) = est.Ra_hat;
    TL_hist = zeros(1, N_sim + 1); TL_hist(1) = est.TL_hat;
    J_hist  = zeros(1, N_sim + 1); J_hist(1)  = est.J_hat;

    for k = 1:N_sim
        xt = x_tr(:, k);
        xm = xt + noise_mat(:, k);

        [Ap, Bp, Ep] = disc_servo_model(J_prof(k), cfg.B_m, cfg.K_t, cfg.K_b, ...
                                        Ra_prof(k), cfg.L_a, cfg.T_s);
        dp = Ep * TL_prof(k);

        t0 = tic;
        switch mode
            case 'long15'
                [u_seq, ~, ~, sl_val] = solve_mpc_qp(xm, cfg.N_long, cfg.A0, cfg.B0, cfg.d0, ...
                                                     cfg.Q, cfg.R, ellip.P0, cfg.x_e0, cfg.u_e0, ...
                                                     rci, false, cfg);
                uk = u_seq(1);
            case 'static_rci2'
                [u_seq, ~, ~, sl_val] = solve_mpc_qp(xm, cfg.N_short, cfg.A0, cfg.B0, cfg.d0, ...
                                                     cfg.Q, cfg.R, ellip.P0, cfg.x_e0, cfg.u_e0, ...
                                                     rci, true, cfg);
                uk = u_seq(1);
            case 'offset_free2'
                [u_seq, ~, ~, sl_val] = solve_mpc_qp(xm, cfg.N_short, cfg.A0, cfg.B0, dob.d_hat, ...
                                                     cfg.Q, cfg.R, ellip.P0, dob.xe_hat, dob.ue_hat, ...
                                                     rci, true, cfg);
                uk = u_seq(1);
            case {'proposed2', 'ablation_fixedP2', 'ablation_notrig2'}
                [u_seq, ~, ~, sl_val] = solve_mpc_qp(xm, cfg.N_short, est.A_hat, est.B_hat, est.d_hat, ...
                                                     cfg.Q, cfg.R, est.P_hat, est.xe_hat, est.ue_hat, ...
                                                     rci, true, cfg);
                uk = u_seq(1);
        end
        t_ctrl = toc(t0);

        slack_hist(k) = sl_val;
        uk = min(max(uk, cfg.u_tilde_min), cfg.u_tilde_max);
        u_tr(k) = uk;
        xt_next = Ap * xt + Bp * uk + dp;
        x_tr(:, k + 1) = xt_next;

        t_adapt = 0.0;
        if is_rls_mode
            xm_next = xt_next + noise_mat(:, k + 1);
            t1 = tic;
            est = adaptive_rls_update(est, xm, uk, xm_next, cfg);
            t_adapt = toc(t1);
            Ra_hist(k + 1) = est.Ra_hat;
            TL_hist(k + 1) = est.TL_hat;
            J_hist(k + 1)  = est.J_hat;
            did_update(k)  = est.did_update;
        elseif strcmp(mode, 'offset_free2')
            xm_next = xt_next + noise_mat(:, k + 1);
            t1 = tic;
            dob = offset_free_dob_update(dob, xm, uk, xm_next, cfg);
            t_adapt = toc(t1);
            did_update(k) = true;
        end
        step_time_ms(k) = (t_ctrl + t_adapt) * 1e3;
    end

    acc_cost = 0.0;
    itae     = 0.0;
    for k = 1:N_sim
        i_e_tr = TL_prof(k) / cfg.K_t;
        xe_tr  = [cfg.theta_ref; 0.0; i_e_tr];
        ue_tr  = Ra_prof(k) * i_e_tr;
        dx = x_tr(:, k) - xe_tr;
        du = u_tr(k) - ue_tr;
        acc_cost = acc_cost + dx' * cfg.Q * dx + cfg.R * (du^2);
        itae     = itae + ((k - 1) * cfg.T_s) * abs(x_tr(1, k) - cfg.theta_ref) * cfg.T_s;
    end

    % Post-ramp/step tracking RMSE (t >= 0.50 s)
    post_err  = x_tr(1, 51:end) - cfg.theta_ref;
    rmse_post = sqrt(mean(post_err.^2));

    viol_x = any(x_tr > cfg.x_tilde_max + 1e-4 | x_tr < cfg.x_tilde_min - 1e-4, 1);
    viol_u = (u_tr > cfg.u_tilde_max + 1e-4) | (u_tr < cfg.u_tilde_min - 1e-4);

    out.x_tr         = x_tr;
    out.u_tr         = u_tr;
    out.acc_cost     = acc_cost;
    out.itae         = itae;
    out.rmse_post    = rmse_post;
    out.max_i        = max(abs(x_tr(3, :)));
    out.max_u        = max(abs(u_tr));
    out.viol_steps   = sum(viol_x(2:end) | viol_u);
    out.slack_steps  = sum(slack_hist > 1e-9);
    out.step_time_ms = step_time_ms;
    out.did_update   = did_update;
    out.Ra_hist      = Ra_hist;
    out.TL_hist      = TL_hist;
    out.J_hist       = J_hist;
end
