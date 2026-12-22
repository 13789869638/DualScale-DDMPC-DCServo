function s1 = run_nominal_drift_benchmark(cfg, rci, ellip)
% RUN_NOMINAL_DRIFT_BENCHMARK Scenario 1: Full comparative & ablation benchmark
% under nominal startup followed by abrupt thermal resistance drift (+45% R_a),
% inertia shift (+30% J_m), and load torque jump (0.40 -> 0.70 N*m) at t=0.45 s.
%
% Compares 8 controllers under IDENTICAL (Q, R), physical limits, and solvers:
%   1) Ellipsoidal MPC (N = 2)             -> Infeasible
%   2) Ellipsoidal MPC (N = N_min = 15)    -> Exact QCQP baseline
%   3) Long-Horizon MPC (N = 15)           -> Static nominal long-horizon QP
%   4) Static Polyhedral MPC (N = 2)       -> Ablation: offline RCI, no online adaptation
%   5) Offset-Free Polyhedral MPC (N = 2)  -> Strong baseline: DOB + target recalculation
%   6) Proposed w/o P^t Update (N = 2)     -> Ablation: fixed P^0 (Hewer disabled)
%   7) Proposed w/o Event Trigger (N = 2)  -> Ablation: continuous RLS + Hewer every step
%   8) Proposed Dual-Scale DD-MPC (N = 2)  -> Full proposed scheme

    [A_dr, B_dr, E_dr] = disc_servo_model(cfg.J_drift_s1, cfg.B_m, cfg.K_t, cfg.K_b, ...
                                          cfg.Ra_drift_s1, cfg.L_a, cfg.T_s);
    d_dr  = E_dr * cfg.TL_drift_s1;
    xe_dr = [cfg.theta_ref; 0.0; cfg.TL_drift_s1 / cfg.K_t];
    ue_dr = cfg.Ra_drift_s1 * (cfg.TL_drift_s1 / cfg.K_t);

    modes = {'ellip_min', 'long15', 'static_rci2', 'offset_free2', ...
             'ablation_fixedP2', 'ablation_notrig2', 'proposed2'};
    res = struct();

    for m_idx = 1:length(modes)
        mode = modes{m_idx};

        % Full untimed warm-up pass for this mode (eliminates MATLAB JIT cold-start)
        simulate_single_s1(mode, cfg, rci, ellip, A_dr, B_dr, d_dr, xe_dr, ue_dr);

        t_all_reps    = [];
        t_adapt_reps  = [];
        t_steady_reps = [];

        for rep = 1:cfg.timing_reps
            out = simulate_single_s1(mode, cfg, rci, ellip, A_dr, B_dr, d_dr, xe_dr, ue_dr);
            t_all_reps = [t_all_reps, out.step_time_ms]; %#ok<AGROW>
            if ismember(mode, {'proposed2', 'ablation_fixedP2', 'ablation_notrig2'})
                t_adapt_reps  = [t_adapt_reps,  out.step_time_ms(out.did_update)]; %#ok<AGROW>
                t_steady_reps = [t_steady_reps, out.step_time_ms(~out.did_update)]; %#ok<AGROW>
            end
        end

        out.mean_ms     = mean(t_all_reps);
        out.median_ms   = median(t_all_reps);
        out.p95_ms      = prctile(t_all_reps, 95);
        out.wcet_ms     = max(t_all_reps);
        out.timeout_pct = 100.0 * mean(t_all_reps > cfg.T_s * 1e3);
        if ismember(mode, {'proposed2', 'ablation_fixedP2', 'ablation_notrig2'})
            if ~isempty(t_steady_reps)
                out.mean_steady_ms = mean(t_steady_reps);
                out.wcet_steady_ms = max(t_steady_reps);
            else
                out.mean_steady_ms = NaN;
                out.wcet_steady_ms = NaN;
            end
            if ~isempty(t_adapt_reps)
                out.mean_adapt_ms  = mean(t_adapt_reps);
                out.wcet_adapt_ms  = max(t_adapt_reps);
            else
                out.mean_adapt_ms  = NaN;
                out.wcet_adapt_ms  = NaN;
            end
            out.n_adapt_steps = sum(out.did_update);
        end
        res.(mode) = out;
    end

    s1.res   = res;
    s1.xe_dr = xe_dr;
    s1.ue_dr = ue_dr;
    s1.t_x   = (0 : cfg.N_sim_s1) * cfg.T_s;
    s1.t_u   = (0 : cfg.N_sim_s1 - 1) * cfg.T_s;
end

function out = simulate_single_s1(mode, cfg, rci, ellip, A_dr, B_dr, d_dr, xe_dr, ue_dr)
    N_sim = cfg.N_sim_s1;
    x_tr  = zeros(3, N_sim + 1);
    x_tr(:, 1) = cfg.x0_tilde;
    u_tr  = zeros(1, N_sim);
    step_time_ms = zeros(1, N_sim);
    feas_hist    = false(1, N_sim);
    slack_hist   = zeros(1, N_sim);
    in_rci_hist  = false(1, N_sim + 1);
    in_rci_hist(1) = all(rci.H * x_tr(:, 1) <= rci.h + 1e-5);

    % Initialize RLS estimator (used by proposed2 and its two ablations)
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

    % Initialize Disturbance Observer for Offset-Free Polyhedral MPC
    dob.delta_hat = zeros(3, 1);
    dob.d_hat     = cfg.d0;
    dob.xe_hat    = cfg.x_e0;
    dob.ue_hat    = cfg.u_e0;

    is_rls_mode = ismember(mode, {'proposed2', 'ablation_fixedP2', 'ablation_notrig2'});

    Ra_hist    = zeros(1, N_sim + 1); Ra_hist(1)   = est.Ra_hat;
    J_hist     = zeros(1, N_sim + 1); J_hist(1)    = est.J_hat;
    TL_hist    = zeros(1, N_sim + 1); TL_hist(1)   = est.TL_hat;
    lmin_hist  = zeros(1, N_sim + 1); lmin_hist(1) = min(eig(est.P_hat));
    res_hist   = zeros(1, N_sim);
    flag_hist  = ones(1, N_sim);
    did_update = false(1, N_sim);

    for k = 1:N_sim
        xt = x_tr(:, k);
        if (k - 1) < cfg.k_drift_s1
            Ap = cfg.A0; Bp = cfg.B0; dp = cfg.d0;
        else
            Ap = A_dr;   Bp = B_dr;   dp = d_dr;
        end

        sl_val = 0.0;
        t0 = tic;
        switch mode
            case 'ellip_min'
                [u_seq, ~, ok] = solve_ellipsoidal_mpc(xt, ellip.N_min, cfg.A0, cfg.B0, cfg.d0, ...
                                                       cfg.Q, cfg.R, ellip.P0, cfg.x_e0, cfg.u_e0, ...
                                                       ellip.alpha_0, cfg);
                uk = u_seq(1);
            case 'long15'
                [u_seq, ~, ok, sl_val] = solve_mpc_qp(xt, cfg.N_long, cfg.A0, cfg.B0, cfg.d0, ...
                                                      cfg.Q, cfg.R, ellip.P0, cfg.x_e0, cfg.u_e0, ...
                                                      rci, false, cfg);
                uk = u_seq(1);
            case 'static_rci2'
                [u_seq, ~, ok, sl_val] = solve_mpc_qp(xt, cfg.N_short, cfg.A0, cfg.B0, cfg.d0, ...
                                                      cfg.Q, cfg.R, ellip.P0, cfg.x_e0, cfg.u_e0, ...
                                                      rci, true, cfg);
                uk = u_seq(1);
            case 'offset_free2'
                [u_seq, ~, ok, sl_val] = solve_mpc_qp(xt, cfg.N_short, cfg.A0, cfg.B0, dob.d_hat, ...
                                                      cfg.Q, cfg.R, ellip.P0, dob.xe_hat, dob.ue_hat, ...
                                                      rci, true, cfg);
                uk = u_seq(1);
            case {'proposed2', 'ablation_fixedP2', 'ablation_notrig2'}
                [u_seq, ~, ok, sl_val] = solve_mpc_qp(xt, cfg.N_short, est.A_hat, est.B_hat, est.d_hat, ...
                                                      cfg.Q, cfg.R, est.P_hat, est.xe_hat, est.ue_hat, ...
                                                      rci, true, cfg);
                uk = u_seq(1);
        end
        t_ctrl = toc(t0);

        u_tr(k) = uk;
        xt_next = Ap * xt + Bp * uk + dp;
        x_tr(:, k + 1)     = xt_next;
        feas_hist(k)       = ok;
        slack_hist(k)      = sl_val;
        in_rci_hist(k + 1) = all(rci.H * xt_next <= rci.h + 1e-5);

        t_adapt = 0.0;
        if is_rls_mode
            t1 = tic;
            est = adaptive_rls_update(est, xt, uk, xt_next, cfg);
            t_adapt = toc(t1);

            Ra_hist(k + 1)   = est.Ra_hat;
            J_hist(k + 1)    = est.J_hat;
            TL_hist(k + 1)   = est.TL_hat;
            lmin_hist(k + 1) = min(eig(est.P_hat));
            res_hist(k)      = est.last_residual;
            flag_hist(k)     = est.Flag;
            did_update(k)    = est.did_update;
        elseif strcmp(mode, 'offset_free2')
            t1 = tic;
            dob = offset_free_dob_update(dob, xt, uk, xt_next, cfg);
            t_adapt = toc(t1);
        end
        step_time_ms(k) = (t_ctrl + t_adapt) * 1e3;
    end

    acc_cost = 0.0;
    itae     = 0.0;
    for k = 1:N_sim
        if (k - 1) < cfg.k_drift_s1
            xe_tr = cfg.x_e0; ue_tr = cfg.u_e0;
        else
            xe_tr = xe_dr;    ue_tr = ue_dr;
        end
        dx = x_tr(:, k) - xe_tr;
        du = u_tr(k) - ue_tr;
        acc_cost = acc_cost + dx' * cfg.Q * dx + cfg.R * (du^2);
        itae     = itae + ((k - 1) * cfg.T_s) * abs(x_tr(1, k) - cfg.theta_ref) * cfg.T_s;
    end

    % Post-drift tracking RMSE (t >= 0.45 s)
    post_err   = x_tr(1, (cfg.k_drift_s1 + 1):end) - cfg.theta_ref;
    rmse_post  = sqrt(mean(post_err.^2));

    viol_x = any(x_tr > cfg.x_tilde_max + 1e-4 | x_tr < cfg.x_tilde_min - 1e-4, 1);
    viol_u = (u_tr > cfg.u_tilde_max + 1e-4) | (u_tr < cfg.u_tilde_min - 1e-4);

    out.x_tr         = x_tr;
    out.u_tr         = u_tr;
    out.acc_cost     = acc_cost;
    out.itae         = itae;
    out.ss_err       = abs(x_tr(1, end) - cfg.theta_ref);
    out.rmse_post    = rmse_post;
    out.max_i        = max(abs(x_tr(3, :)));
    out.max_w        = max(abs(x_tr(2, :)));
    out.max_u        = max(abs(u_tr));
    out.viol_steps   = sum(viol_x(2:end) | viol_u);
    out.slack_steps  = sum(slack_hist > 1e-9);
    out.all_feas     = all(feas_hist);
    out.all_in_rci   = all(in_rci_hist);
    out.step_time_ms = step_time_ms;
    out.Ra_hist      = Ra_hist;
    out.J_hist       = J_hist;
    out.TL_hist      = TL_hist;
    out.lmin_hist    = lmin_hist;
    out.res_hist     = res_hist;
    out.flag_hist    = flag_hist;
    out.did_update   = did_update;
end
