%% ========================================================================
%  Dual-Scale Data-Driven Predictive Control for Actuator-Saturated
%  Servomotors With Uncertain Parameters
%  One-Click Reproducibility Suite for ASME J-DSMC (v4)
% =========================================================================
clear; clc; close all;

root_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(root_dir, 'config'));
addpath(fullfile(root_dir, 'offline'));
addpath(fullfile(root_dir, 'online'));
addpath(fullfile(root_dir, 'sim'));
addpath(fullfile(root_dir, 'utils'));
out_dir = fullfile(root_dir, 'results');

fprintf('========================================================================\n');
fprintf('  Dual-Scale DD-MPC for Actuator-Saturated DC Servomotors (J-DSMC v4)\n');
fprintf('  Full Reproducible Benchmark & Verification Suite (MATLAB %s)\n', version('-release'));
fprintf('========================================================================\n');

%% Step 1: Load Centralized Configuration
cfg = motor_params();

%% Step 2: Offline Verification, Exact LPV+w_err RCI Polytope & LQR Ellipsoid
fprintf('\n[Phase 1] Offline ZOH Residual Verification & Geometric Synthesis...\n');
zoh_ver = verify_lpv_residual(cfg);
rci     = compute_lpv_rci(cfg);
ellip   = compute_lqr_ellipsoid(cfg);
fprintf('  --> Polytope-to-Ellipsoid Volume Enlargement Ratio: %.2fx\n', ...
        rci.volume / ellip.volume);
fprintf('  --> Containment Check: x0 in RCI = %s, x_e0 in RCI = %s, x_e_drift in RCI = %s\n', ...
        string(rci.contains_x0), string(rci.contains_xe0), string(rci.contains_xedr));

%% Step 3: Scenario 1 -- Nominal Startup + Abrupt Drift & Load Jump
fprintf('\n[Phase 2] Running Scenario 1 (Abrupt Parameter Drift, Offset-Free Baseline & Ablations)...\n');
s1 = run_nominal_drift_benchmark(cfg, rci, ellip);

%% Step 3b: Numerical Audit of Theorem 3 Local UUB Constants
fprintf('\n[Phase 2b] Evaluating Theorem 3 Local UUB Constants at Post-Drift Lock-In...\n');
thm3 = verify_theorem3_bounds(cfg, rci, s1);

%% Step 4: Scenario 2 -- 50-Trial Monte Carlo Compound Stress Test
fprintf('\n[Phase 3] Running Scenario 2 (%d-Trial Noisy Compound Stress Test)...\n', cfg.n_mc_trials);
s2 = run_noisy_mc_stress(cfg, rci, ellip);

%% Step 5: Print Manuscript Tables
fprintf('\n==========================================================================================================================\n');
fprintf('TABLE II: SCENARIO 1 PERFORMANCE, OFFSET-FREE BASELINE, ABLATIONS & EXECUTION TIME (T_s = %.1f ms, %d runs)\n', ...
        cfg.T_s * 1e3, cfg.timing_reps);
fprintf('--------------------------------------------------------------------------------------------------------------------------\n');
fprintf('%-28s | %4s | %5s | %8s | %7s | %7s | %7s | %4s | %6s | %6s | %6s\n', ...
        'Controller', 'Hrz', 'Feas2', 'ACC Cost', 'ITAE', '|e_ss|', 'RMSE_pd', 'Viol', 'Mean', 'WCET', 'T-Out');
fprintf('--------------------------------------------------------------------------------------------------------------------------\n');
fprintf('%-28s | N=%2d | %-5s | %8s | %7s | %7s | %7s | %4s | %6s | %6s | %6s\n', ...
        'Ellipsoidal MPC (N=2)', 2, 'NO', 'Infeas.', 'N/A', 'N/A', 'N/A', 'N/A', 'N/A', 'N/A', 'N/A');

row_spec = {
    'Ellipsoidal MPC (N_min)',     ellip.N_min, 'NO',  s1.res.ellip_min;
    'Long-Horizon MPC (N=15)',     cfg.N_long,  'YES', s1.res.long15;
    'Static Polyhedral (N=2)',     cfg.N_short, 'YES', s1.res.static_rci2;
    'Offset-Free DOB-MPC (N=2)',   cfg.N_short, 'YES', s1.res.offset_free2;
    'Ablation: w/o P^t (N=2)',     cfg.N_short, 'YES', s1.res.ablation_fixedP2;
    'Ablation: w/o Trigger (N=2)', cfg.N_short, 'YES', s1.res.ablation_notrig2;
    'Proposed DD-MPC (N=2)',       cfg.N_short, 'YES', s1.res.proposed2;
};
for i = 1:size(row_spec, 1)
    r = row_spec{i, 4};
    fprintf('%-28s | N=%2d | %-5s | %8.2f | %7.5f | %7.5f | %7.5f | %4d | %6.3f | %6.3f | %5.1f%%\n', ...
            row_spec{i,1}, row_spec{i,2}, row_spec{i,3}, ...
            r.acc_cost, r.itae, r.ss_err, r.rmse_post, r.viol_steps, r.mean_ms, r.wcet_ms, r.timeout_pct);
end
fprintf('--------------------------------------------------------------------------------------------------------------------------\n');
rp = s1.res.proposed2;
fprintf('Proposed DD-MPC Timing -> Mean = %.3f ms, Median = %.3f ms, P95 = %.3f ms, WCET = %.3f ms\n', ...
        rp.mean_ms, rp.median_ms, rp.p95_ms, rp.wcet_ms);
fprintf('Proposed DD-MPC Breakdown -> Steady (Flag=1, %d/%d): Mean = %.3f ms, WCET = %.3f ms | ', ...
        cfg.N_sim_s1 - rp.n_adapt_steps, cfg.N_sim_s1, rp.mean_steady_ms, rp.wcet_steady_ms);
fprintf('Adapt (Flag=0, %d/%d): Mean = %.3f ms, WCET = %.3f ms\n', ...
        rp.n_adapt_steps, cfg.N_sim_s1, rp.mean_adapt_ms, rp.wcet_adapt_ms);
fprintf('Identified Final Parameters -> Ra = %.3f Ohm (true %.3f), Jm = %.5f (true %.5f), TL = %.3f N*m (true %.3f)\n', ...
        rp.Ra_hist(end), cfg.Ra_drift_s1, rp.J_hist(end), cfg.J_drift_s1, rp.TL_hist(end), cfg.TL_drift_s1);
fprintf('Ablation w/o Trigger Final -> Ra = %.3f Ohm, Jm = %.5f, TL = %.3f N*m, Active = %d/%d\n', ...
        s1.res.ablation_notrig2.Ra_hist(end), s1.res.ablation_notrig2.J_hist(end), ...
        s1.res.ablation_notrig2.TL_hist(end), s1.res.ablation_notrig2.n_adapt_steps, cfg.N_sim_s1);
fprintf('Strict RCI Invariance Check -> AllFeas = %s, AllInRCI = %s\n', ...
        string(rp.all_feas), string(rp.all_in_rci));
fprintf('==========================================================================================================================\n');

fprintf('\n==========================================================================================================================\n');
fprintf('TABLE III: SCENARIO 2 MONTE CARLO STRESS TEST (%d runs: Noise + Continuous Drift + Ripple Load)\n', ...
        cfg.n_mc_trials);
fprintf('--------------------------------------------------------------------------------------------------------------------------\n');
fprintf('%-28s | %18s | %19s | %17s | %6s | %6s | %6s | %9s\n', ...
        'Controller', 'ACC Cost (Mean+-SD)', 'ITAE (Mean+-SD)', 'RMSE_pd(Mean+-SD)', 'MeanMs', 'ActPct', 'max|i|', 'Viol(A/M)');
fprintf('--------------------------------------------------------------------------------------------------------------------------\n');
mc_rows = {
    'Long-Horizon MPC (N=15)',     s2.stats.long15;
    'Static Polyhedral (N=2)',     s2.stats.static_rci2;
    'Offset-Free DOB-MPC (N=2)',   s2.stats.offset_free2;
    'Ablation: w/o P^t (N=2)',     s2.stats.ablation_fixedP2;
    'Ablation: w/o Trigger (N=2)', s2.stats.ablation_notrig2;
    'Proposed DD-MPC (N=2)',       s2.stats.proposed2;
};
for i = 1:size(mc_rows, 1)
    st = mc_rows{i, 2};
    fprintf('%-28s | %8.2f +- %6.2f | %7.5f +- %7.5f | %7.5f +- %7.5f | %6.3f | %5.1f%% | %6.3f | %4.1f / %2d\n', ...
            mc_rows{i,1}, st.cost_mean, st.cost_std, st.itae_mean, st.itae_std, ...
            st.rmse_mean, st.rmse_std, st.mean_ms, st.active_pct, st.max_i, st.viol_avg, st.viol_max);
end
fprintf('--------------------------------------------------------------------------------------------------------------------------\n');
fprintf('Proposed DD-MPC Param Tracking RMSE (Scenario 2, %d trials): Ra_RMSE = %.4f Ohm, TL_RMSE = %.4f N*m | Slack(A/M) = %.1f/%d\n', ...
        cfg.n_mc_trials, s2.stats.proposed2.ra_rmse_mean, s2.stats.proposed2.tl_rmse_mean, ...
        s2.stats.proposed2.slack_avg, s2.stats.proposed2.slack_max);
fprintf('==========================================================================================================================\n');

%% Step 6: Generate Publication-Ready Figures & Save Results
fprintf('\n[Phase 4] Exporting Publication-Ready Figures to %s ...\n', out_dir);
plot_all_figures(cfg, rci, ellip, s1, s2, out_dir);
save(fullfile(out_dir, 'reproducibility_summary.mat'), 'cfg', 'zoh_ver', 'rci', 'ellip', 's1', 'thm3', 's2');
fprintf('All simulations, verifications, and figure exports completed successfully!\n');
