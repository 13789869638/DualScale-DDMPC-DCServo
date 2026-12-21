%% ========================================================================
%  Dual-Scale Data-Driven Predictive Control for Actuator-Saturated
%  Servomotors With Uncertain Parameters
%  One-Click Reproducibility Suite for ASME J-DSMC Resubmission (v2)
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
fprintf('  Dual-Scale DD-MPC for Actuator-Saturated DC Servomotors (J-DSMC v3)\n');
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
fprintf('\n[Phase 2] Running Scenario 1 (Abrupt Parameter Drift & Load Jump)...\n');
s1 = run_nominal_drift_benchmark(cfg, rci, ellip);

%% Step 4: Scenario 2 -- 10-Trial Monte Carlo Compound Stress Test
fprintf('\n[Phase 3] Running Scenario 2 (10-Trial Noisy Compound Stress Test)...\n');
s2 = run_noisy_mc_stress(cfg, rci, ellip);

%% Step 5: Print Manuscript Tables I & II
fprintf('\n=================================================================================================================\n');
fprintf('TABLE I: SCENARIO 1 PERFORMANCE, ABLATION & REAL-TIME EXECUTION (T_s = %.1f ms, %d warm-started runs)\n', ...
        cfg.T_s * 1e3, cfg.timing_reps);
fprintf('-----------------------------------------------------------------------------------------------------------------\n');
fprintf('%-26s | %4s | %5s | %8s | %7s | %7s | %4s | %5s | %6s | %6s | %6s\n', ...
        'Controller', 'Hrz', 'Feas2', 'ACC Cost', 'ITAE', '|e_ss|', 'Viol', 'Slack', 'Mean', 'WCET', 'T-Out');
fprintf('-----------------------------------------------------------------------------------------------------------------\n');
fprintf('%-26s | N=%2d | %-5s | %8s | %7s | %7s | %4s | %5s | %6s | %6s | %6s\n', ...
        'Ellipsoidal MPC (N=2)', 2, 'NO', 'Infeas.', 'N/A', 'N/A', 'N/A', 'N/A', 'N/A', 'N/A', 'N/A');

row_spec = {
    'Ellipsoidal MPC (N_min)',   ellip.N_min, 'NO',  s1.res.ellip_min;
    'Long-Horizon MPC (N=15)',   cfg.N_long,  'N/A', s1.res.long15;
    'Static Polyhedral (N=2)',   cfg.N_short, 'YES', s1.res.static_rci2;
    'Proposed DD-MPC (N=2)',     cfg.N_short, 'YES', s1.res.proposed2;
};
for i = 1:size(row_spec, 1)
    r = row_spec{i, 4};
    fprintf('%-26s | N=%2d | %-5s | %8.2f | %7.5f | %7.5f | %4d | %5d | %6.3f | %6.3f | %5.1f%%\n', ...
            row_spec{i,1}, row_spec{i,2}, row_spec{i,3}, ...
            r.acc_cost, r.itae, r.ss_err, r.viol_steps, r.slack_steps, r.mean_ms, r.wcet_ms, r.timeout_pct);
end
fprintf('-----------------------------------------------------------------------------------------------------------------\n');
rp = s1.res.proposed2;
fprintf('Proposed DD-MPC Breakdown -> Steady steps (Flag=1, %d/%d): Mean = %.3f ms, WCET = %.3f ms | ', ...
        cfg.N_sim_s1 - rp.n_adapt_steps, cfg.N_sim_s1, rp.mean_steady_ms, rp.wcet_steady_ms);
fprintf('Adapt steps (Flag=0, %d/%d): Mean = %.3f ms, WCET = %.3f ms\n', ...
        rp.n_adapt_steps, cfg.N_sim_s1, rp.mean_adapt_ms, rp.wcet_adapt_ms);
fprintf('Identified Final Parameters -> Ra = %.3f Ohm (true %.3f), Jm = %.5f (true %.5f), TL = %.3f N*m (true %.3f)\n', ...
        rp.Ra_hist(end), cfg.Ra_drift_s1, rp.J_hist(end), cfg.J_drift_s1, rp.TL_hist(end), cfg.TL_drift_s1);
fprintf('Strict RCI Invariance Check -> AllFeas = %s, AllInRCI = %s\n', ...
        string(rp.all_feas), string(rp.all_in_rci));
fprintf('=================================================================================================================\n');

fprintf('\n=====================================================================================================\n');
fprintf('TABLE II: SCENARIO 2 MONTE CARLO STRESS TEST (%d runs: Noise + Continuous Drift + Ripple Load)\n', ...
        cfg.n_mc_trials);
fprintf('-----------------------------------------------------------------------------------------------------\n');
fprintf('%-26s | %18s | %19s | %7s | %7s | %9s | %9s\n', ...
        'Controller', 'ACC Cost (Mean+-SD)', 'ITAE (Mean+-SD)', 'max|i|', 'max|u|', 'Viol(A/M)', 'Slk(A/M)');
fprintf('-----------------------------------------------------------------------------------------------------\n');
mc_rows = {
    'Long-Horizon MPC (N=15)', s2.stats.long15;
    'Static Polyhedral (N=2)', s2.stats.static_rci2;
    'Proposed DD-MPC (N=2)',   s2.stats.proposed2;
};
for i = 1:size(mc_rows, 1)
    st = mc_rows{i, 2};
    fprintf('%-26s | %8.2f +- %6.2f | %7.5f +- %7.5f | %6.3fA | %6.2fV | %4.1f / %2d | %4.1f / %2d\n', ...
            mc_rows{i,1}, st.cost_mean, st.cost_std, st.itae_mean, st.itae_std, ...
            st.max_i, st.max_u, st.viol_avg, st.viol_max, st.slack_avg, st.slack_max);
end
fprintf('=====================================================================================================\n');

%% Step 6: Generate Publication-Ready Figures & Save Results
fprintf('\n[Phase 4] Exporting Publication-Ready Figures to %s ...\n', out_dir);
plot_all_figures(cfg, rci, ellip, s1, s2, out_dir);
save(fullfile(out_dir, 'reproducibility_summary.mat'), 'cfg', 'zoh_ver', 'rci', 'ellip', 's1', 's2');
fprintf('All simulations, verifications, and figure exports completed successfully!\n');
