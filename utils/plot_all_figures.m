function plot_all_figures(cfg, rci, ellip, s1, s2, out_dir)
% PLOT_ALL_FIGURES Generate publication-ready figures (Figs. 2-5) and export
% both high-resolution PNG (300 dpi) and crisp PDF into out_dir.

    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    set(0, 'DefaultAxesFontName', 'Times New Roman');
    set(0, 'DefaultTextFontName', 'Times New Roman');

    %% ====================================================================
    %  Figure 2: Offline Exact LPV-RCI Polytope vs. LQR Ellipsoid & Convergence
    %% ====================================================================
    fig2 = figure('Name', 'Fig2_RCI_Polytope', 'Color', 'w', 'Position', [60, 80, 940, 400]);

    subplot(1, 2, 1); hold on; grid on; box on;
    K_rci = convhulln(rci.V, {'Qt', 'Qx'});
    h_p = trisurf(K_rci, rci.V(:,1), rci.V(:,2), rci.V(:,3), ...
        'FaceColor', [0.16 0.56 0.84], 'FaceAlpha', 0.25, ...
        'EdgeColor', [0.08 0.35 0.62], 'EdgeAlpha', 0.55);

    [sx, sy, sz] = sphere(28);
    P_inv_half = inv(sqrtm(ellip.P0));
    pts_s = [sx(:)'; sy(:)'; sz(:)'];
    pts_e = cfg.x_e0 + sqrt(ellip.alpha_0) * (P_inv_half * pts_s);
    ex = reshape(pts_e(1,:), size(sx));
    ey = reshape(pts_e(2,:), size(sy));
    ez = reshape(pts_e(3,:), size(sz));
    h_e = surf(ex, ey, ez, 'FaceColor', [0.88 0.24 0.18], 'FaceAlpha', 0.88, 'EdgeColor', 'none');

    h_x0 = plot3(cfg.x0_tilde(1), cfg.x0_tilde(2), cfg.x0_tilde(3), 'kp', ...
                 'MarkerSize', 10, 'MarkerFaceColor', [0.95 0.78 0.10]);
    xlabel('$\theta$ (rad)', 'Interpreter', 'latex', 'FontSize', 11);
    ylabel('$\omega$ (rad/s)', 'Interpreter', 'latex', 'FontSize', 11);
    zlabel('$i_a$ (A)', 'Interpreter', 'latex', 'FontSize', 11);
    title('(a) 3D LPV-RCI Polytope vs. LQR Ellipsoid', 'FontSize', 11, 'FontWeight', 'bold');
    legend([h_p, h_e, h_x0], ...
           {sprintf('Maximal LPV-RCI (Vol = %.1f)', rci.volume), ...
            sprintf('LQR Ellipsoid (Vol = %.1f)', ellip.volume), ...
            'Initial State $\tilde{x}_0$'}, ...
           'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 8.8);
    view(128, 22);
    zlim([-6.5, 9.2]);

    subplot(1, 2, 2); hold on; grid on; box on;
    iters = 0 : rci.converged_iter;
    yyaxis left; hold on;
    plot(iters, rci.vol_hist, '-s', 'LineWidth', 1.8, 'MarkerSize', 6, ...
         'Color', [0.10 0.45 0.78], 'MarkerFaceColor', [0.10 0.45 0.78]);
    ylabel('Polyhedral Volume $\mathrm{Vol}(\mathcal{X}_f^j)$', 'Interpreter', 'latex', 'FontSize', 11);
    ylim([rci.volume * 0.985, max(rci.vol_hist) * 1.015]);

    yyaxis right; hold on;
    plot(iters, rci.facet_hist, '--o', 'LineWidth', 1.6, 'MarkerSize', 6, ...
         'Color', [0.85 0.33 0.10], 'MarkerFaceColor', [0.85 0.33 0.10]);
    ylabel('Irredundant Facet Count', 'Interpreter', 'latex', 'FontSize', 11);
    ylim([0, max(rci.facet_hist) * 1.22]);

    xlabel('Backward Reachability Iteration $j$', 'Interpreter', 'latex', 'FontSize', 11);
    title('(b) Finite-Step Exact Fixed-Point Convergence', 'FontSize', 11, 'FontWeight', 'bold');
    xticks(iters);
    legend({'Volume $\mathrm{Vol}(\mathcal{X}_f^j)$', 'Irredundant Facets'}, ...
           'Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 9.5);

    exportgraphics(fig2, fullfile(out_dir, 'Fig2_RCI_Polytope.png'), 'Resolution', 300);
    exportgraphics(fig2, fullfile(out_dir, 'Fig2_RCI_Polytope.pdf'), 'ContentType', 'image', 'Resolution', 400);

    %% ====================================================================
    %  Figure 3: Scenario 1 Closed-Loop Dynamic Tracking & Hard Constraints
    %% ====================================================================
    fig3 = figure('Name', 'Fig3_ClosedLoop_Tracking', 'Color', 'w', 'Position', [100, 50, 820, 680]);
    t_x = s1.t_x; t_u = s1.t_u; t_dr = cfg.k_drift_s1 * cfg.T_s;

    r_el = s1.res.ellip_min;
    r_lg = s1.res.long15;
    r_st = s1.res.static_rci2;
    r_pr = s1.res.proposed2;

    subplot(3, 1, 1); hold on; grid on; box on;
    plot([t_x(1), t_x(end)], [cfg.theta_ref, cfg.theta_ref], ':k', 'LineWidth', 1.2);
    plot(t_x, r_el.x_tr(1,:), ':',  'Color', [0.55 0.25 0.70], 'LineWidth', 1.7);
    plot(t_x, r_lg.x_tr(1,:), '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.8);
    plot(t_x, r_st.x_tr(1,:), '-.', 'Color', [0.15 0.60 0.28], 'LineWidth', 1.6);
    plot(t_x, r_pr.x_tr(1,:), '-',  'Color', [0.85 0.16 0.12], 'LineWidth', 1.9);
    plot([t_dr, t_dr], [-0.05, 0.96], ':b', 'LineWidth', 1.2);
    text(t_dr + 0.015, 0.54, '$\leftarrow$ Drift ($R_a+45\%, J_m+30\%, T_L \uparrow$)', ...
         'Interpreter', 'latex', 'Color', [0.1 0.1 0.75], 'FontSize', 9.5);
    ylabel('Position $\theta$ (rad)', 'Interpreter', 'latex', 'FontSize', 11);
    title('Scenario 1: Closed-Loop Servomotor Tracking Under Hard Limits and Drift', ...
          'FontSize', 11, 'FontWeight', 'bold');
    legend({'Reference $\theta_{\mathrm{ref}}$', ...
            sprintf('Ellipsoidal MPC ($N=%d$)', ellip.N_min), ...
            sprintf('Long-Horizon MPC ($N=%d$)', cfg.N_long), ...
            'Static Polyhedral MPC ($N=2$)', ...
            'Proposed DD-MPC ($N=2$)'}, ...
           'Interpreter', 'latex', 'Location', 'southeast', 'NumColumns', 2, 'FontSize', 8.5);
    ylim([-0.05, 0.96]);

    subplot(3, 1, 2); hold on; grid on; box on;
    plot([t_x(1), t_x(end)], [cfg.x_tilde_max(3), cfg.x_tilde_max(3)], '--k', 'LineWidth', 1.2);
    plot(t_x, r_el.x_tr(3,:), ':',  'Color', [0.55 0.25 0.70], 'LineWidth', 1.6);
    plot(t_x, r_lg.x_tr(3,:), '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.7);
    plot(t_x, r_st.x_tr(3,:), '-.', 'Color', [0.15 0.60 0.28], 'LineWidth', 1.6);
    plot(t_x, r_pr.x_tr(3,:), '-',  'Color', [0.85 0.16 0.12], 'LineWidth', 1.9);
    plot([t_dr, t_dr], [-0.5, 6.8], ':b', 'LineWidth', 1.2);
    text(0.70, cfg.x_tilde_max(3) - 0.55, 'Hard Current Limit $I_{\max} = 6.0$ A', ...
         'Interpreter', 'latex', 'FontSize', 9.5);
    ylabel('Current $i_a$ (A)', 'Interpreter', 'latex', 'FontSize', 11);
    ylim([-0.5, 6.8]);

    subplot(3, 1, 3); hold on; grid on; box on;
    plot([t_u(1), t_u(end)], [cfg.u_tilde_max, cfg.u_tilde_max], '--k', 'LineWidth', 1.2);
    plot([t_u(1), t_u(end)], [cfg.u_tilde_min, cfg.u_tilde_min], '--k', 'LineWidth', 1.2);
    stairs(t_u, r_el.u_tr, ':',  'Color', [0.55 0.25 0.70], 'LineWidth', 1.6);
    stairs(t_u, r_lg.u_tr, '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.7);
    stairs(t_u, r_st.u_tr, '-.', 'Color', [0.15 0.60 0.28], 'LineWidth', 1.6);
    stairs(t_u, r_pr.u_tr, '-',  'Color', [0.85 0.16 0.12], 'LineWidth', 1.8);
    plot([t_dr, t_dr], [-19, 19], ':b', 'LineWidth', 1.2);
    text(0.68, cfg.u_tilde_max - 3.2, 'Actuator Saturation Limit $U_{\max} = 16.0$ V', ...
         'Interpreter', 'latex', 'FontSize', 9.5);
    xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 11);
    ylabel('Voltage $u_a$ (V)', 'Interpreter', 'latex', 'FontSize', 11);
    ylim([-19, 19]);

    export_vec(fig3, fullfile(out_dir, 'Fig3_ClosedLoop_Tracking'));

    %% ====================================================================
    %  Figure 4: Event-Triggered Physical Identification & Certified P^t
    %% ====================================================================
    fig4 = figure('Name', 'Fig4_Online_Adaptation', 'Color', 'w', 'Position', [140, 70, 820, 640]);

    Ra_true = cfg.R_a * ones(size(t_x)); Ra_true(cfg.k_drift_s1+1:end) = cfg.Ra_drift_s1;
    TL_true = cfg.T_L0 * ones(size(t_x)); TL_true(cfg.k_drift_s1+1:end) = cfg.TL_drift_s1;
    J_true  = cfg.J_m * ones(size(t_x)); J_true(cfg.k_drift_s1+1:end)  = cfg.J_drift_s1;

    subplot(3, 1, 1); hold on; grid on; box on;
    plot(t_x, Ra_true, '--k', 'LineWidth', 1.3);
    plot(t_x, r_pr.Ra_hist, '-', 'Color', [0.85 0.16 0.12], 'LineWidth', 1.8);
    plot(t_x, TL_true, ':k', 'LineWidth', 1.4);
    plot(t_x, r_pr.TL_hist, '-.', 'Color', [0.10 0.45 0.78], 'LineWidth', 1.8);
    plot([t_dr, t_dr], [0.2, 2.75], ':b', 'LineWidth', 1.2);
    ylabel('Estimates ($\Omega$, N$\cdot$m)', 'Interpreter', 'latex', 'FontSize', 10.5);
    title('Event-Triggered Parameter Identification and Terminal Weight Evolution', ...
          'FontSize', 11, 'FontWeight', 'bold');
    legend({'True $R_a$', 'Estimated $\hat{R}_a$', 'True $T_L$', 'Estimated $\hat{T}_L$'}, ...
           'Interpreter', 'latex', 'Location', 'northwest', 'NumColumns', 2, 'FontSize', 9);
    ylim([0.2, 2.75]);

    subplot(3, 1, 2); hold on; grid on; box on;
    yyaxis left; hold on;
    plot(t_u, max(r_pr.res_hist, 1e-5), '-', 'Color', [0.12 0.45 0.80], 'LineWidth', 1.6);
    plot([t_u(1), t_u(end)], [cfg.delta_trig, cfg.delta_trig], '--r', 'LineWidth', 1.2);
    set(gca, 'YScale', 'log');
    ylabel('Filtered Residual $\bar{r}_k$', 'Interpreter', 'latex', 'FontSize', 10.5);
    ylim([1e-5, 2.0]);
    yticks([1e-4, 1e-2, 1e0]);

    yyaxis right; hold on;
    stairs(t_u, double(r_pr.did_update), '-', 'Color', [0.20 0.62 0.25], 'LineWidth', 1.6);
    ylabel('Active ($1-\mathrm{Flag}$)', 'Interpreter', 'latex', 'FontSize', 10.5);
    ylim([-0.15, 1.30]); yticks([0, 1]);
    legend({'Filtered Residual $\bar{r}_k$', 'Trigger Threshold $\delta_{\mathrm{trig}}$', ...
            'Slow-Scale Active'}, 'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 8.5);

    subplot(3, 1, 3); hold on; grid on; box on;
    yyaxis left; hold on;
    plot(t_x, r_pr.lmin_hist, '-', 'Color', [0.10 0.45 0.78], 'LineWidth', 1.8);
    ylabel('$\lambda_{\min}(P^t)$', 'Interpreter', 'latex', 'FontSize', 11);
    ylim([0.92, 1.12]);

    yyaxis right; hold on;
    plot(t_x, J_true * 1e3, '--k', 'LineWidth', 1.3);
    plot(t_x, r_pr.J_hist * 1e3, '-.', 'Color', [0.55 0.25 0.70], 'LineWidth', 1.7);
    ylabel('Inertia $J_m$ ($10^{-3}\;\mathrm{kg\cdot m^2}$)', 'Interpreter', 'latex', 'FontSize', 10);
    ylim([10.0, 17.0]);

    xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 11);
    legend({'$\lambda_{\min}(P^t)$', 'True $J_m$', 'Estimated $\hat{J}_m$'}, ...
           'Interpreter', 'latex', 'Location', 'southeast', 'Orientation', 'horizontal', 'FontSize', 9);

    export_vec(fig4, fullfile(out_dir, 'Fig4_Online_Adaptation'));

    %% ====================================================================
    %  Figure 5: Scenario 2 Noisy Compound Stress Test (Trial 1 Representative)
    %% ====================================================================
    fig5 = figure('Name', 'Fig5_Noisy_StressTest', 'Color', 'w', 'Position', [180, 60, 820, 620]);
    t_x2 = s2.t_x; t_u2 = s2.t_u;
    r2_lg = s2.rep_traj.long15;
    r2_st = s2.rep_traj.static_rci2;
    r2_pr = s2.rep_traj.proposed2;

    subplot(3, 1, 1); hold on; grid on; box on;
    yyaxis left; hold on;
    plot(t_u2, s2.TL_prof, '-', 'Color', [0.10 0.45 0.78], 'LineWidth', 1.7);
    ylabel('Load $T_L$ (N$\cdot$m)', 'Interpreter', 'latex', 'FontSize', 10.5);
    ylim([0.2, 0.85]);

    yyaxis right; hold on;
    plot(t_u2, s2.Ra_prof, '--', 'Color', [0.85 0.16 0.12], 'LineWidth', 1.6);
    plot(t_x2, r2_pr.Ra_hist, ':', 'Color', [0.85 0.16 0.12], 'LineWidth', 1.6);
    ylabel('Resistance $R_a$ ($\Omega$)', 'Interpreter', 'latex', 'FontSize', 10.5);
    ylim([1.4, 2.65]);
    title('Scenario 2: Compound Stress Test (Sensor Noise, Continuous Thermal Drift, Time-Varying Load)', ...
          'FontSize', 10.5, 'FontWeight', 'bold');
    legend({'True $T_L(t)$', 'True $R_a(t)$', 'Estimated $\hat{R}_a(t)$'}, ...
           'Interpreter', 'latex', 'Location', 'northwest', 'Orientation', 'horizontal', 'FontSize', 9);

    subplot(3, 1, 2); hold on; grid on; box on;
    plot([t_x2(1), t_x2(end)], [cfg.theta_ref, cfg.theta_ref], ':k', 'LineWidth', 1.2);
    plot(t_x2, r2_lg.x_tr(1,:), '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.7);
    plot(t_x2, r2_st.x_tr(1,:), '-.', 'Color', [0.15 0.60 0.28], 'LineWidth', 1.6);
    plot(t_x2, r2_pr.x_tr(1,:), '-',  'Color', [0.85 0.16 0.12], 'LineWidth', 1.9);
    ylabel('True Position $\theta$ (rad)', 'Interpreter', 'latex', 'FontSize', 10.5);
    legend({'Reference $\theta_{\mathrm{ref}}$', 'Long-Horizon ($N=15$)', ...
            'Static Polyhedral ($N=2$)', 'Proposed DD-MPC ($N=2$)'}, ...
           'Interpreter', 'latex', 'Location', 'southeast', 'NumColumns', 2, 'FontSize', 8.5);
    ylim([-0.05, 0.96]);

    subplot(3, 1, 3); hold on; grid on; box on;
    plot([t_x2(1), t_x2(end)], [cfg.x_tilde_max(3), cfg.x_tilde_max(3)], '--k', 'LineWidth', 1.2);
    plot(t_x2, r2_lg.x_tr(3,:), '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.7);
    plot(t_x2, r2_st.x_tr(3,:), '-.', 'Color', [0.15 0.60 0.28], 'LineWidth', 1.6);
    plot(t_x2, r2_pr.x_tr(3,:), '-',  'Color', [0.85 0.16 0.12], 'LineWidth', 1.8);
    xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 11);
    ylabel('True Current $i_a$ (A)', 'Interpreter', 'latex', 'FontSize', 10.5);
    ylim([-0.5, 6.6]);

    export_vec(fig5, fullfile(out_dir, 'Fig5_Noisy_StressTest'));
end

function export_vec(fig_h, base_path)
    exportgraphics(fig_h, [base_path, '.png'], 'Resolution', 300);
    exportgraphics(fig_h, [base_path, '.pdf'], 'ContentType', 'vector');
end
