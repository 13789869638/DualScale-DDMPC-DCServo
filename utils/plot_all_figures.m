function plot_all_figures(cfg, rci, ellip, s1, s2, out_dir)
% PLOT_ALL_FIGURES Generate publication-ready figures (Figs. 2-5) with
% large readable fonts, explicit (a)-(c) subfigure labels, zero duplicate
% top titles, dual y-axes for heterogeneous physical units, zoomed insets,
% and complete parameter tracking curves (including estimated T_L).

    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    set(0, 'DefaultAxesFontName', 'Times New Roman');
    set(0, 'DefaultTextFontName', 'Times New Roman');
    set(0, 'DefaultAxesFontSize', 11);

    % Colorblind-safe Okabe-Ito-inspired palette
    c_red    = [0.84, 0.15, 0.16];  % Proposed DD-MPC
    c_blue   = [0.00, 0.45, 0.70];  % Offset-Free DOB-MPC / primary blue
    c_green  = [0.00, 0.62, 0.45];  % Static Polyhedral
    c_purple = [0.58, 0.25, 0.68];  % Ellipsoidal MPC
    c_dark   = [0.20, 0.20, 0.20];  % Long-Horizon MPC
    c_orange = [0.90, 0.45, 0.00];  % Accent orange

    %% ====================================================================
    %  Figure 2: Offline Exact LPV-RCI Polytope vs. LQR Ellipsoid & Convergence
    %% ====================================================================
    fig2 = figure('Name', 'Fig2_RCI_Polytope', 'Color', 'w', 'Position', [60, 80, 920, 390]);

    ax2a = subplot(1, 2, 1); hold on; grid on; box on;
    K_rci = convhulln(rci.V, {'Qt', 'Qx'});
    h_p = trisurf(K_rci, rci.V(:,1), rci.V(:,2), rci.V(:,3), ...
        'FaceColor', [0.16 0.56 0.84], 'FaceAlpha', 0.24, ...
        'EdgeColor', [0.08 0.35 0.62], 'EdgeAlpha', 0.55);

    [sx, sy, sz] = sphere(28);
    P_inv_half = inv(sqrtm(ellip.P0));
    pts_s = [sx(:)'; sy(:)'; sz(:)'];
    pts_e = cfg.x_e0 + sqrt(ellip.alpha_0) * (P_inv_half * pts_s);
    ex = reshape(pts_e(1,:), size(sx));
    ey = reshape(pts_e(2,:), size(sy));
    ez = reshape(pts_e(3,:), size(sz));
    h_e = surf(ex, ey, ez, 'FaceColor', c_red, 'FaceAlpha', 0.90, 'EdgeColor', 'none');

    h_x0 = plot3(cfg.x0_tilde(1), cfg.x0_tilde(2), cfg.x0_tilde(3), 'kp', ...
                 'MarkerSize', 11, 'MarkerFaceColor', [0.95 0.78 0.10]);
    xlabel('$\theta$ (rad)', 'Interpreter', 'latex', 'FontSize', 12);
    ylabel('$\omega$ (rad/s)', 'Interpreter', 'latex', 'FontSize', 12);
    zlabel('$i_a$ (A)', 'Interpreter', 'latex', 'FontSize', 12);
    title('(a)', 'FontSize', 12, 'FontWeight', 'bold');
    legend([h_p, h_e, h_x0], ...
           {sprintf('Maximal LPV-RCI (Vol = %.2f)', rci.volume), ...
            sprintf('LQR Ellipsoid (Vol = %.2f)', ellip.volume), ...
            'Initial State $\tilde{x}_0$'}, ...
           'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 10);
    view(128, 22);
    zlim([-6.5, 9.5]);
    set(ax2a, 'FontSize', 10.5);

    ax2b = subplot(1, 2, 2); hold on; grid on; box on;
    iters = 0 : rci.converged_iter;
    yyaxis left; hold on;
    plot(iters, rci.vol_hist, '-s', 'LineWidth', 2.0, 'MarkerSize', 6.5, ...
         'Color', c_blue, 'MarkerFaceColor', c_blue);
    ylabel('Polyhedral Volume $\mathrm{Vol}(\mathcal{X}_f^j)$', 'Interpreter', 'latex', 'FontSize', 12);
    ylim([rci.volume * 0.985, max(rci.vol_hist) * 1.015]);
    ax2b.YAxis(1).Color = c_blue;

    yyaxis right; hold on;
    plot(iters, rci.facet_hist, '--o', 'LineWidth', 1.8, 'MarkerSize', 6.5, ...
         'Color', c_orange, 'MarkerFaceColor', c_orange);
    ylabel('Irredundant Facet Count', 'Interpreter', 'latex', 'FontSize', 12);
    ylim([0, max(rci.facet_hist) * 1.22]);
    ax2b.YAxis(2).Color = c_orange;

    xlabel('Backward Reachability Iteration $j$', 'Interpreter', 'latex', 'FontSize', 12);
    title('(b)', 'FontSize', 12, 'FontWeight', 'bold');
    xticks(iters);
    legend({'Volume $\mathrm{Vol}(\mathcal{X}_f^j)$', 'Irredundant Facets'}, ...
           'Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 10.5);
    set(ax2b, 'FontSize', 10.5);

    exportgraphics(fig2, fullfile(out_dir, 'Fig2_RCI_Polytope.png'), 'Resolution', 300);
    exportgraphics(fig2, fullfile(out_dir, 'Fig2_RCI_Polytope.pdf'), 'ContentType', 'image', 'Resolution', 600);

    %% ====================================================================
    %  Figure 3: Scenario 1 Closed-Loop Dynamic Tracking & Hard Constraints
    %% ====================================================================
    fig3 = figure('Name', 'Fig3_ClosedLoop_Tracking', 'Color', 'w', 'Position', [100, 30, 760, 720]);
    t_x = s1.t_x; t_u = s1.t_u; t_dr = cfg.k_drift_s1 * cfg.T_s;

    r_el  = s1.res.ellip_min;
    r_lg  = s1.res.long15;
    r_st  = s1.res.static_rci2;
    r_of  = s1.res.offset_free2;
    r_pr  = s1.res.proposed2;

    ax3a = subplot(3, 1, 1); hold on; grid on; box on;
    plot([t_x(1), t_x(end)], [cfg.theta_ref, cfg.theta_ref], ':k', 'LineWidth', 1.3);
    plot(t_x, r_el.x_tr(1,:), ':',  'Color', c_purple, 'LineWidth', 1.7);
    plot(t_x, r_lg.x_tr(1,:), '--', 'Color', c_dark,   'LineWidth', 1.7);
    plot(t_x, r_st.x_tr(1,:), '-.', 'Color', c_green,  'LineWidth', 1.7);
    plot(t_x, r_of.x_tr(1,:), '--', 'Color', c_blue,   'LineWidth', 1.9);
    plot(t_x, r_pr.x_tr(1,:), '-',  'Color', c_red,    'LineWidth', 2.0);
    plot([t_dr, t_dr], [-0.05, 1.02], ':b', 'LineWidth', 1.3);
    text(0.018, 0.92, '(a)', 'FontWeight', 'bold', 'FontSize', 11.5);
    text(t_dr - 0.015, 0.22, 'Drift $\rightarrow$', 'Interpreter', 'latex', ...
         'Color', [0.1 0.1 0.75], 'FontSize', 10, 'HorizontalAlignment', 'right');
    ylabel('Position $\theta$ (rad)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([-0.05, 1.02]);
    set(ax3a, 'FontSize', 10.5);
    legend({'Reference $\theta_{\mathrm{ref}}$', ...
            sprintf('Ellipsoidal ($N=%d$)', ellip.N_min), ...
            sprintf('Long-Horizon ($N=%d$)', cfg.N_long), ...
            'Static Polyhedral ($N=2$)', ...
            'Offset-Free DOB ($N=2$)', ...
            'Proposed DD-MPC ($N=2$)'}, ...
           'Interpreter', 'latex', 'Location', 'northoutside', 'NumColumns', 3, 'FontSize', 9.5);
    drawnow;

    % Zoomed inset neatly inside lower-right whitespace of ax3a
    pos3a = get(ax3a, 'Position');
    ax3a_in = axes('Position', [pos3a(1) + 0.43*pos3a(3), pos3a(2) + 0.14*pos3a(4), ...
                                0.53*pos3a(3), 0.48*pos3a(4)]);
    hold on; grid on; box on;
    plot([0.44, 1.20], [cfg.theta_ref, cfg.theta_ref], ':k', 'LineWidth', 1.1);
    plot(t_x, r_st.x_tr(1,:), '-.', 'Color', c_green, 'LineWidth', 1.5);
    plot(t_x, r_of.x_tr(1,:), '--', 'Color', c_blue,  'LineWidth', 1.7);
    plot(t_x, r_pr.x_tr(1,:), '-',  'Color', c_red,   'LineWidth', 1.8);
    xlim([0.44, 1.20]); ylim([0.70, 0.82]);
    set(ax3a_in, 'FontSize', 8.5, 'XTick', [0.45, 0.7, 0.95, 1.2], 'YTick', [0.72, 0.76, 0.80]);

    ax3b = subplot(3, 1, 2); hold on; grid on; box on;
    plot([t_x(1), t_x(end)], [cfg.x_tilde_max(3), cfg.x_tilde_max(3)], '--k', 'LineWidth', 1.3);
    plot(t_x, r_el.x_tr(3,:), ':',  'Color', c_purple, 'LineWidth', 1.6);
    plot(t_x, r_lg.x_tr(3,:), '--', 'Color', c_dark,   'LineWidth', 1.6);
    plot(t_x, r_st.x_tr(3,:), '-.', 'Color', c_green,  'LineWidth', 1.6);
    plot(t_x, r_of.x_tr(3,:), '--', 'Color', c_blue,   'LineWidth', 1.8);
    plot(t_x, r_pr.x_tr(3,:), '-',  'Color', c_red,    'LineWidth', 1.9);
    plot([t_dr, t_dr], [-0.5, 7.2], ':b', 'LineWidth', 1.3);
    text(0.018, 6.62, '(b)', 'FontWeight', 'bold', 'FontSize', 11.5);
    text(0.72, cfg.x_tilde_max(3) - 0.70, 'Hard Current Limit $I_{\max} = 6.0$ A', ...
         'Interpreter', 'latex', 'FontSize', 10);
    ylabel('Current $i_a$ (A)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([-0.5, 7.2]);
    set(ax3b, 'FontSize', 10.5);

    ax3c = subplot(3, 1, 3); hold on; grid on; box on;
    plot([t_u(1), t_u(end)], [cfg.u_tilde_max, cfg.u_tilde_max], '--k', 'LineWidth', 1.3);
    plot([t_u(1), t_u(end)], [cfg.u_tilde_min, cfg.u_tilde_min], '--k', 'LineWidth', 1.3);
    stairs(t_u, r_el.u_tr, ':',  'Color', c_purple, 'LineWidth', 1.6);
    stairs(t_u, r_lg.u_tr, '--', 'Color', c_dark,   'LineWidth', 1.6);
    stairs(t_u, r_st.u_tr, '-.', 'Color', c_green,  'LineWidth', 1.6);
    stairs(t_u, r_of.u_tr, '--', 'Color', c_blue,   'LineWidth', 1.8);
    stairs(t_u, r_pr.u_tr, '-',  'Color', c_red,    'LineWidth', 1.8);
    plot([t_dr, t_dr], [-19.5, 19.5], ':b', 'LineWidth', 1.3);
    text(0.018, 12.2, '(c)', 'FontWeight', 'bold', 'FontSize', 11.5);
    text(0.66, cfg.u_tilde_max - 3.6, 'Actuator Limit $U_{\max} = 16.0$ V', ...
         'Interpreter', 'latex', 'FontSize', 10);
    xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylabel('Voltage $u_a$ (V)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([-19.5, 19.5]);
    set(ax3c, 'FontSize', 10.5);

    export_vec(fig3, fullfile(out_dir, 'Fig3_ClosedLoop_Tracking'));

    %% ====================================================================
    %  Figure 4: Event-Triggered Physical Identification & Certified P^t
    %% ====================================================================
    fig4 = figure('Name', 'Fig4_Online_Adaptation', 'Color', 'w', 'Position', [140, 50, 760, 660]);

    Ra_true = cfg.R_a * ones(size(t_x)); Ra_true(cfg.k_drift_s1+1:end) = cfg.Ra_drift_s1;
    TL_true = cfg.T_L0 * ones(size(t_x)); TL_true(cfg.k_drift_s1+1:end) = cfg.TL_drift_s1;
    J_true  = cfg.J_m * ones(size(t_x)); J_true(cfg.k_drift_s1+1:end)  = cfg.J_drift_s1;

    % (a) Dual y-axis: Resistance R_a (left, Ohm) and Load Torque T_L (right, N*m)
    ax4a = subplot(3, 1, 1); hold on; grid on; box on;
    yyaxis left; hold on;
    h_rat = plot(t_x, Ra_true, '--', 'Color', [0.45 0.08 0.08], 'LineWidth', 1.5);
    h_rae = plot(t_x, r_pr.Ra_hist, '-', 'Color', c_red, 'LineWidth', 2.0);
    ylabel('Resistance $R_a$ ($\Omega$)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([1.35, 2.65]);
    ax4a.YAxis(1).Color = c_red;

    yyaxis right; hold on;
    h_tlt = plot(t_x, TL_true, ':', 'Color', [0.05 0.25 0.45], 'LineWidth', 1.6);
    h_tle = plot(t_x, r_pr.TL_hist, '-.', 'Color', c_blue, 'LineWidth', 2.0);
    ylabel('Load Torque $T_L$ (N$\cdot$m)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([0.30, 0.86]);
    ax4a.YAxis(2).Color = c_blue;

    plot([t_dr, t_dr], [0.30, 0.86], ':k', 'LineWidth', 1.2);
    text(0.018, 0.80, '(a)', 'FontWeight', 'bold', 'FontSize', 11.5, 'Color', 'k');
    legend([h_rat, h_rae, h_tlt, h_tle], ...
           {'True $R_a$', 'Estimated $\hat{R}_a$', 'True $T_L$', 'Estimated $\hat{T}_L$'}, ...
           'Interpreter', 'latex', 'Location', 'southeast', 'NumColumns', 2, 'FontSize', 9.5);
    set(ax4a, 'FontSize', 10.5);

    % (b) Filtered Residual and Active Flag (non-overlapping legend)
    ax4b = subplot(3, 1, 2); hold on; grid on; box on;
    yyaxis left; hold on;
    h_res = plot(t_u, max(r_pr.res_hist, 1e-5), '-', 'Color', c_blue, 'LineWidth', 1.8);
    h_thr = plot([t_u(1), t_u(end)], [cfg.delta_trig, cfg.delta_trig], '--', 'Color', c_red, 'LineWidth', 1.4);
    set(ax4b, 'YScale', 'log');
    ylabel('Filtered Residual $\bar{r}_k$', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([1e-5, 2.5]);
    yticks([1e-4, 1e-2, 1e0]);
    ax4b.YAxis(1).Color = c_blue;

    yyaxis right; hold on;
    h_act = stairs(t_u, double(r_pr.did_update), '-', 'Color', c_green, 'LineWidth', 1.8);
    ylabel('Active ($1-\mathrm{Flag}$)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([-0.15, 1.45]); yticks([0, 1]);
    ax4b.YAxis(2).Color = c_green;

    text(0.018, 1.30, '(b)', 'FontWeight', 'bold', 'FontSize', 11.5, 'Color', 'k');
    legend([h_res, h_thr, h_act], ...
           {'Filtered Residual $\bar{r}_k$', 'Threshold $\delta_{\mathrm{trig}}$', 'Slow-Scale Active'}, ...
           'Interpreter', 'latex', 'Location', 'northeast', 'Orientation', 'horizontal', 'FontSize', 9.2);
    set(ax4b, 'FontSize', 10.5);

    % (c) Minimum eigenvalue of P_ell and Inertia estimate
    ax4c = subplot(3, 1, 3); hold on; grid on; box on;
    yyaxis left; hold on;
    h_lm = plot(t_x, r_pr.lmin_hist, '-', 'Color', c_blue, 'LineWidth', 2.0);
    ylabel('$\lambda_{\min}(P_\ell)$', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([0.92, 1.12]);
    ax4c.YAxis(1).Color = c_blue;

    yyaxis right; hold on;
    h_jt = plot(t_x, J_true * 1e3, '--k', 'LineWidth', 1.4);
    h_je = plot(t_x, r_pr.J_hist * 1e3, '-.', 'Color', c_purple, 'LineWidth', 1.9);
    ylabel('Inertia $J_m$ ($10^{-3}\;\mathrm{kg\cdot m^2}$)', 'Interpreter', 'latex', 'FontSize', 11);
    ylim([10.0, 17.2]);
    ax4c.YAxis(2).Color = c_purple;

    text(0.018, 16.2, '(c)', 'FontWeight', 'bold', 'FontSize', 11.5, 'Color', 'k');
    xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 11.5);
    legend([h_lm, h_jt, h_je], ...
           {'$\lambda_{\min}(P_\ell)$', 'True $J_m$', 'Estimated $\hat{J}_m$'}, ...
           'Interpreter', 'latex', 'Location', 'southeast', 'Orientation', 'horizontal', 'FontSize', 9.5);
    set(ax4c, 'FontSize', 10.5);

    export_vec(fig4, fullfile(out_dir, 'Fig4_Online_Adaptation'));

    %% ====================================================================
    %  Figure 5: Scenario 2 Noisy Compound Stress Test (Trial 1 Representative)
    %% ====================================================================
    fig5 = figure('Name', 'Fig5_Noisy_StressTest', 'Color', 'w', 'Position', [180, 40, 760, 700]);
    t_x2  = s2.t_x; t_u2 = s2.t_u;
    r2_lg = s2.rep_traj.long15;
    r2_st = s2.rep_traj.static_rci2;
    r2_of = s2.rep_traj.offset_free2;
    r2_pr = s2.rep_traj.proposed2;

    % (a) BOTH Load Torque (True & Estimated) and Resistance (True & Estimated)
    ax5a = subplot(3, 1, 1); hold on; grid on; box on;
    yyaxis left; hold on;
    h5_tlt = plot(t_u2, s2.TL_prof, '-', 'Color', c_blue, 'LineWidth', 1.8);
    h5_tle = plot(t_x2, r2_pr.TL_hist, '-.', 'Color', [0.05 0.25 0.50], 'LineWidth', 1.6);
    ylabel('Load $T_L$ (N$\cdot$m)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([0.18, 0.90]);
    ax5a.YAxis(1).Color = c_blue;

    yyaxis right; hold on;
    h5_rat = plot(t_u2, s2.Ra_prof, '--', 'Color', c_red, 'LineWidth', 1.7);
    h5_rae = plot(t_x2, r2_pr.Ra_hist, ':', 'Color', c_orange, 'LineWidth', 2.0);
    ylabel('Resistance $R_a$ ($\Omega$)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([1.40, 2.70]);
    ax5a.YAxis(2).Color = c_red;

    text(0.025, 2.52, '(a)', 'FontWeight', 'bold', 'FontSize', 11.5, 'Color', 'k');
    legend([h5_tlt, h5_tle, h5_rat, h5_rae], ...
           {'True $T_L(t)$', 'Estimated $\hat{T}_L(t)$', 'True $R_a(t)$', 'Estimated $\hat{R}_a(t)$'}, ...
           'Interpreter', 'latex', 'Location', 'northoutside', 'NumColumns', 4, 'FontSize', 9.2);
    set(ax5a, 'FontSize', 10.5);

    % (b) True Position Tracking
    ax5b = subplot(3, 1, 2); hold on; grid on; box on;
    plot([t_x2(1), t_x2(end)], [cfg.theta_ref, cfg.theta_ref], ':k', 'LineWidth', 1.3);
    plot(t_x2, r2_lg.x_tr(1,:), '--', 'Color', c_dark,  'LineWidth', 1.6);
    plot(t_x2, r2_st.x_tr(1,:), '-.', 'Color', c_green, 'LineWidth', 1.6);
    plot(t_x2, r2_of.x_tr(1,:), '--', 'Color', c_blue,  'LineWidth', 1.8);
    plot(t_x2, r2_pr.x_tr(1,:), '-',  'Color', c_red,   'LineWidth', 2.0);
    text(0.025, 0.91, '(b)', 'FontWeight', 'bold', 'FontSize', 11.5);
    ylabel('True Position $\theta$ (rad)', 'Interpreter', 'latex', 'FontSize', 11.5);
    legend({'Reference $\theta_{\mathrm{ref}}$', 'Long-Horizon ($N=15$)', ...
            'Static Polyhedral ($N=2$)', 'Offset-Free DOB ($N=2$)', ...
            'Proposed DD-MPC ($N=2$)'}, ...
           'Interpreter', 'latex', 'Location', 'southeast', 'NumColumns', 2, 'FontSize', 9.0);
    ylim([-0.05, 1.02]);
    set(ax5b, 'FontSize', 10.5);

    % (c) True Current
    ax5c = subplot(3, 1, 3); hold on; grid on; box on;
    plot([t_x2(1), t_x2(end)], [cfg.x_tilde_max(3), cfg.x_tilde_max(3)], '--k', 'LineWidth', 1.3);
    plot(t_x2, r2_lg.x_tr(3,:), '--', 'Color', c_dark,  'LineWidth', 1.6);
    plot(t_x2, r2_st.x_tr(3,:), '-.', 'Color', c_green, 'LineWidth', 1.6);
    plot(t_x2, r2_of.x_tr(3,:), '--', 'Color', c_blue,  'LineWidth', 1.8);
    plot(t_x2, r2_pr.x_tr(3,:), '-',  'Color', c_red,   'LineWidth', 1.9);
    text(0.025, 6.62, '(c)', 'FontWeight', 'bold', 'FontSize', 11.5);
    text(1.05, cfg.x_tilde_max(3) - 0.70, 'Hard Current Limit $I_{\max} = 6.0$ A', ...
         'Interpreter', 'latex', 'FontSize', 10);
    xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylabel('True Current $i_a$ (A)', 'Interpreter', 'latex', 'FontSize', 11.5);
    ylim([-0.5, 7.2]);
    set(ax5c, 'FontSize', 10.5);

    export_vec(fig5, fullfile(out_dir, 'Fig5_Noisy_StressTest'));
end

function export_vec(fig_h, base_path)
    exportgraphics(fig_h, [base_path, '.png'], 'Resolution', 300);
    exportgraphics(fig_h, [base_path, '.pdf'], 'ContentType', 'vector');
end
