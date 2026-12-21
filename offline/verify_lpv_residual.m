function ver = verify_lpv_residual(cfg)
% VERIFY_LPV_RESIDUAL Numerically verify over a dense 7x7x5 grid inside
% Theta_phys that the componentwise ZOH approximation error bound
% cfg.w_err strictly overbounds the worst-case one-step deviation of
% (A(theta), B(theta), d(theta)) from the 8-vertex convex hull over X x U.

    V_mat = zeros(15, 8);
    for v = 1:8
        Av = cfg.vertices{v}.A;
        Bv = cfg.vertices{v}.B;
        dv = cfg.vertices{v}.d;
        V_mat(:, v) = [Av(:); Bv(:); dv(:)];
    end

    Ra_grid = linspace(cfg.Ra_bounds(1), cfg.Ra_bounds(2), 7);
    J_grid  = linspace(cfg.J_bounds(1),  cfg.J_bounds(2),  7);
    TL_grid = linspace(cfg.TL_bounds(1), cfg.TL_bounds(2), 5);

    c_lp = [zeros(8, 1); 1.0];
    A_ub = [ V_mat, -ones(15, 1);
            -V_mat, -ones(15, 1)];
    A_eq = [ones(1, 8), 0.0];
    b_eq = 1.0;
    lb   = zeros(9, 1);

    max_state_gap = zeros(3, 1);
    max_mat_gap   = 0.0;

    for r_i = 1:length(Ra_grid)
        for j_i = 1:length(J_grid)
            [Av, Bv, Ev] = disc_servo_model(J_grid(j_i), cfg.B_m, cfg.K_t, cfg.K_b, ...
                                            Ra_grid(r_i), cfg.L_a, cfg.T_s);
            for t_i = 1:length(TL_grid)
                dv  = Ev * TL_grid(t_i);
                tgt = [Av(:); Bv(:); dv(:)];
                b_ub = [tgt; -tgt];
                [sol, fval, ef] = linprog(c_lp, A_ub, b_ub, A_eq, b_eq, lb, [], cfg.lp_opts);
                if ef ~= 1
                    error('verify_lpv_residual:LPFail', 'Convex hull check LP failed.');
                end
                if fval > max_mat_gap
                    max_mat_gap = fval;
                end
                mu = sol(1:8);
                approx = V_mat * mu;
                dA = Av - reshape(approx(1:9), 3, 3);
                dB = Bv - approx(10:12);
                dd = dv - approx(13:15);

                for row = 1:3
                    a_row = dA(row, :)';
                    vp = sum(max(a_row .* cfg.x_tilde_max, a_row .* cfg.x_tilde_min)) ...
                         + max(dB(row) * cfg.u_tilde_max, dB(row) * cfg.u_tilde_min) + dd(row);
                    vn = sum(min(a_row .* cfg.x_tilde_max, a_row .* cfg.x_tilde_min)) ...
                         + min(dB(row) * cfg.u_tilde_max, dB(row) * cfg.u_tilde_min) + dd(row);
                    max_state_gap(row) = max([max_state_gap(row), abs(vp), abs(vn)]);
                end
            end
        end
    end

    ver.max_mat_gap   = max_mat_gap;
    ver.max_state_gap = max_state_gap;
    ver.bound_valid   = all(max_state_gap <= cfg.w_err);
    ver.safety_margin = (cfg.w_err ./ max_state_gap - 1.0) * 100.0;

    fprintf('  [ZOH-Verify] Worst-case hull residual over XxU: [%.2e, %.4f, %.4f]\n', ...
            max_state_gap(1), max_state_gap(2), max_state_gap(3));
    fprintf('  [ZOH-Verify] Enforced bound w_bar_expm        : [%.2e, %.4f, %.4f] (Valid: %s, min margin = +%.1f%%)\n', ...
            cfg.w_err(1), cfg.w_err(2), cfg.w_err(3), string(ver.bound_valid), min(ver.safety_margin));
end
