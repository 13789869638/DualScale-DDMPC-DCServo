function ellip = compute_lqr_ellipsoid(cfg)
% COMPUTE_LQR_ELLIPSOID Compute the exact maximal unconstrained-LQR ellipsoidal
% terminal invariant set Omega(P0, alpha_0) and determine the exact minimum
% prediction horizon N_min required for initial feasibility from x0_tilde.

    [P0, K0] = solve_dare_kleinman(cfg.A0, cfg.B0, cfg.Q, cfg.R, cfg.Q, 20);

    Hx_err = [ eye(3); -eye(3); K0; -K0];
    hx_err = [ cfg.x_tilde_max - cfg.x_e0;
              -(cfg.x_tilde_min - cfg.x_e0);
               cfg.u_tilde_max - cfg.u_e0;
              -(cfg.u_tilde_min - cfg.u_e0)];

    P0_inv = inv(P0);
    alphas = zeros(size(Hx_err, 1), 1);
    for i = 1:size(Hx_err, 1)
        a_i = Hx_err(i, :)';
        alphas(i) = (hx_err(i)^2) / (a_i' * P0_inv * a_i);
    end
    alpha_0   = min(alphas);
    vol_ellip = (4.0 / 3.0) * pi * (alpha_0^1.5) / sqrt(det(P0));

    N_min = NaN;
    feas_at_N2 = false;
    for N = 1:25
        [~, ~, is_feas] = solve_ellipsoidal_mpc(cfg.x0_tilde, N, cfg.A0, cfg.B0, cfg.d0, ...
                                                cfg.Q, cfg.R, P0, cfg.x_e0, cfg.u_e0, ...
                                                alpha_0, cfg);
        if N == cfg.N_short
            feas_at_N2 = is_feas;
        end
        if is_feas
            N_min = N;
            break;
        end
    end

    ellip.P0         = P0;
    ellip.K0         = K0;
    ellip.alpha_0    = alpha_0;
    ellip.volume     = vol_ellip;
    ellip.N_min      = N_min;
    ellip.feas_at_N2 = feas_at_N2;

    fprintf('  [LQR-Ellipsoid] alpha_0 = %.4f, vol = %.4f | Feasible(N=2): %s | Exact N_min = %d\n', ...
            alpha_0, vol_ellip, string(feas_at_N2), N_min);
end
