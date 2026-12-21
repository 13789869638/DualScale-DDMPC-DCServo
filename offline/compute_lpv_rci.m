function rci = compute_lpv_rci(cfg)
% COMPUTE_LPV_RCI Offline synthesis of the exact maximal polyhedral robust
% control invariant (RCI) set for the 8-vertex LPV servomotor enclosure
% with additive ZOH approximation error bound cfg.w_err.
%
% Implements exact Pontryagin-tightened backward robust controllability:
%   X_f^{j+1} = X_f^j \cap Pre_rob(X_f^j \ominus W_err),  X_f^0 = X_phys,
% followed by exhaustive vertex-level invariance verification and offline
% precomputation of multi-vertex linear operators for fast online QP assembly.

    t_start = tic;
    H_c = cfg.Hx_phys;
    h_c = cfg.hx_phys;

    max_iter   = 20;
    vol_hist   = zeros(max_iter + 1, 1);
    facet_hist = zeros(max_iter + 1, 1);

    [~, vol_0] = poly_volume_vertices(H_c, h_c, cfg.lp_opts);
    vol_hist(1)   = vol_0;
    facet_hist(1) = size(H_c, 1);

    fprintf('  [LPV-RCI] Iter  0 (Physical Box X) : facets = %2d, vol = %8.4f\n', ...
            facet_hist(1), vol_hist(1));

    converged_iter = max_iter;
    for j = 1:max_iter
        [H_pre, h_pre] = lpv_robust_pre(H_c, h_c, cfg.vertices, ...
            cfg.Hx_phys, cfg.hx_phys, cfg.u_tilde_min, cfg.u_tilde_max, ...
            cfg.w_err, cfg.lp_opts);

        if is_poly_subset(H_c, h_c, H_pre, h_pre, 1e-5, cfg.lp_opts)
            converged_iter = j;
            vol_hist(j+1)   = vol_hist(j);
            facet_hist(j+1) = facet_hist(j);
            fprintf('  [LPV-RCI] Iter %2d (Fixed Point!)   : facets = %2d, vol = %8.4f\n', ...
                    j, facet_hist(j+1), vol_hist(j+1));
            break;
        end

        [H_new, h_new] = prune_poly_dual([H_c; H_pre], [h_c; h_pre], cfg.lp_opts);
        [~, vol_new]   = poly_volume_vertices(H_new, h_new, cfg.lp_opts);
        vol_hist(j+1)   = vol_new;
        facet_hist(j+1) = size(H_new, 1);

        fprintf('  [LPV-RCI] Iter %2d (Contracted RCI) : facets = %2d, vol = %8.4f\n', ...
                j, facet_hist(j+1), vol_hist(j+1));
        H_c = H_new;
        h_c = h_new;
    end

    elapsed_sec = toc(t_start);

    % Precompute Pontryagin-tightened RHS and stacked 8-vertex matrices
    % for fast vectorized online safe-interval & all-horizon QP construction
    m_f   = size(H_c, 1);
    h_shr = h_c - abs(H_c) * cfg.w_err;
    nv    = length(cfg.vertices);

    H_A_all   = zeros(nv * m_f, 3);
    H_B_all   = zeros(nv * m_f, 1);
    h_rhs_all = zeros(nv * m_f, 1);
    for v = 1:nv
        rows = (v-1)*m_f + (1:m_f);
        H_A_all(rows, :) = H_c * cfg.vertices{v}.A;
        H_B_all(rows)    = H_c * cfg.vertices{v}.B;
        h_rhs_all(rows)  = h_shr - H_c * cfg.vertices{v}.d;
    end

    rci.H          = H_c;
    rci.h          = h_c;
    rci.h_shr      = h_shr;
    rci.H_A_all    = H_A_all;
    rci.H_B_all    = H_B_all;
    rci.h_rhs_all  = h_rhs_all;
    rci.pos_mask   = (H_B_all >  1e-10);
    rci.neg_mask   = (H_B_all < -1e-10);

    % Exhaustive vertex-level exact invariance check across all 8 vertices + w_err
    [V_rci, vol_rci] = poly_volume_vertices(H_c, h_c, cfg.lp_opts);
    n_verts = size(V_rci, 1);
    max_gap = -inf;
    all_invariant = true;
    for k = 1:n_verts
        [u_lo, u_hi] = safe_u0_interval(V_rci(k, :)', rci, cfg.u_tilde_min, cfg.u_tilde_max);
        gap = u_lo - u_hi;
        if gap > max_gap
            max_gap = gap;
        end
        if gap > 1e-4
            all_invariant = false;
        end
    end

    rci.V              = V_rci;
    rci.volume         = vol_rci;
    rci.n_facets       = m_f;
    rci.n_vertices     = n_verts;
    rci.converged_iter = converged_iter;
    rci.vol_hist       = vol_hist(1 : converged_iter + 1);
    rci.facet_hist     = facet_hist(1 : converged_iter + 1);
    rci.offline_time_s = elapsed_sec;
    rci.all_invariant  = all_invariant;
    rci.max_u_gap      = max_gap;
    rci.contains_x0    = all(H_c * cfg.x0_tilde <= h_c + 1e-6);
    rci.contains_xe0   = all(H_c * cfg.x_e0 <= h_c + 1e-6);
    rci.contains_xedr  = all(H_c * [cfg.theta_ref; 0; cfg.TL_drift_s1 / cfg.K_t] <= h_c + 1e-6);

    fprintf('  --> Exact LPV+w_err RCI verified at all %d vertices: %s (max gap = %.2e, offline time = %.2f s)\n', ...
            n_verts, string(all_invariant), max_gap, elapsed_sec);
end

function [H_pre, h_pre] = lpv_robust_pre(H_cur, h_cur, vertices, Hx, hx, umin, umax, w_err, lp_opts)
    nv    = length(vertices);
    m     = size(H_cur, 1);
    h_shr = h_cur - abs(H_cur) * w_err;

    Hs = zeros(nv * m, 3);
    Gu = zeros(nv * m, 1);
    hr = zeros(nv * m, 1);

    for v = 1:nv
        rows = (v-1)*m + (1:m);
        Hs(rows, :) = H_cur * vertices{v}.A;
        Gu(rows)    = H_cur * vertices{v}.B;
        hr(rows)    = h_shr - H_cur * vertices{v}.d;
    end

    tol  = 1e-10;
    pos  = find(Gu >  tol);
    neg  = find(Gu < -tol);
    zero = find(abs(Gu) <= tol);

    H_fm = Hx;
    h_fm = hx;

    if ~isempty(zero)
        H_fm = [H_fm; Hs(zero, :)];
        h_fm = [h_fm; hr(zero)];
    end
    if ~isempty(pos)
        H_fm = [H_fm; Hs(pos, :)];
        h_fm = [h_fm; hr(pos) - Gu(pos) * umin];
    end
    if ~isempty(neg)
        H_fm = [H_fm; Hs(neg, :)];
        h_fm = [h_fm; hr(neg) - Gu(neg) * umax];
    end
    if ~isempty(pos) && ~isempty(neg)
        np = length(pos);
        nn = length(neg);
        ap = 1.0 ./ Gu(pos);
        aq = 1.0 ./ abs(Gu(neg));
        Hp = Hs(pos, :) .* ap;
        hp = hr(pos)    .* ap;
        Hq = Hs(neg, :) .* aq;
        hq = hr(neg)    .* aq;

        H_pair = zeros(np * nn, 3);
        h_pair = zeros(np * nn, 1);
        for i = 1:np
            r_idx = (i-1)*nn + (1:nn);
            H_pair(r_idx, :) = Hq + Hp(i, :);
            h_pair(r_idx)    = hq + hp(i);
        end
        H_fm = [H_fm; H_pair];
        h_fm = [h_fm; h_pair];
    end

    [H_pre, h_pre] = prune_poly_dual(H_fm, h_fm, lp_opts);
end
