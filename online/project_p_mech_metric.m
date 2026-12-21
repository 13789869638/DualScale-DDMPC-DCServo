function p_proj = project_p_mech_metric(p_raw, P_m_cov, J_bounds, TL_bounds)
% PROJECT_P_MECH_METRIC Exact analytical weighted-metric projection
%   p_proj = argmin_{p in P_mech} (p - p_raw)' * P_m_cov^{-1} * (p - p_raw)
% onto the compact convex trapezoid
%   P_mech = { [p1; p2] | 1/J_max <= p1 <= 1/J_min, TL_min*p1 <= p2 <= TL_max*p1 }.
%
% Guarantees exact non-expansiveness in the RLS Lyapunov metric P_m_cov^{-1}
% with closed-form O(1) execution over the 4 vertices and 4 edges of P_mech.

    p1_lo = 1.0 / J_bounds(2);
    p1_hi = 1.0 / J_bounds(1);
    tl_lo = TL_bounds(1);
    tl_hi = TL_bounds(2);

    % Fast return if already inside the convex trapezoid P_mech
    if (p_raw(1) >= p1_lo) && (p_raw(1) <= p1_hi) && ...
       (p_raw(2) >= tl_lo * p_raw(1)) && (p_raw(2) <= tl_hi * p_raw(1))
        p_proj = p_raw;
        return;
    end

    % Exact 2x2 symmetric inverse metric matrix M = P_m_cov^{-1}
    P_sym = 0.5 * (P_m_cov + P_m_cov');
    det_P = P_sym(1,1) * P_sym(2,2) - P_sym(1,2)^2;
    M     = [P_sym(2,2), -P_sym(1,2); -P_sym(1,2), P_sym(1,1)] / max(det_P, 1e-15);

    % Four vertices of P_mech ordered counter-clockwise
    verts = [p1_lo, tl_lo * p1_lo;
             p1_hi, tl_lo * p1_hi;
             p1_hi, tl_hi * p1_hi;
             p1_lo, tl_hi * p1_lo];

    best_p   = verts(1, :)';
    diff0    = best_p - p_raw;
    best_val = diff0' * M * diff0;

    for idx = 2:4
        v   = verts(idx, :)';
        dv  = v - p_raw;
        val = dv' * M * dv;
        if val < best_val
            best_val = val;
            best_p   = v;
        end
    end

    % Evaluate exact M-orthogonal projection onto each of the 4 edges
    edges = [1, 2; 2, 3; 3, 4; 4, 1];
    for e = 1:4
        a = verts(edges(e, 1), :)';
        b = verts(edges(e, 2), :)';
        d = b - a;
        denom = d' * M * d;
        if denom > 1e-14
            t_star = -((a - p_raw)' * M * d) / denom;
            t_star = min(max(t_star, 0.0), 1.0);
            cand   = a + t_star * d;
            dc     = cand - p_raw;
            val    = dc' * M * dc;
            if val < best_val
                best_val = val;
                best_p   = cand;
            end
        end
    end

    p_proj = best_p;
end
