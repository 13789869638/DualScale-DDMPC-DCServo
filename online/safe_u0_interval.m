function [u_lo, u_hi] = safe_u0_interval(x_t, rci, u_min, u_max)
% SAFE_U0_INTERVAL Fast vectorized analytical compression of all 8-vertex
% Pontryagin-tightened LPV invariance inequalities
%   H*(A^(v)*x_t + B^(v)*u_0 + d^(v)) <= h - |H|*w_bar_expm
% into a single exact scalar interval [u_lo, u_hi] intersected with [u_min, u_max].

    rhs = rci.h_rhs_all - rci.H_A_all * x_t;
    u_lo = u_min;
    u_hi = u_max;

    if any(rci.pos_mask)
        u_hi = min(u_hi, min(rhs(rci.pos_mask) ./ rci.H_B_all(rci.pos_mask)));
    end
    if any(rci.neg_mask)
        u_lo = max(u_lo, max(rhs(rci.neg_mask) ./ rci.H_B_all(rci.neg_mask)));
    end
end
