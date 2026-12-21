function [H_out, h_out] = prune_poly_dual(H, h, lp_opts)
% PRUNE_POLY_DUAL Exact irredundant H-representation of a 3D bounded convex
% polytope {x in R^3 | H*x <= h} using dual-polarity convex hull + LP polish.
    norms = sqrt(sum(H.^2, 2));
    valid = norms > 1e-10;
    H = H(valid, :) ./ norms(valid);
    h = h(valid)    ./ norms(valid);

    x_c = [0.45; 0.0; 0.50];
    h_shift = h - H * x_c;
    if min(h_shift) < 1e-4
        A_lp = [H, ones(length(h), 1)];
        [sol, ~, ef] = linprog([0; 0; 0; -1], A_lp, h, [], [], [-inf;-inf;-inf;0], [], lp_opts);
        if ef ~= 1 || sol(4) < 1e-6
            error('prune_poly_dual:EmptyPolytope', 'Polytope has empty interior.');
        end
        x_c = sol(1:3);
        h_shift = h - H * x_c;
    end

    A_dual = H ./ h_shift;
    K_dual = convhulln(A_dual, {'Qt', 'Qx'});
    idx_keep = unique(K_dual(:));
    H = H(idx_keep, :);
    h = h(idx_keep);

    m = size(H, 1);
    keep = true(m, 1);
    for i = 1:m
        if sum(keep) <= 4
            break;
        end
        mask = keep;
        mask(i) = false;
        A_ub = [H(mask, :); H(i, :)];
        b_ub = [h(mask);    h(i) + 1.0];
        [~, fval, ef] = linprog(-H(i, :)', A_ub, b_ub, [], [], [], [], lp_opts);
        if ef == 1 && (-fval <= h(i) + 1e-7)
            keep(i) = false;
        end
    end

    H_out = H(keep, :);
    h_out = h(keep);
end
