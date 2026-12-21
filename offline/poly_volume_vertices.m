function [V, vol] = poly_volume_vertices(H, h, lp_opts)
% POLY_VOLUME_VERTICES Enumerate extreme vertices and exact volume of a
% bounded 3D convex polytope {x in R^3 | H*x <= h}.
    x_c = [0.45; 0.0; 0.50];
    h_shift = h - H * x_c;
    if min(h_shift) < 1e-4
        A_lp = [H, ones(length(h), 1)];
        [sol, ~, ef] = linprog([0; 0; 0; -1], A_lp, h, [], [], [-inf;-inf;-inf;0], [], lp_opts);
        if ef ~= 1 || sol(4) < 1e-6
            V = zeros(0, 3);
            vol = 0.0;
            return;
        end
        x_c = sol(1:3);
        h_shift = h - H * x_c;
    end

    A_dual = H ./ h_shift;
    K_dual = convhulln(A_dual, {'Qt', 'Qx'});
    n_s = size(K_dual, 1);
    V_raw = zeros(n_s, 3);
    valid = false(n_s, 1);

    for s = 1:n_s
        idx = K_dual(s, :);
        H_sub = H(idx, :);
        h_sub = h_shift(idx);
        if rcond(H_sub) > 1e-9
            v_cand = H_sub \ h_sub;
            if all(H * v_cand <= h_shift + 1e-5)
                V_raw(s, :) = (v_cand + x_c)';
                valid(s) = true;
            end
        end
    end

    V = uniquetol(V_raw(valid, :), 1e-5, 'ByRows', true);
    if size(V, 1) >= 4
        [~, vol] = convhulln(V, {'Qt', 'Qx'});
    else
        vol = 0.0;
    end
end
