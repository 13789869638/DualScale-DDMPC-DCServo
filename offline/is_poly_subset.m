function flag = is_poly_subset(H1, h1, H2, h2, tol, lp_opts)
% IS_POLY_SUBSET Returns true iff {x | H1*x <= h1} is a subset of {x | H2*x <= h2}.
    flag = true;
    for i = 1:size(H2, 1)
        [~, fval, ef] = linprog(-H2(i, :)', H1, h1, [], [], [], [], lp_opts);
        if ef ~= 1 || (-fval > h2(i) + tol)
            flag = false;
            return;
        end
    end
end
