function [f, fr] = dd_dfast(It, K)
%DD_DFAST D-error from information matrices, for the inner loop of the search. Internal.
%   It is Pt-by-Pt-by-n-by-R (n candidate designs, R prior draws) and K the
%   constants of the model from dd_fastplan (C.fast.crit{m}). f (n-by-1) and
%   fr (n-by-R) are what dd_crit(It, Mm, 'd') returns, bit for bit, for a model
%   without the Laplace surrogate: the same elimination (dd_ldfast), the same
%   treatment of parameters left out of the criterion, the same summary over
%   prior draws. Other criteria and the surrogate go through dd_crit.

n = size(It, 3);
R = size(It, 4);
A = reshape(It, K.P * K.P, n * R);
if ~isempty(K.keepRows)
    A = A(K.keepRows, :);
end
ld = dd_ldfast(A, K.main);
if ~isempty(K.nuis)
    nuisance = dd_ldfast(A(K.nuisRows, :), K.nuis);
    valid = isfinite(ld) & isfinite(nuisance);
    ld(valid) = ld(valid) - nuisance(valid);
    ld(~valid) = -Inf;
end
fr = exp(-reshape(ld, n, R) / K.Pe);
if K.stat == 0
    if R == 1
        f = fr;
    else
        f = mean(fr, 2);
    end
elseif K.stat == 1
    f = median(fr, 2);
else                                    % geometric mean of the middle half
    lf = sort(log(fr), 2);
    f = exp(mean(lf(:, floor(R / 4) + 1:ceil(3 * R / 4)), 2));
end
end
