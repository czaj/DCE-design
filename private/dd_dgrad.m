function G = dd_dgrad(It, K, fr)
%DD_DGRAD Gradient of the D-error of one design, for the inner loop of the search. Internal.
%   It is Pt-by-Pt-by-1-by-R and K the constants of the model from dd_fastplan
%   with K.grad true (D-error averaged over prior draws, every parameter in
%   the criterion or the others known, no Laplace surrogate). G is what
%   dd_critgrad(It, Mm, 'd') returns, bit for bit: the same scaled inverse of
%   every draw, computed for all draws at once (pageinv returns the same
%   numbers as inv, page by page). G is empty when a parameter is not
%   identified for some draw.
%
%   G = DD_DGRAD(It, K, fr) takes the D-error of every draw from fr, the second
%   output of dd_dfast(It, K) for the same It, and does not compute it again.

P = K.P;
R = size(It, 4);
I = reshape(It, P, P, R);
if ~isempty(K.keep)
    I = I(K.keep, K.keep, :);
end
p = K.main.p;
A = reshape(I, p * p, R);
if nargin < 3
    ld = dd_ldfast(A, K.main);
    if ~all(isfinite(ld))
        G = [];
        return
    end
    fr = exp(-ld / K.Pe);
elseif ~all(isfinite(fr))
    G = [];
    return
end
d = reshape(1 ./ sqrt(A(K.main.dj, :)), p, 1, R);
dt = reshape(d, 1, p, R);
if R == 1
    Om = d .* inv(I .* (d .* dt)) .* dt;
else
    Om = d .* pageinv(I .* (d .* dt)) .* dt;
end
Om = (Om + permute(Om, [2 1 3])) / 2;
Gk = (-(reshape(fr, 1, 1, R) / K.Pe)) .* Om;
if R > 1
    Gk = Gk .* (1 / R);
end
if isempty(K.keep)
    G = Gk;
else
    G = zeros(P, P, R);
    G(K.keep, K.keep, :) = Gk;
end
end
