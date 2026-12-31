function [G, exact] = dd_critgrad(It, Mm, crit, dr)
%DD_CRITGRAD Gradient of the efficiency criterion of one design. Internal.
%   It is P-by-P-by-1-by-R, the information that dd_crit takes (R prior draws,
%   or the draws of the Laplace surrogate). G is P-by-P-by-R: if It changes by
%   dI, the criterion changes by sum(G .* dI, 'all') to first order.
%
%   exact is true when that is also a lower bound on the new value. It is for
%   the D-error and the A-error of models whose information adds up over
%   tasks, averaged over prior draws: det(I)^(-1/P) and trace(inv(I)) are
%   convex functions of I. A move whose bound is not below the present value
%   can then be left out without computing its criterion. For a median over
%   prior draws and for the Laplace surrogate the bound only ranks the moves.
%
%   The C-error and the S-error (crit 'c', 's'; dr = the draws of the model,
%   see dd_crit) are convex too: the C-error is trace(inv(I) * Gw) with Gw
%   positive semidefinite, with the gradient -inv(I) * Gw * inv(I), and the
%   S-error is the largest of such terms, for which the gradient of the term
%   that attains the maximum is a subgradient. So the same bound holds.
%
%   G is empty when a parameter is not identified for some draw.

lap = ~isempty(Mm.lap);
exact = ~lap && ~any(strcmp(Mm.stat, {'median', 'midmean'}));
R0 = size(It, 4);
P0 = size(It, 1);
if lap
    [I, W, K, t, ct] = dd_lapinfo(It, Mm);
else
    I = It;
end
R = size(I, 4);
I = reshape(I, size(I, 1), [], R);
eff = Mm.eff(:);
keep = (1:size(I, 1))';
if ~all(eff) && strcmp(Mm.exMode, 'known')
    keep = find(eff);
    I = I(keep, keep, :);
    eff = true(numel(keep), 1);
end
Pe = Mm.Peff;
fr = zeros(1, R);
Gk = zeros(numel(keep), numel(keep), R);
G = [];
terms = any(strcmp(crit, {'c', 's'}));
if terms
    if nargin < 4, dr = []; end
    [V, wk] = dd_critvec(Mm, crit, dr, [], R);
    V = V(keep, :, :);
    if isempty(V)
        return
    end
end
lds = dd_logdet(I, Mm.xs(keep));
if ~all(isfinite(lds))
    return
end
for r = 1:R
    A = I(:, :, r);
    ld = lds(r);
    d = 1 ./ sqrt(diag(A));
    Om = d .* inv(A .* (d * d')) .* d';
    Om = (Om + Om') / 2;
    if strcmp(crit, 'd')
        if ~all(eff)
            An = A(~eff, ~eff);
            ldn = dd_logdet(An, Mm.xs(keep(~eff)));
            if ~isfinite(ldn)
                return
            end
            ld = ld - ldn;
            dn = 1 ./ sqrt(diag(An));
            Om(~eff, ~eff) = Om(~eff, ~eff) - dn .* inv(An .* (dn * dn')) .* dn';
        end
        fr(r) = exp(-ld / Pe);
        Gk(:, :, r) = -(fr(r) / Pe) * Om;
    elseif terms
        v = V(:, :, min(r, end));
        Ov = Om * v;
        tv = sum(v .* Ov, 1)';
        if strcmp(crit, 'c')
            fr(r) = wk' * tv;
            Gk(:, :, r) = -(Ov .* wk') * Ov';
        else
            [fr(r), top] = max(tv);
            Gk(:, :, r) = -Ov(:, top) * Ov(:, top)';
        end
    else
        fr(r) = trace(Om(eff, eff)) / Pe;
        Gk(:, :, r) = -(Om(:, eff) * Om(eff, :)) / Pe;
    end
end
if strcmp(Mm.stat, 'median') && R > 1
    % the draws around the median decide
    [~, ord] = sort(fr);
    u = false(1, R);
    u(ord(max(1, ceil(0.35 * R)):min(R, ceil(0.65 * R)))) = true;
    wt = u / nnz(u);
elseif strcmp(Mm.stat, 'midmean')
    [~, ord] = sort(fr);
    mid = ord(floor(R / 4) + 1:ceil(3 * R / 4));
    wt = zeros(1, R);
    wt(mid) = exp(mean(log(fr(mid)))) ./ (numel(mid) * fr(mid));
else
    wt = ones(1, R) / R;
end
Gk = Gk .* reshape(wt, 1, 1, R);
if ~lap
    G = zeros(P0, P0, R0);
    G(keep, keep, :) = Gk;
    return
end
% ---- chain rule through dd_lapinfo: W = K'*Hb*... , dW = K'*dHb*K, K = inv(I + T*Hb)
L = Mm.lap;
P = P0;
ri = Mm.ridx;
Pr = numel(ri);
Gf = zeros(P + Pr, P + Pr, R);
Gf(keep, keep, :) = Gk;
out = mod(0:R0 - 1, R) + 1;
G = zeros(P, P, R0);
nIn = R0 / R;
for r = 1:R0
    g = Gf(:, :, out(r));
    Q = g(1:P, 1:P);
    ctr = ct(:, out(r)) * ct(:, out(r))';
    Q(ri, ri) = Q(ri, ri) + 4 * ctr .* W(ri, ri, r) .* g(P + 1:end, P + 1:end);
    G(:, :, r) = K(:, :, r) * Q * K(:, :, r)' / nIn;       % the units cancel: I = units * mean, Hb = It / units
end
end
