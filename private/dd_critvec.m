function [A, wk, idx] = dd_critvec(Mm, crit, d, rsub, R)
%DD_CRITVEC Terms of the C-error and of the S-error as linear combinations. Internal.
%   Both criteria are built from terms a_k' * Omega * a_k, Omega being the
%   covariance matrix of the estimates for one replication of the design:
%     'c'  a_k is the gradient of the k-th ratio -b_num / b_cost with respect to
%          the parameters, so the term is its variance by the delta method;
%          the C-error is the sum of the terms with the weights wk.
%     's'  a_k = (1.96 / |theta_k|) * e_k for every parameter of the criterion
%          (means and spreads) with a non-zero prior, so the term is the number
%          of replications that gives it a t-ratio of 1.96; the S-error is the
%          largest term.
%   The vectors depend on the parameter values, i.e. on the prior draw.
%
%   [A, wk, idx] = DD_CRITVEC(Mm, crit, d) returns A, Pt-by-K-by-R0, for all R0
%   prior draws of d (dd_draws: d.Bm and d.Sm, the draws of the means and of
%   the spreads), the weights wk (K-by-1; ones for 's') and idx, the parameter
%   behind every term (the numerator for 'c').
%   DD_CRITVEC(Mm, crit, d, rsub, R) returns the pages that belong to an
%   information array of R pages over the draws rsub ([] = all): one page when
%   the vectors are the same for every draw. For the Laplace surrogate of a
%   panel model the pages are its prior draws; a subset of its draws, which
%   dd_lapinfo averages into one page, gets the average vectors (such subsets
%   only rank moves).
%
%   A lognormal coefficient is sign*exp(m + s*z). Its parameter is m, its
%   value in a ratio the median sign*exp(m) (dd_beta0), and the derivative of
%   that value with respect to m is the value itself.

if nargin < 3 || ~isstruct(d) || ~isfield(d, 'Bm') || isempty(d.Bm)
    dd_err('internal:draws', 'The C-error and the S-error need the prior draws of the model (dd_draws).');
end
if isfield(d, 'cv') && ~isempty(d.cv) && strcmp(d.cv.crit, crit) && size(d.cv.A, 1) == Mm.Pt
    A = d.cv.A;
    wk = d.cv.w;
    idx = d.cv.idx;
else
    [A, wk, idx] = build(Mm, crit, d.Bm, d.Sm);
end
if nargin < 5 || size(A, 3) == 1
    return
end
if isempty(Mm.lap) && ~isempty(rsub)
    A = A(:, :, rsub);
end
if size(A, 3) ~= R
    if ~isempty(Mm.lap) && R == 1
        A = mean(A, 3);
    else
        dd_err('internal:draws', 'The information has %d pages, but the model has %d prior draws.', R, size(A, 3));
    end
end
end

% =============================================================================
function [A, wk, idx] = build(Mm, crit, Bm, Sm)
P = Mm.P;
Pt = Mm.Pt;
R = size(Bm, 2);
if strcmp(crit, 's')
    th = Bm;
    prior = Mm.b0(:);
    if Pt > P
        th = [Bm; Sm];
        prior = [prior; reshape(Mm.s0(Mm.ridx), [], 1)];
    end
    idx = find(Mm.eff(:) & prior ~= 0)';
    K = numel(idx);
    wk = ones(K, 1);
    same = all(th(idx, :) == th(idx, 1), 'all');
    if same, R = 1; end
    A = zeros(Pt, K, R);
    for k = 1:K
        A(idx(k), k, :) = 1.96 ./ abs(th(idx(k), 1:R));
    end
    return
end
W = Mm.wtp;
idx = W.num;
K = numel(idx);
wk = W.w(:);
if W.cost == 0 || K == 0
    A = zeros(Pt, 0, 1);
    return
end
c = W.cost;
use = [idx c];
if all(Bm(use, :) == Bm(use, 1), 'all')
    R = 1;
    Bm = Bm(:, 1);
end
b = dd_beta0(Mm, Bm);
db = ones(P, R);                      % derivative of the value of a coefficient with respect to its parameter
ln = Mm.rdist(:) == 2;
db(ln, :) = b(ln, :);
A = zeros(Pt, K, R);
for k = 1:K
    A(idx(k), k, :) = -db(idx(k), :) ./ b(c, :);
    A(c, k, :) = b(idx(k), :) .* db(c, :) ./ b(c, :).^2;
end
end
