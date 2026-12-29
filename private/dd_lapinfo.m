function [I, W, K, t, ct] = dd_lapinfo(H, Mm)
%DD_LAPINFO Approximate information of a panel mixed logit from task informations. Internal.
%   H is P-by-P-by-n-by-R: for n designs, the multinomial-logit information of
%   all tasks of the design, summed, at R coefficient vectors drawn from the
%   distribution of the coefficients in the population (dd_draws).
%   I is Pt-by-Pt-by-n-by-Mm.lap.nOut, the approximate information of the
%   means and spreads, from one replication of the design.
%
%   A respondent with coefficients b who answers tasks with information Hb
%   tells about b as much as an estimate with covariance inv(Hb) would. In the
%   population that estimate has the covariance inv(Hb) + T, T being the
%   variances of the coefficients, so the respondent contributes
%       means          W = inv(inv(Hb) + T) = Hb - Hb*T^.5*inv(I + T^.5*Hb*T^.5)*T^.5*Hb
%       spreads k, l   2 * c_k*c_l*t_k*t_l * W_kl^2,    t = c*spread = T_kk^.5
%   (c = 1 for normal and, for the underlying normal, lognormal coefficients,
%   1/sqrt(3) for uniform and 1/sqrt(6) for triangular ones). W is averaged
%   over the draws of b. With units = the number of blocks, every respondent
%   answers one block and Hb is taken as the design's information / units.
%
%   Unlike the multinomial logit at the prior means, this takes into account
%   that a respondent's answers are correlated (W never exceeds inv(T)), that
%   choice probabilities differ between respondents, and that the spreads are
%   estimated too. It is a function of sums over tasks, so the search can
%   update it from the rows that change.
%
%   For dd_critgrad (one design): W and K = inv(I + T*Hb), P-by-P-by-R, and
%   t and ct = c*t, Pr-by-nOut.

L = Mm.lap;
[P, ~, n, R] = size(H);
ri = Mm.ridx;
Pr = numel(ri);
nOut = L.nOut;
out = mod(0:R - 1, nOut) + 1;
if mod(R, nOut) ~= 0
    nOut = 1;                      % a subset of the draws (screening of moves): one average
end
t = L.t;
ct = L.c .* t;
T = reshape(t(:, out), Pr, 1, 1, R);
H = H / L.units;
A = zeros(Pr + P, Pr + P, n, R);
A(Pr + 1:end, Pr + 1:end, :, :) = H;
C = H(:, ri, :, :) .* reshape(T, 1, Pr, 1, R);
A(Pr + 1:end, 1:Pr, :, :) = C;
A(1:Pr, 1:Pr, :, :) = C(ri, :, :, :) .* T;
for j = 1:Pr
    A(j, j, :, :) = A(j, j, :, :) + 1;
end
A = reshape(A, Pr + P, Pr + P, n * R);
for j = 1:Pr                       % eliminate the first Pr rows: what remains is W
    q = j + 1:Pr + P;
    v = A(q, j, :);
    A(q, q, :) = A(q, q, :) - pagemtimes(v, 'none', v ./ A(j, j, :), 'transpose');
end
W = A(Pr + 1:end, Pr + 1:end, :);
I = zeros(P + Pr, P + Pr, n * R);
I(1:P, 1:P, :) = W;
CT = reshape(repmat(reshape(ct(:, out), Pr, 1, 1, R), 1, 1, n, 1), Pr, 1, n * R);
I(P + 1:end, P + 1:end, :) = 2 * CT .* pagetranspose(CT) .* W(ri, ri, :).^2;
I = L.units * mean(reshape(I, P + Pr, P + Pr, n, nOut, R / nOut), 5);
if nargout > 2
    K = repmat(eye(P), 1, 1, R);
    for r = 1:R
        TT = zeros(P, 1);
        TT(ri) = t(:, out(r)).^2;
        K(:, :, r) = inv(eye(P) + TT .* H(:, :, 1, r));
    end
end
end
