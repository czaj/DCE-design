function [ll, g, Bh, ess] = dd_mxlloglik(Mm, K, Y, th, W)
%DD_MXLLOGLIK Simulated log-likelihood of a mixed logit and its gradient. Internal.
%   [ll, g, Bh, ess] = DD_MXLLOGLIK(Mm, K, Y, th)
%   Mm  the model; K from dd_mxlsetup (regressors, draws, sets of draws).
%   Y   the choices. rp: J-by-S counts of the choices of every task.
%       rppanel: cell, Y{b} is T-by-n, the alternative chosen in every task
%       of block b (rows) by each of its respondents (columns).
%   th  Pt-by-1 parameters as in Mm.thNames: means, then spreads (for a
%       lognormal coefficient those of the underlying normal).
%   ll  simulated log-likelihood; g its gradient (Pt-by-1, analytic);
%   Bh  sum over the independent observations (choices in rp, respondents in
%       rppanel) of the outer products of their scores;
%   ess (rppanel) mean over respondents of the effective number of draws
%       behind the probability of their choice sequence, (sum w)^2 / sum w^2:
%       few effective draws mean a poorly simulated likelihood.
%   DD_MXLLOGLIK(Mm, K, Y, th, W) (rppanel) counts column i of Y{b} W{b}(i)
%   times (respondents with the same choices).
%
%   The coefficients come from dd_betas, as in the information matrices
%   (dd_rowinfo, dd_panelinfo), with the draws fixed in K:
%     rp       ll = sum_s sum_j count_js log( mean_r p_js(beta_r) )
%     rppanel  ll = sum_n log( mean_r prod_t p_t,y_nt(beta_r) )

P = Mm.P;
Pt = Mm.Pt;
ridx = Mm.ridx;
mu = th(1:P);
sg = th(P + 1:Pt);
ess = NaN;
[Beta, dmu, dsig] = dd_betas(Mm, mu, sg, reshape(K.eta, Mm.Pr, size(K.eta,2) * size(K.eta,3)));      % all draws at once
Dm = [dmu; dsig]';                                  % d coefficient / d parameter, draws-by-Pt
if strcmp(K.type, 'rp')
    [J, ~, S] = size(K.X);
    R = size(Beta, 2);
    Pbar = zeros(J, S);
    dP = zeros(J, Pt, S);
    chunk = max(1, floor(4e6 / (R * max(J, Pt))));  % tasks at a time, to bound memory
    for c0 = 1:chunk:S
        ss = c0:min(S, c0 + chunk - 1);
        ns = numel(ss);
        Xc = K.X(:, :, ss);
        V = reshape(Beta' * reshape(permute(Xc, [3 1 2]), ns * J, P)', R * ns, J);
        V = V - max(V, [], 2);
        p = exp(V);
        p = permute(reshape(p ./ sum(p, 2), R, ns, J), [3 1 2]);           % J-by-R-by-tasks
        xbar = pagemtimes(p, 'transpose', Xc, 'none');                      % expected regressors, R-by-P-by-tasks
        % d Pbar_j / d theta = mean_r p_jr (x_j - xbar_r) d beta_r / d theta
        dP(:, :, ss) = ([Xc, Xc(:, ridx, :)] .* pagemtimes(p, Dm) - pagemtimes(p, [xbar, xbar(:, ridx, :)] .* Dm)) / R;
        Pbar(:, ss) = reshape(mean(p, 2), J, ns);
    end
    Pbar = max(Pbar, realmin);
    ll = sum(Y(:) .* log(Pbar(:)));
    if nargout > 1
        Z = reshape(permute(dP ./ reshape(Pbar, J, 1, S), [2 1 3]), Pt, J * S);     % score of one choice of j in task s
        g = Z * Y(:);
        Bh = (Z .* Y(:)') * Z';
    end
    return
end

R = size(K.eta, 2);
ll = 0;
g = zeros(Pt, 1);
Bh = zeros(Pt);
essSum = 0;
wSum = 0;
for b = 1:numel(K.blk)
    G = K.blk(b);
    J = G.J;
    T = G.T;
    rr = 1:R * G.sets;
    % Choice probabilities at every draw, laid out with the alternatives side
    % by side: (draw, task)-by-J, so that the operations run along long columns.
    V = reshape(Beta(:, rr)' * G.X2', [], J);
    V = V - max(V, [], 2);
    p = exp(V);
    s = sum(p, 2);
    lp = reshape(V - log(s), [], T * J);
    Bs = reshape(p ./ s, [], T * J) * G.X2;             % expected regressors, summed over the tasks
    M = [Dm(rr, :), Dm(rr, 1:P) .* Bs, Dm(rr, P + 1:Pt) .* Bs(:, ridx)];
    y = Y{b};
    wb = ones(1, size(y, 2));
    if nargin > 4 && ~isempty(W)
        wb = W{b}(:)';
    end
    wSum = wSum + sum(wb);
    for k = 1:G.sets
        rk = (k - 1) * R + (1:R);
        lpk = lp(rk, :);
        Mk = M(rk, :);
        mem = G.members{k};
        chunk = max(1, floor(4e6 / R));                 % respondents at a time, to bound memory
        for c0 = 1:chunk:numel(mem)
            ii = mem(c0:min(end, c0 + chunk - 1));
            n = numel(ii);
            w = wb(ii);
            Yt = sparse(reshape((1:T)' + (y(:, ii) - 1) * T, [], 1), repelem((1:n)', T), 1, T * J, n);
            LP = lpk * Yt;                              % log-probability of each sequence at each draw, R-by-n
            mx = max(LP, [], 1);
            Wd = exp(LP - mx);
            sw = sum(Wd, 1);
            ll = ll + sum(w .* (mx + log(sw / R)));
            if nargout > 1
                A = full(G.X2' * Yt)';                  % chosen regressors, summed over the tasks
                Wd = Wd ./ sw;                          % weights of the draws given the sequence
                WM = Wd' * Mk;
                Sc = [A, A(:, ridx)] .* WM(:, 1:Pt) - WM(:, Pt + 1:2 * Pt);
                g = g + Sc' * w';
                Bh = Bh + Sc' * (w' .* Sc);
                if nargout > 3
                    essSum = essSum + sum(w ./ sum(Wd.^2, 1));
                end
            end
        end
    end
end
if nargout > 3
    ess = essSum / wSum;
end
end
