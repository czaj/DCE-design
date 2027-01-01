function [th, V, ok, info] = dd_mxlfit(Mm, K, Y, th0)
%DD_MXLFIT Maximum simulated likelihood estimates of a mixed logit. Internal.
%   [th, V, ok, info] = DD_MXLFIT(Mm, K, Y, th0) maximises the simulated
%   log-likelihood dd_mxlloglik(Mm, K, Y, th) from the starting values th0.
%   th  Pt-by-1 estimates (means, then spreads; a spread can come out with
%       either sign: the model depends on its absolute value only, the
%       simulated likelihood nearly so, because the draws are not symmetric);
%   V   their covariance: the inverse of the observed Hessian of minus the
%       log-likelihood at th itself, from central differences of the
%       analytic gradient (the Hessian is computed again at the last point
%       when the last Newton steps used the one of an earlier point);
%   ok  true only if a maximum was found: the Newton step computed with that
%       Hessian is negligible (its decrement below 1e-8 and every element
%       below 1e-6 of the parameter), the Hessian is positive definite and
%       well conditioned, and the variances are finite and positive;
%   info.reason  '' or why not: 'start' (no finite likelihood at th0),
%       'iterations', 'linesearch' (no step improves the likelihood),
%       'hessian' (singular, or not positive definite with no way out: the
%       choices do not identify the parameters), 'diverged' (estimates beyond
%       any plausible value);
%   info.loglik, .iterations, .evaluations, .ess (see dd_mxlloglik).
%
%   Method: BFGS with a backtracking line search, started from the outer
%   product of the scores, then Newton steps with the observed Hessian. Where
%   BFGS stops at a saddle (a spread near zero is a stationary point of the
%   likelihood), the search goes on along the direction of negative
%   curvature. No toolbox is needed. The parameters are scaled by the size of
%   their regressors (Mm.xs), so that attributes in very different units do
%   not decide the conditioning. In rppanel, respondents of a block who made
%   the same choices with the same draws are counted once, with their number
%   as weight.

sc = 1 ./ Mm.xs(:);
Pt = Mm.Pt;
z0 = th0(:) ./ sc;
z = z0;
th = nan(Pt, 1);
V = nan(Pt);
ok = false;
info = struct('reason', '', 'loglik', NaN, 'iterations', 0, 'evaluations', 0, 'ess', NaN);
nEval = 0;
W = [];
if strcmp(K.type, 'rppanel')
    [K, Y, W] = distinctSequences(K, Y);
end
[f, g, Bh] = objective(z);
if ~isfinite(f) || any(~isfinite(g))
    info.reason = 'start';
    info.evaluations = nEval;
    return
end
H = [];
for attempt = 1:4
    bfgs();
    status = newton();
    if ~strcmp(status, 'saddle') || attempt == 4 || ~leaveSaddle()
        break
    end
    [f, g, Bh] = objective(z);
end
info.evaluations = nEval;
info.loglik = -f;
if ~strcmp(status, 'ok')
    info.reason = strrep(status, 'saddle', 'hessian');
    return
end
Vz = inv(H);
if any(abs(z) > 1e3 * (1 + abs(z0)))
    info.reason = 'diverged';
    return
end
if any(~isfinite(Vz(:))) || any(diag(Vz) <= 0)
    info.reason = 'hessian';
    return
end
ok = true;
th = z .* sc;
V = Vz .* (sc * sc');
[~, ~, ~, info.ess] = dd_mxlloglik(Mm, K, Y, th, W);

    function [f, g, Bh] = objective(z)
        % minus the log-likelihood in the scaled parameters
        nEval = nEval + 1;
        if nargout > 2
            [l, gl, Bl] = dd_mxlloglik(Mm, K, Y, z .* sc, W);
            Bh = Bl .* (sc * sc');
        else
            [l, gl] = dd_mxlloglik(Mm, K, Y, z .* sc, W);
        end
        f = -l;
        g = -gl .* sc;
    end

    function bfgs()
        Hi = startMetric(Bh);
        for it = 1:200
            d = -Hi * g;
            slope = g' * d;
            if ~(slope < 0)                      % rounding spoiled the metric: start again from steepest descent
                Hi = eye(Pt) / max(norm(g), 1);
                d = -Hi * g;
                slope = g' * d;
            end
            if -slope < 1e-7
                return
            end
            t = min(1, 5 / max(abs(d)));         % no step moves utility by more than about 5 at the largest level
            accepted = false;
            for h = 1:30
                zn = z + t * d;
                [fn, gn] = objective(zn);
                if isfinite(fn) && all(isfinite(gn)) && fn <= f + 1e-4 * t * slope
                    accepted = true;
                    break
                end
                t = t / 2;
            end
            info.iterations = info.iterations + 1;
            if ~accepted
                return                           % the Newton stage decides whether this is a maximum
            end
            s = zn - z;
            yv = gn - g;
            z = zn;
            f = fn;
            g = gn;
            sy = s' * yv;
            if sy > 1e-10 * norm(s) * norm(yv)
                rho = 1 / sy;
                A = eye(Pt) - rho * (s * yv');
                Hi = A * Hi * A' + rho * (s * s');
            end
        end
    end

    function status = newton()
        % Newton steps with the observed Hessian until the step is negligible
        status = 'iterations';
        H = [];
        zH = z;
        se = inf(Pt, 1);
        it = 0;
        while it < 20                            % at most 20 Newton steps
            % the Hessian is computed again when the estimate has left the point where it was taken
            if isempty(H) || any(abs(z - zH) > 0.02 * se)
                H = hessian(z);
                zH = z;
                if any(~isfinite(H(:)))
                    status = 'hessian';
                    return
                end
                [~, notPD] = chol(H);
                if notPD > 0
                    status = 'saddle';
                    return
                end
                if rcond(H) < 1e-12
                    status = 'hessian';
                    return
                end
                se = sqrt(diag(inv(H)));
            end
            step = -(H \ g);
            dec = -g' * step;
            if dec < 1e-8 && all(abs(step) <= 1e-6 * (1 + abs(z)))
                if isequal(zH, z)
                    status = 'ok';
                    return
                end
                % The step is negligible, but this Hessian is that of an earlier point (at most 0.02 standard
                % errors away). The covariance of the estimates is the inverse of the Hessian at the estimates
                % themselves: take it there, check it, and test the step once more.
                H = [];
                continue
            end
            it = it + 1;
            t = 1;
            accepted = false;
            for h = 1:25
                zn = z + t * step;
                [fn, gn] = objective(zn);
                if isfinite(fn) && all(isfinite(gn)) && fn <= f + 1e-12 * (1 + abs(f))
                    accepted = true;
                    break
                end
                t = t / 2;
            end
            if ~accepted
                status = 'linesearch';
                return
            end
            z = zn;
            f = fn;
            g = gn;
        end
    end

    function moved = leaveSaddle()
        % A step along the direction in which the likelihood curves upwards, to whichever side is better
        moved = false;
        [Q, D] = eig(H);
        [lam, i] = min(diag(D));
        if ~(lam < 0)
            return
        end
        v = Q(:, i);
        best = f;
        for t = [1 0.3 0.1 0.03 0.01]
            for sgn = [1 -1]
                zn = z + sgn * t * v;
                fn = objective(zn);
                if isfinite(fn) && fn < best - 1e-10 * (1 + abs(f))
                    best = fn;
                    zb = zn;
                    moved = true;
                end
            end
            if moved
                z = zb;
                return
            end
        end
    end

    function H = hessian(z)
        % central differences of the analytic gradient; the parameters are of order one after scaling
        H = zeros(Pt);
        for i = 1:Pt
            e = zeros(Pt, 1);
            e(i) = 1e-4 * max(1, abs(z(i)));
            [~, gp] = objective(z + e);
            [~, gm] = objective(z - e);
            H(:, i) = (gp - gm) / (2 * e(i));
        end
        H = (H + H') / 2;
    end
end

function Hi = startMetric(Bh)
% Inverse of the outer product of the scores, which is close to the Hessian
% when the model is the one that generated the data; with a ridge where it is
% singular (a spread at zero has a zero score).
Pt = size(Bh, 1);
Hi = eye(Pt);
if all(isfinite(Bh(:)))
    dg = diag(Bh);
    Bh = Bh + 1e-6 * diag(max(dg, max(dg) * 1e-8 + realmin));
    if rcond(Bh) > 1e-12
        Hi = inv(Bh);
    end
end
end

function [K, Y, W] = distinctSequences(K, Y)
% The distinct choice sequences of every block and set of draws, and how many
% respondents made each: the likelihood needs every one of them only once.
W = cell(size(Y));
for b = 1:numel(K.blk)
    nS = K.blk(b).sets;
    yb = cell(1, nS);
    wb = cell(1, nS);
    mem = cell(1, nS);
    n0 = 0;
    for k = 1:nS
        [u, ~, ic] = unique(Y{b}(:, K.blk(b).members{k})', 'rows');
        yb{k} = u';
        wb{k} = accumarray(ic, 1)';
        mem{k} = n0 + (1:size(u, 1));
        n0 = n0 + size(u, 1);
    end
    Y{b} = [yb{:}];
    W{b} = [wb{:}];
    K.blk(b).members = mem;
end
end
