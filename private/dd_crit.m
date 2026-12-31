function [f, fr] = dd_crit(It, Mm, crit, d, rsub)
%DD_CRIT Efficiency criterion from information matrices. Internal.
%   It is Pt-by-Pt-by-n-by-R (n candidate designs, R prior draws).
%   f is n-by-1: the mean over draws (or median, or the geometric mean of the middle half; Mm.stat) of the D-error (crit 'd'), A-error
%   ('a'), C-error ('c') or S-error ('s'); fr is n-by-R with the value for each draw. A draw for which the
%   parameters are not identified gives Inf.
%
%   D-error = det(Omega)^(1/P), Omega = inv(I), for one respondent who answers
%   every choice task. Parameters with Mm.eff false are left out: as nuisance
%   parameters (Omega is the block of the full inverse) or as known constants
%   (their rows and columns are dropped from I).
%
%   C-error = sum of the variances of the willingness-to-pay ratios of Mm.wtp
%   (delta method, with their weights); S-error = the largest number of
%   replications of the design that a parameter of the criterion with a
%   non-zero prior needs for a t-ratio of 1.96. Both depend on the values of
%   the parameters, so DD_CRIT(It, Mm, crit, d, rsub) takes the draws d of the
%   model (dd_draws) and, when It holds only some of them, their numbers rsub.
%   See dd_critvec. NaN when there is no term (no ratio; no non-zero prior).

if ~isempty(Mm.lap)
    It = dd_lapinfo(It, Mm);        % surrogate of a panel model: It is the sum of multinomial-logit informations
end
sz = size(It);
n = size(It, 3);
R = size(It, 4);
eff = Mm.eff;
allIn = all(eff);
xs = Mm.xs;         % size of the regressors: keeps the test for a singular matrix independent of the units of the attributes
known = ~allIn && strcmp(Mm.exMode, 'known');
if known
    It = It(eff, eff, :, :);
    xs = xs(eff);
    allIn = true;
end
Pe = Mm.Peff;
switch crit
    case 'd'
        ld = reshape(dd_logdet(It, xs), n, R);
        if ~allIn
            nuisance = reshape(dd_logdet(It(~eff, ~eff, :, :), xs(~eff)), n, R);
            valid = isfinite(ld) & isfinite(nuisance);
            ld(valid) = ld(valid) - nuisance(valid);
            ld(~valid) = -Inf;
        end
        fr = exp(-ld / Pe);
    case 'a'
        ld = reshape(dd_logdet(It, xs), n, R);
        fr = inf(n, R);
        ok = isfinite(ld);
        if any(ok(:))
            A = reshape(It, size(It, 1), size(It, 2), n * R);
            Om = pageinv(A(:, :, ok(:)));
            if allIn
                e = true(size(It, 1), 1);
            else
                e = eff;
            end
            tr = zeros(1, 1, size(Om, 3));
            for i = find(e)'
                tr = tr + Om(i, i, :);
            end
            fr(ok) = tr(:) / Pe;
        end
    case {'c', 's'}
        if nargin < 4, d = []; end
        if nargin < 5, rsub = []; end
        [V, wk] = dd_critvec(Mm, crit, d, rsub, R);
        if known
            V = V(eff, :, :);           % a known parameter has no variance
        end
        K = size(V, 2);
        if K == 0
            fr = nan(n, R);
        else
            ld = reshape(dd_logdet(It, xs), n, R);
            fr = inf(n, R);
            ok = isfinite(ld);
            if any(ok(:))
                % in the units of the regressors: the inverse then does not suffer from attributes in very different units
                p = size(It, 1);
                xs = reshape(xs, p, 1);
                Om = pageinv(reshape(It(:, :, ok(:)), p, p, []) ./ (xs * xs'));
                V = V ./ xs;
                if size(V, 3) > 1
                    pg = repelem(1:R, n);       % the prior draw of every page
                    V = V(:, :, pg(ok(:)));
                end
                t = reshape(sum(V .* pagemtimes(Om, V), 1), K, []);
                if strcmp(crit, 'c')
                    fr(ok) = wk' * t;
                else
                    fr(ok) = max(t, [], 1);
                end
            end
        end
end
if strcmp(Mm.stat, 'median')
    f = median(fr, 2);
elseif strcmp(Mm.stat, 'midmean')          % smooth stand-in for the median in the search: geometric mean of the middle half
    lf = sort(log(fr), 2);
    f = exp(mean(lf(:, floor(R / 4) + 1:ceil(3 * R / 4)), 2));
else
    f = mean(fr, 2);
end
if numel(sz) < 3
    f = f(1);
end
end
