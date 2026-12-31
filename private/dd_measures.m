function out = dd_measures(C, D, y, o, only)
%DD_MEASURES Full evaluation of a design. Internal.
%   D is S-by-K (level indices), y the block of each row ([] if none).
%   Uses the evaluation draw sets (o.EvalBayesDraws, o.EvalRandomDraws,
%   o.EvalPanelDraws, o.EvalPanelRespondents).
%   out = DD_MEASURES(C, D, y, o, only) evaluates only the models listed in
%   only and returns only out.models (elements of other models are empty):
%   the same computation with the same draws, without the rest. This is what
%   dd_evalnoise repeats with other seeds.

S = size(D, 1);
out = struct();

% ---- per model ----------------------------------------------------------------
Cf = C;
for m = 1:C.M
    Cf.model(m).stat = 'fixed';
end
nIS = o.EvalPanelDraws * strcmp(o.PanelIntegration, 'importance');
DRf = dd_draws(Cf, 1, o.EvalRandomDraws, o.Seed + 1, o.DrawType, o.EvalPanelRespondents, nIS);
% prior draws per model: mixed logit models are costly per draw
nB = repmat(o.EvalBayesDraws, 1, C.M);
for m = 1:C.M
    if strcmp(C.model(m).type, 'rppanel')
        nB(m) = min(nB(m), o.PanelBayesDraws);
    elseif strcmp(C.model(m).type, 'rp')
        nB(m) = min(nB(m), 4 * o.PanelBayesDraws);
    end
end
nSim = o.EvalPanelRespondents;
if any(nB > 1 & strcmp({C.model.type}, 'rppanel'))
    nSim = max(min(nSim, 2000), ceil(nSim / o.PanelBayesDraws));    % for each prior draw
end
DRe = dd_draws(C, nB, o.EvalRandomDraws, o.Seed + 1, o.DrawType, nSim, nIS);
for m = 1:C.M
    DRf(m).fill = true;             % reported values: more draws per choice sequence where the sequences are few
    DRe(m).fill = true;
end
obj = 0;
for m = 1:C.M
    if nargin > 4 && ~any(m == only)
        continue
    end
    Mm = C.model(m);
    r = struct();
    r.name = Mm.name;
    r.type = Mm.type;
    r.parameters = Mm.thNames(:);
    r.prior = [Mm.b0; Mm.s0(Mm.ridx)];
    r.inCriterion = Mm.eff(:);
    % at the prior means
    [If, how, pdg] = dd_designinfo(Cf, m, D, y, DRf(m), o);
    r.panelIntegration = pdg;
    Mf = Cf.model(m);
    r.information = If;
    r.method = how;
    r.DerrorFixed = dd_crit(If, Mf, 'd');
    r.AerrorFixed = dd_crit(If, Mf, 'a');
    est = true(Mm.Pt, 1);
    if strcmp(Mm.exMode, 'known')
        est = Mm.eff;         % the excluded parameters are known: they have no covariance and no standard error
    end
    Ie = If(est, est);
    xs = Mf.xs(est);
    ld = dd_logdet(Ie, xs);
    Om = [];
    if isfinite(ld)
        if rcond(Ie) > eps
            Om = inv(Ie);
        else                  % attributes in very different units: invert in the units of the regressors
            unit = xs * xs';
            Om = inv(Ie ./ unit) ./ unit;
        end
        r.avc = nan(Mm.Pt);
        r.avc(est, est) = Om;
        r.se = nan(Mm.Pt, 1);
        r.se(est) = sqrt(max(diag(Om), 0));
        r.tRatio = abs(r.prior) ./ r.se;
        r.Sestimate = (1.96 * r.se ./ abs(r.prior)).^2;
        r.Sestimate(r.prior == 0) = NaN;
    else
        r.avc = nan(Mm.Pt);
        r.se = nan(Mm.Pt, 1);
        r.tRatio = nan(Mm.Pt, 1);
        r.Sestimate = nan(Mm.Pt, 1);
    end
    r.identified = isfinite(ld);
    % ---- sample size and willingness to pay at the prior means (reported whatever the criterion of the search is)
    % S-error: the largest S-estimate among the parameters of the criterion with a non-zero prior
    r.SerrorFixed = dd_crit(If, Mf, 's', DRf(m));
    r.Sweakest = '';
    sest = r.Sestimate;
    sest(~r.inCriterion) = NaN;
    if any(isfinite(sest))
        [~, iw] = max(sest);
        r.Sweakest = r.parameters{iw};
    end
    % C-error: the sum of the variances of the ratios -b / b_cost; empty when no cost coefficient is known
    W = Mm.wtp;
    hasWtp = W.cost > 0 && ~isempty(W.num);
    r.costCoefficient = W.costName;
    r.CerrorFixed = [];
    r.wtp = table();
    if hasWtp
        r.CerrorFixed = dd_crit(If, Mf, 'c', DRf(m));
        [V, wk, iNum] = dd_critvec(Mf, 'c', DRf(m));
        b = dd_beta0(Mf);
        val = -b(iNum(:)) / b(W.cost);
        seW = nan(numel(iNum), 1);
        if ~isempty(Om)
            v = V(est, :);
            seW = sqrt(max(sum(v .* (Om * v), 1), 0))';
        end
        rep = (1.96 * seW ./ abs(val)).^2;          % replications of the design for a t-ratio of 1.96 on the ratio
        rep(val == 0) = NaN;
        ratio = cellfun(@(nm) sprintf('-%s / %s', nm, W.costName), Mm.parNames(iNum(:)), 'UniformOutput', false);
        r.wtp = table(ratio(:), reshape(Mm.parNames(iNum), [], 1), val, seW, abs(val) ./ seW, rep, seW / sqrt(r.SerrorFixed), wk(:), ...
            'VariableNames', {'Ratio', 'Parameter', 'Value', 'SE', 'tRatio', 'Replications', 'SEatSerror', 'Weight'});
    end
    % over the prior draws
    r.stat = Mm.stat;
    if strcmp(Mm.stat, 'fixed')
        r.Derror = r.DerrorFixed;
        r.Aerror = r.AerrorFixed;
        r.Serror = r.SerrorFixed;
        r.Cerror = r.CerrorFixed;
        r.SerrorStat = 'fixed';
        r.CerrorStat = 'fixed';
        r.bayes = [];
    else
        rsub = 1:DRe(m).R;
        if strcmp(Mm.type, 'rppanel')
            rsub = 1:min(DRe(m).R, o.PanelBayesDraws);
        end
        Ie = dd_designinfo(C, m, D, y, DRe(m), o, rsub);
        [fd, frd] = dd_crit(Ie, Mm, 'd');
        [fa, ~] = dd_crit(Ie, Mm, 'a');
        r.Derror = fd;
        r.Aerror = fa;
        % The S-error and the C-error over the prior draws: the statistic of the model where one of them is its criterion,
        % otherwise the median. Their means rest on the few draws with a coefficient near zero (for a prior whose density
        % is positive at zero they do not exist), so a mean D-error does not make them means too. bayes keeps both.
        [r.Serror, frs] = dd_crit(Ie, Mm, 's', DRe(m), rsub);
        r.Cerror = [];
        frc = [];
        if hasWtp
            [r.Cerror, frc] = dd_crit(Ie, Mm, 'c', DRe(m), rsub);
        end
        r.SerrorStat = Mm.stat;
        r.CerrorStat = Mm.stat;
        if ~strcmp(Mm.crit, 's')
            r.Serror = median(frs, 2);
            r.SerrorStat = 'median';
        end
        if ~strcmp(Mm.crit, 'c')
            if hasWtp, r.Cerror = median(frc, 2); end
            r.CerrorStat = 'median';
        end
        fin = frd(isfinite(frd));
        r.bayes = struct('draws', numel(rsub), 'mean', mean(frd), 'median', median(frd), ...
            'sd', std(fin), 'min', min(frd), 'max', max(frd), 'q05', quant(fin, 0.05), 'q95', quant(fin, 0.95), ...
            'shareNotIdentified', mean(~isfinite(frd)), 'Serror', overDraws(frs), 'Cerror', overDraws(frc));
    end
    r.criterionName = Mm.crit;
    switch Mm.crit
        case 'd', r.criterion = r.Derror;
        case 'a', r.criterion = r.Aerror;
        case 'c', r.criterion = r.Cerror;
        case 's', r.criterion = r.Serror;
    end
    if C.w(m) > 0
        obj = obj + C.w(m) * r.criterion;
    end
    if m == 1
        out.models = r;
    else
        out.models(m) = r;
    end
end
out.objective = obj;
if nargin > 4
    return
end

% ---- choice probabilities at the prior means of model 1 ---------------------------
Mm = C.model(1);
X = dd_X(Mm, D);
if strcmp(Mm.type, 'mnl')
    Bm = Mm.b0;
else
    Bm = DRf(1).Beta{1};
end
V = pagemtimes(X, reshape(Bm, Mm.P, 1, 1, []));
V = V - max(V, [], 1);
p = exp(V);
p = mean(p ./ sum(p, 1), 4);
P = reshape(p, C.J, S)';
out.probabilities = P;
out.utilityBalance = 100 * mean(prod(P * C.J, 2));
out.maxProbability = max(P, [], 2);
out.meanShare = mean(P, 1);

% ---- design properties -----------------------------------------------------------------
Lmax = max(C.L);
cnt = nan(Lmax, C.K);
for k = 1:C.K
    cnt(1:C.L(k), k) = accumarray(D(:, k), 1, [C.L(k) 1]);
end
out.levelCounts = cnt;
Vl = zeros(S, C.K);
for k = 1:C.K
    Vl(:, k) = C.LV{k}(D(:, k));
end
out.values = Vl;
sd = std(Vl, 0, 1);
cr = nan(C.K);
if all(sd > 0)
    cr = corrcoef(Vl);
end
out.correlations = cr;

% ---- checks ------------------------------------------------------------------------------
[ok, why] = dd_rowok(C, D);
dup = dd_dups(C, D);
freqOK = true;
for k = 1:C.K
    c = accumarray(D(:, k), 1, [C.L(k) 1]);
    freqOK = freqOK && all(c >= C.lo{k}) && all(c <= C.hi{k});
end
rules = {'reject expression', 'require expression', 'dominated alternative', 'identical alternatives', 'maxProb'};
out.checks = struct('constraintsOK', all(ok), 'violations', {[find(~ok) why(~ok)]}, ...
    'violationRules', {rules}, 'duplicateTasks', find(dup)', 'frequenciesOK', freqOK, ...
    'identified', all([out.models.identified]));
end

function s = overDraws(fr)
% Summary of a criterion over the prior draws: the mean of the C-error and of the
% S-error can rest on the few draws with a coefficient near zero (topShare: the
% part of the mean that the largest 1% of the draws make up).
s = [];
if isempty(fr)
    return
end
fin = fr(isfinite(fr));
s = struct('mean', mean(fr), 'median', median(fr), 'q05', quant(fin, 0.05), 'q95', quant(fin, 0.95), 'topShare', NaN);
if ~isempty(fin) && sum(fin) > 0
    s.topShare = sum(maxk(fin(:), ceil(0.01 * numel(fin)))) / sum(fin);
end
end

function q = quant(x, p)
if isempty(x)
    q = NaN;
    return
end
x = sort(x(:));
n = numel(x);
h = (n - 1) * p + 1;
q = x(floor(h)) + (h - floor(h)) * (x(min(n, floor(h) + 1)) - x(floor(h)));
end
