function meas = dd_evalnoise(C, D, y, o, meas)
%DD_EVALNOISE Noise of simulated panel criteria, from repetitions of the evaluation. Internal.
%   meas = DD_EVALNOISE(C, D, y, o, meas) completes meas, the output of
%   dd_measures for the design D with blocks y. For every panel mixed logit
%   model, meas.models(m).panelIntegration gets
%     se, seInterval            relative standard deviation of one evaluation of
%                               the model's criterion as it is reported
%                               (models(m).criterion: the Bayesian value when the
%                               priors are Bayesian), and its 95% interval
%     seFixed, seFixedInterval  the same for the criterion at the prior means
%     seMethod                  'repetitions', or 'none' (o.EvalNoiseReps is 0,
%                               or the reported criterion is not finite)
%     repetitions               the evaluations behind the figures, or []
%
%   The criterion of a panel model is simulated, so the reported value depends
%   on the seed. Here the evaluation of the frozen design is repeated
%   K = o.EvalNoiseReps times: the same computation with the same numbers of
%   draws and the seeds o.Seed + k * 1000003, k = 1..K, so that repetition k is
%   what dce_evaluate returns for that seed. Draws of different seeds are
%   independent, so the reported value and the K repetitions are K + 1
%   independent draws from the distribution of one evaluation. Their standard
%   deviation, divided by their mean, is the figure; it has K degrees of
%   freedom. If the values are roughly normal, the interval from factor95(1)
%   to factor95(2) times the estimate covers the true figure in 95% of cases
%   (chi-square distribution of a variance estimate): 0.52 and 6.28 for K = 2
%   (the default, chosen for its cost: every repetition is one more
%   evaluation), 0.60 and 2.87 for K = 4, 0.69 and 1.83 for K = 9.
%
%   The reported values are not touched: they stay those of o.Seed. The mean
%   of repetitions.criterion is a more exact value of the criterion (its noise
%   is the figure divided by sqrt(K + 1)).
%
%   A repetition can fail where the reported evaluation did not (a criterion
%   that is Inf or NaN: with those draws the design does not identify the
%   model). The figure is then NaN, with a NaN interval: the noise is larger
%   than any number computed from the other evaluations, and leaving the failed
%   one out would make the criterion look exact. repetitions holds all values,
%   and the advice has a warning.
%
%   repetitions: count (K), evaluations (K + 1), df, factor95, seeds, and for
%   criterion, criterionFixed, Derror, DerrorFixed, Aerror and AerrorFixed the
%   values of all evaluations (the reported one first) and, in relSD, their
%   relative standard deviations; seconds is the time the repetitions took
%   (for all panel models together).

panel = find(strcmp({C.model.type}, 'rppanel'));
if isempty(panel)
    return
end
names = {'criterion', 'criterionFixed', 'Derror', 'DerrorFixed', 'Aerror', 'AerrorFixed'};
nq = numel(names);
act = [];
for m = panel
    pg = meas.models(m).panelIntegration;
    pg.se = NaN;
    pg.seInterval = [NaN NaN];
    pg.seFixed = NaN;
    pg.seFixedInterval = [NaN NaN];
    pg.seMethod = 'none';
    pg.repetitions = [];
    meas.models(m).panelIntegration = pg;
    if isfinite(meas.models(m).criterion)
        act(end + 1) = m; %#ok<AGROW>
    end
end
K = o.EvalNoiseReps;
if K < 1 || isempty(act)
    return
end

% as in dd_search: an open pool is used unless Parallel is false
nW = 0;
if isequal(o.Parallel, true) || (ischar(o.Parallel) && any(strcmpi(o.Parallel, {'on', 'auto'})))
    try
        p = gcp('nocreate');
        if ~isempty(p)
            nW = p.NumWorkers;
        end
    catch
    end
end

seeds = o.Seed + (1:K) * 1000003;
V = nan(nq, numel(act), K);
t0 = tic;
parfor (k = 1:K, nW)
    ok = o;
    ok.Seed = seeds(k);
    mk = dd_measures(C, D, y, ok, act);
    v = nan(nq, numel(act));
    for j = 1:numel(act)
        v(:, j) = quantities(mk.models(act(j))); %#ok<PFBNS>
    end
    V(:, :, k) = v;
end
sec = toc(t0);

for j = 1:numel(act)
    m = act(j);
    X = [quantities(meas.models(m)), reshape(V(:, j, :), nq, K)]';      % evaluations by quantities; the reported values first
    rep = struct('count', K, 'evaluations', K + 1, 'df', NaN, 'factor95', [NaN NaN], 'seeds', [o.Seed seeds]');
    rel = struct();
    ci = nan(nq, 2);
    for q = 1:nq
        rep.(names{q}) = X(:, q);
        [rel.(names{q}), ci(q, :), df, f95] = relativeSD(X(:, q));
        if q == 1
            rep.df = df;
            rep.factor95 = f95;
        end
    end
    rep.relSD = rel;
    rep.seconds = sec;
    pg = meas.models(m).panelIntegration;
    pg.se = rel.criterion;
    pg.seInterval = ci(1, :);
    pg.seFixed = rel.criterionFixed;
    pg.seFixedInterval = ci(2, :);
    pg.seMethod = 'repetitions';
    pg.repetitions = rep;
    meas.models(m).panelIntegration = pg;
end
if o.Verbose >= 2
    fprintf('Noise of the simulated panel criterion: %d repetitions of the evaluation, %.1f s\n', K, sec);
end
end

function v = quantities(r)
% The values whose noise is estimated, in the order of names. The criterion is that of
% the model (models(m).criterionName: 'd', 'a', 'c' or 's'), and so is its value at the prior means.
cf = NaN;
f = [upper(r.criterionName) 'errorFixed'];
if isfield(r, f)
    cf = r.(f);
end
v = [r.criterion; cf; r.Derror; r.DerrorFixed; r.Aerror; r.AerrorFixed];
end

function [s, ci, df, f95] = relativeSD(x)
% Standard deviation of the values relative to their mean, with the 95%
% interval that the chi-square distribution of a variance estimate gives
% (chi-square quantiles through gammaincinv: no toolbox needed). NaN when a
% value is not finite: the others alone would understate the spread.
df = numel(x) - 1;
s = NaN;
ci = [NaN NaN];
f95 = [NaN NaN];
if any(~isfinite(x)) || df < 1 || mean(x) == 0
    return
end
s = std(x) / abs(mean(x));
f95 = sqrt(df ./ (2 * gammaincinv([0.975 0.025], df / 2)));
ci = s * f95;
end
