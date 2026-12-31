function out = dce_simulate(spec, design, varargin)
%DCE_SIMULATE Simulate the survey: can the coefficients and the WTP be estimated?
%
%   out = DCE_SIMULATE(result) or DCE_SIMULATE(spec, design) lets N simulated
%   respondents answer the design, estimates a multinomial logit on their
%   choices and repeats this R times. It answers the questions a design is
%   made for: are the coefficients recovered, how precise are they and the
%   willingness to pay with this many respondents, and how often would each
%   coefficient be significant. Nothing is searched.
%
%   result  a result of dce_design or dce_evaluate; or
%   spec    a struct, a .json file or an Ngene .ngs script, with
%   design  as in dce_evaluate (matrix, table with a Block column, file).
%
%   Options (name-value):
%     'Respondents'   N per replication. Default: the number the design needs
%                     for an expected t of 1.96 on nonzero criterion terms
%                     (maximum across reported models, bounded to 100..100000,
%                     at least one per block). One block per respondent except
%                     for rppanel with panelUnit='design'.
%     'Replications'  R, default 300.
%     'Model'         which model of the specification generates the choices
%                     (name or number), default the first. A cross-sectional
%                     mixed logit draws new coefficients for every choice, a
%                     panel mixed logit one set per respondent.
%     'Truth'         a second specification with the same models whose priors
%                     are the "true" values. The choices then come from it,
%                     while the design stays the one made for spec: this shows
%                     what happens when the priors were wrong.
%     'Cost'          name of the cost coefficient. With it, the willingness to
%                     pay for every other attribute coefficient, -b/b_cost, is
%                     reported with its simulated distribution.
%     'Seed'          default 1.
%     'Data'          true: out.data holds the choices of the first
%                     replication in long format (Respondent, Block, Task,
%                     Alternative, Chosen and the attributes), for estimation
%                     in other software, e.g. of the mixed logit itself.
%     'Verbose'       1 (default) prints the tables; 0 is silent.
%
%   out.parameters  table: Truth, MeanEstimate, BiasPct, EmpiricalSD, MeanSE,
%                   PredictedSE (from the information matrix of the design at
%                   the true values), Power (share of replications with
%                   |t| > 1.96) and Coverage of the 95% interval.
%   out.wtp         table (with 'Cost'): Truth, Median, Q05, Q95 of the
%                   estimates, their relative precision, and the share of
%                   replications in which the cost coefficient is not negative.
%   out.respondents, out.replications, out.converged (share), out.notes.
%
%   The fitted model is MNL. Power, coverage and ratios use converged fits.
%   With mixed choices, Truth is a reference point (median for lognormal).
%   Rejection rates describe the fitted MNL; coverage, relative bias and
%   predicted SE for the underlying mixed parameters are unavailable.
%   Cost requires a linear marginal price. Ratios are per regressor unit.
%   Effects coding and interactions require explicit contrasts and are
%   outside this shortcut. These quantiles describe fitted ratios across
%   surveys, not the distribution of individual WTP.
%
%   See also dce_design, dce_evaluate, dce_report.

if isstruct(spec) && isfield(spec, 'design') && isfield(spec, 'spec')
    result = spec;
    if nargin > 1
        varargin = [{design} varargin];
    end
    spec = result.spec;
    design = result.design;
else
    spec = dd_readspec(spec);
    result = [];
end
p = inputParser;
p.FunctionName = 'dce_simulate';
addParameter(p, 'Respondents', []);
addParameter(p, 'Replications', 300);
addParameter(p, 'Model', 1);
addParameter(p, 'Truth', []);
addParameter(p, 'Cost', '');
addParameter(p, 'Seed', 1);
addParameter(p, 'Data', false);
addParameter(p, 'Verbose', 1);
parse(p, varargin{:});
q = p.Results;
if isempty(result)
    result = dce_evaluate(spec, design, 'Verbose', 0, 'EvalNoiseReps', 0);       % the noise of a panel criterion is not used here
end
blocks = result.blocks(:);
S = result.rows;
B = max(blocks);
es = result.spec;
es.rows = S;
es.balance = 'none';
if isfield(es, 'frequency'), es = rmfield(es, 'frequency'); end
if B > 1, es.blocks = B; elseif isfield(es, 'blocks'), es = rmfield(es, 'blocks'); end
sizes = accumarray(blocks, 1);
C = dd_compile(es, true, sizes);
D = result.levels;
m = modelIndex(C, q.Model);
Mm = C.model(m);
Mt = Mm;
if ~isempty(q.Truth)
    ts = dd_readspec(q.Truth);
    ts.rows = S;
    ts.balance = 'none';
    if isfield(ts, 'frequency'), ts = rmfield(ts, 'frequency'); end
    if B > 1, ts.blocks = B; elseif isfield(ts, 'blocks'), ts = rmfield(ts, 'blocks'); end
    Ct = dd_compile(ts, true, sizes);
    if numel(Ct.model) < m || ~isequal(Ct.model(m).parNames, Mm.parNames) || ~isequal(Ct.colName, C.colName) || ...
            ~isequal(Ct.altNames, C.altNames) || ~isequal(Ct.LV, C.LV) || ~isequal(Ct.fixed, C.fixed) || ...
            ~isequal(Ct.base, C.base) || ~strcmp(Ct.panelUnit, C.panelUnit) || ~strcmp(Ct.model(m).type, Mm.type) || ...
            ~isequal(dd_X(Ct.model(m), D), dd_X(Mm, D))
        error('dce:simulate:truth', 'The specification in ''Truth'' must have the same alternatives, attributes and coefficients as the design''s (model %d: %s).', ...
            m, strjoin(Mm.parNames, ', '));
    end
    Mt = Ct.model(m);
end
if (strcmp(Mm.exMode, 'known') && any(~Mm.eff(1:Mm.P))) || ...
        (strcmp(Mt.exMode, 'known') && any(~Mt.eff(1:Mt.P)))
    error('dce:simulate:known', 'Fitting with known coefficients requires a constrained estimator.');
end
allRows = strcmp(Mt.type, 'rppanel') && strcmp(C.panelUnit, 'design');
if allRows
    blocks(:) = 1;
    B = 1;
end
N = q.Respondents;
if isempty(N)
    N = max(100, B);
    if isfield(result, 'sampleSize') && ~isempty(result.sampleSize)
        N = max(N, min(max([result.sampleSize.respondents]), 1e5));
    end
end
if ~(isnumeric(N) && isscalar(N) && isreal(N) && isfinite(N) && N >= B && N == round(N))
    error('dce:simulate:respondents', 'Option Respondents must be a whole number of at least one respondent per block (%d).', B);
end
R = q.Replications;
if ~(isnumeric(R) && isscalar(R) && isreal(R) && isfinite(R) && R >= 2 && R == round(R))
    error('dce:simulate:replications', 'Option Replications must be a whole number of at least 2.');
end
P = Mm.P;
J = Mm.J;
X = dd_X(Mm, D);                               % J-by-P-by-S
Xt = permute(X, [2 1 3]);                       % P-by-J-by-S
nPer = floor(N / B) + ((1:B)' <= mod(N, B));    % respondents of every block
nTask = nPer(blocks);                           % respondents who answer every task
rs = RandStream('mt19937ar', 'Seed', q.Seed);
truth = dd_beta0(Mt);
mixed = ~strcmp(Mt.type, 'mnl');
notes = {};
if mixed
    notes{end + 1} = sprintf(['The choices come from the %s model %s (random coefficients drawn %s); the estimated model is the multinomial logit with ' ...
        'the same utility functions. Truth is then a reference point (the median for a lognormal coefficient), power is the rejection rate of the ' ...
        'multinomial logit, and bias, coverage and predicted standard errors for the parameters of the mixed logit are not reported. out.data ' ...
        '(option Data) lets you estimate the mixed logit itself.'], Mt.type, Mt.name, ...
        ternary(strcmp(Mt.type, 'rppanel'), 'once per respondent', 'for every choice'));
end
if isempty(q.Respondents) && isfield(result, 'sampleSize') && any([result.sampleSize.respondents] > 1e5)
    notes{end + 1} = 'The automatic respondent count was capped at 100000. Set Respondents explicitly to increase it.';
end
ic = 0;
if ~isempty(q.Cost)
    ic = find(strcmp(char(q.Cost), Mm.parNames));
    if isempty(ic)
        error('dce:simulate:cost', 'Option Cost names ''%s'', which is not a coefficient of model %s (%s).', char(q.Cost), Mm.name, strjoin(Mm.parNames, ', '));
    end
end
isConst = cellfun(@(nm) any(strcmp(nm, C.constantNames)), Mm.parBase(:));

if ic > 0
    rc = Mm.reg(cellfun(@(ix) any(ix == ic), {Mm.reg.idx}));
    tc = find(Mm.tPar == ic & Mm.tNF == 1);
    if isConst(ic) || ~strcmp(rc.coding, 'linear') || isempty(tc) || any(Mm.tNF(Mm.tPar == ic) > 1) || ...
            numel(unique(C.colAttr(Mm.tCol(tc, 1)))) ~= 1 || any(Mm.tConst(tc) ~= 1) || truth(ic) >= 0
        error('dce:simulate:cost', ['Option Cost must name the linear coefficient of one cost attribute that is negative at the true values and is ' ...
            'not part of an interaction; %s is not. A willingness to pay from another specification needs its own contrast.'], Mm.parNames{ic});
    end
    notes{end + 1} = ['WTP here is minus the ratio of a coefficient to the cost coefficient, per unit of its regressor (for a dummy coded level: against ' ...
        'the base level). The quantiles describe the estimates across simulated surveys, not the distribution of individual WTP.'];
    multi = any(arrayfun(@(j) numel(unique(Mm.tPar(Mm.tAlt == j))) < nnz(Mm.tAlt == j), 1:J));
    if any(Mm.tNF > 1) || multi || any(strcmp({Mm.reg.coding}, 'effects'))
        notes{end + 1} = ['The model has interactions, effects coding or a coefficient in several terms. The ratio of an effects coded level is relative ' ...
            'to the mean of the levels; the ratio of a main effect is the WTP where the interacting variable is zero; the ratio of an interaction term ' ...
            'is the change of that WTP. If the cost attribute itself enters an interaction with another coefficient, the cost coefficient is not the ' ...
            'whole marginal utility of cost and the ratios are not WTP.'];
    end
end
est = nan(P, R);
se = nan(P, R);
conv = false(1, R);
data = [];
for r = 1:R
    [cnt, chosen] = simulate(Mt, X, blocks, nPer, rs, q.Data && r == 1);
    if q.Data && r == 1
        data = longData(C, result, chosen, nPer, blocks);
    end
    [bh, V, ok] = mnl(Xt, cnt, nTask, truth);
    conv(r) = ok;
    if ok
        est(:, r) = bh;
        se(:, r) = sqrt(max(diag(V), 0));
    end
end
% the precision the design promises at the true values (multinomial logit)
pT = probs(Xt, truth);
[~, Hs] = derivatives(Xt, pT, zeros(J, S), nTask);
pred = nan(P, 1);
if rcond(Hs) > 1e-14
    pred = sqrt(diag(inv(Hs)));
end
okc = conv & all(isfinite(est) & isfinite(se) & se > 0, 1);
E = est(:, okc);
SEs = se(:, okc);
tr = E ./ SEs;
cover = mean(abs(E - truth) <= 1.96 * SEs, 2);
if mixed
    cover(:) = NaN;                 % the multinomial logit does not estimate the means of the mixed logit
end
out = struct();
out.model = Mm.name;
out.respondents = N;
out.respondentsPerBlock = nPer';
out.replications = R;
out.converged = mean(okc);
out.successfulFits = nnz(okc);
out.seed = q.Seed;
bias = 100 * (mean(E, 2) - truth) ./ abs(truth);
bias(truth == 0) = NaN;
if mixed, bias(:) = NaN; pred(:) = NaN; end
sd = std(E, 0, 2);
if nnz(okc) < 2, sd = nan(P, 1); end
out.parameters = table(Mm.parNames(:), truth, mean(E, 2), bias, sd, mean(SEs, 2), pred, ...
    mean(abs(tr) > 1.96, 2), cover, 'VariableNames', {'Parameter', 'Truth', 'MeanEstimate', 'BiasPct', 'EmpiricalSD', 'MeanSE', 'PredictedSE', 'Power', 'Coverage'});
out.wtp = table();
if ic > 0
    others = find(~isConst & (1:P)' ~= ic);
    W = -E(others, :) ./ E(ic, :);
    wT = -truth(others) / truth(ic);
    q05 = zeros(numel(others), 1); q50 = q05; q95 = q05;
    for i = 1:numel(others)
        w = sort(W(i, isfinite(W(i, :))));
        q05(i) = qtile(w, 0.05); q50(i) = qtile(w, 0.5); q95(i) = qtile(w, 0.95);
    end
    halfRange = 100 * (q95 - q05) / 2 ./ abs(wT);
    halfRange(wT == 0) = NaN;
    out.wtp = table(Mm.parNames(others)', wT, q50, q05, q95, halfRange, ...
        'VariableNames', {'Parameter', 'Truth', 'Median', 'Q05', 'Q95', 'HalfRangePct'});
    out.costNotNegative = mean(E(ic, :) >= 0);
end
if out.converged < 1
    notes{end + 1} = 'Reported rates and quantiles condition on successful fits. Check the convergence rate.';
    notes{end + 1} = sprintf(['In %.0f%% of the replications the multinomial logit could not be estimated (a coefficient not identified by the choices ' ...
        'of %d respondents, as a rule because an alternative or a level was hardly ever chosen).'], 100 * (1 - out.converged), N);
end
weak = out.parameters.Power < 0.8 & truth ~= 0;
if any(weak) && ~mixed
    notes{end + 1} = sprintf('With %d respondents the power is below 80%% for %s.', N, strjoin(Mm.parNames(weak), ', '));
end
out.notes = notes(:);
out.data = data;
if q.Verbose >= 1
    fprintf('\nSimulation of design "%s": model %s, %d respondents (%s per block), %d replications, %.0f%% estimated\n', ...
        result.name, Mm.name, N, strtrim(sprintf('%d ', nPer)), R, 100 * out.converged);
    disp(out.parameters);
    if ic > 0
        fprintf('Willingness to pay, -b / %s (5%%, 50%% and 95%% of the estimates); cost coefficient not negative in %.1f%% of the replications:\n', ...
            Mm.parNames{ic}, 100 * out.costNotNegative);
        disp(out.wtp);
    end
    for i = 1:numel(notes)
        fprintf('Note: %s\n', notes{i});
    end
end
if nargout == 0
    clear out
end
end

% =============================================================================
function m = modelIndex(C, which)
if ischar(which) || isstring(which)
    m = find(strcmp(char(which), {C.model.name}), 1);
    if isempty(m)
        error('dce:simulate:model', 'Model ''%s'' is not in the specification (%s).', char(which), strjoin({C.model.name}, ', '));
    end
else
    m = which;
    if ~(isnumeric(m) && isscalar(m) && m >= 1 && m <= C.M && m == round(m))
        error('dce:simulate:model', 'Option Model must be the name or the number (1 to %d) of a model.', C.M);
    end
end
end

function [cnt, chosen] = simulate(Mt, X, blocks, nPer, rs, keep)
% Choice counts of every task (J-by-S) and, with keep, the choice of every
% respondent in every task of his or her block.
[J, P, S] = size(X);
cnt = zeros(J, S);
chosen = {};
b0 = dd_beta0(Mt);
for b = 1:numel(nPer)
    rows = find(blocks == b);
    n = nPer(b);
    T = numel(rows);
    if strcmp(Mt.type, 'mnl')
        beta = repmat(b0, 1, n * T);
    else
        if strcmp(Mt.type, 'rppanel')
            eta = repelem(draws(Mt, n, rs), 1, T);          % one set of coefficients per respondent
        else
            eta = draws(Mt, n * T, rs);
        end
        beta = dd_betas(Mt, Mt.b0, Mt.s0(Mt.ridx), eta);
    end
    Xb = repmat(X(:, :, rows), 1, 1, n);                    % respondents in turn, tasks within them
    V = reshape(pagemtimes(Xb, reshape(beta, P, 1, n * T)), J, n * T);
    V = V - max(V, [], 1);
    pr = exp(V);
    pr = cumsum(pr ./ sum(pr, 1), 1);
    y = 1 + sum(rand(rs, 1, n * T) > pr(1:J - 1, :), 1);
    y = reshape(y, T, n);
    for t = 1:T
        cnt(:, rows(t)) = accumarray(y(t, :)', 1, [J 1]);
    end
    if keep
        chosen{b} = y; %#ok<AGROW>
    end
end
end

function eta = draws(Mt, n, rs)
% Standardised random coefficients, Pr-by-n.
eta = zeros(Mt.Pr, n);
for i = 1:Mt.Pr
    switch Mt.rdist(Mt.ridx(i))
        case {1, 2}
            eta(i, :) = randn(rs, 1, n);
        case 3
            eta(i, :) = 2 * rand(rs, 1, n) - 1;
        case 4
            eta(i, :) = rand(rs, 1, n) - rand(rs, 1, n);
    end
end
end

function p = probs(Xt, b)
% Choice probabilities, J-by-S.
V = reshape(pagemtimes(b', Xt), size(Xt, 2), size(Xt, 3));
V = V - max(V, [], 1);
p = exp(V);
p = p ./ sum(p, 1);
end

function [g, H] = derivatives(Xt, p, cnt, nTask)
% Gradient of the log-likelihood and minus its Hessian.
[P, J, S] = size(Xt);
n = reshape(nTask, 1, 1, S);
p3 = reshape(p, 1, J, S);
xbar = sum(Xt .* p3, 2);
g = sum(sum(Xt .* (reshape(cnt, 1, J, S) - n .* p3), 2), 3);
Z = (Xt - xbar) .* sqrt(p3 .* n);
Z = reshape(Z, P, J * S);
H = Z * Z';
end

function [b, V, ok] = mnl(Xt, cnt, nTask, start)
% Maximum likelihood by Newton steps with step halving.
b = start;
ok = false;
V = nan(numel(b));
ll = loglik(Xt, b, cnt);
for it = 1:60
    p = probs(Xt, b);
    [g, H] = derivatives(Xt, p, cnt, nTask);
    if any(~isfinite(H(:))) || rcond(H) < 1e-13
        return
    end
    step = H \ g;
    accepted = false;
    t = 1;
    for h = 1:25
        bn = b + t * step;
        ln = loglik(Xt, bn, cnt);
        if isfinite(ln) && ln >= ll - 1e-12 * (1 + abs(ll))
            accepted = true;
            break
        end
        t = t / 2;
    end
    if ~accepted, return, end
    % In separation the decrement vanishes but the Newton step persists.
    done = abs(g' * step) < 1e-8 && all(abs(step) <= 1e-6 * (1 + abs(b)));
    b = bn;
    ll = ln;
    if done
        ok = all(abs(b) < 1e3 * (1 + abs(start)));
        p = probs(Xt, b);
        [~, H] = derivatives(Xt, p, cnt, nTask);
        if any(~isfinite(H(:))) || rcond(H) < 1e-13
            ok = false;
            return
        end
        V = inv(H);
        ok = ok && all(isfinite(V(:))) && all(diag(V) > 0);
        return
    end
end
end

function ll = loglik(Xt, b, cnt)
p = probs(Xt, b);
ll = sum(cnt(:) .* log(max(p(:), realmin)));
end

function T = longData(C, result, chosen, nPer, groups)
% One simulated data set in long format.
S = result.rows;
J = numel(result.alternatives);
att = C.attrNames;
L = nan(S * J, numel(att));
for j = 1:J
    rows = (0:S - 1)' * J + j;
    for a = 1:numel(att)
        if C.scenCol(a) > 0
            L(rows, a) = C.LV{C.scenCol(a)}(result.levels(:, C.scenCol(a)));
        elseif C.colIndex(j, a) > 0
            k = C.colIndex(j, a);
            L(rows, a) = C.LV{k}(result.levels(:, k));
        elseif isfield(C.fixed, result.alternatives{j}) && isfield(C.fixed.(result.alternatives{j}), att{a})
            L(rows, a) = C.fixed.(result.alternatives{j}).(att{a});
        end
    end
end
attVar = matlab.lang.makeUniqueStrings(att, {'Respondent', 'Block', 'Task', 'Alternative', 'Chosen'});
parts = cell(numel(nPer), 1);
id0 = 0;
for b = 1:numel(nPer)
    rows = find(groups == b);
    T = numel(rows);
    n = nPer(b);
    y = chosen{b};                               % T-by-n
    resp = repelem(id0 + (1:n)', T * J);
    task = repmat(repelem(rows, J), n, 1);
    alt = repmat((1:J)', T * n, 1);
    ch = reshape(repelem(y(:), J), [], 1) == alt;
    parts{b} = [table(resp, reshape(result.blocks(task), [], 1), task, repmat(result.alternatives(:), T * n, 1), double(ch), ...
        'VariableNames', {'Respondent', 'Block', 'Task', 'Alternative', 'Chosen'}), ...
        array2table(L((task - 1) * J + alt, :), 'VariableNames', attVar)];
    id0 = id0 + n;
end
T = vertcat(parts{:});
end

function v = qtile(x, pr)
if isempty(x)
    v = NaN;
    return
end
n = numel(x);
h = (n - 1) * pr + 1;
v = x(floor(h)) + (h - floor(h)) * (x(min(n, floor(h) + 1)) - x(floor(h)));
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
