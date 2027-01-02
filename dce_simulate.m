function out = dce_simulate(spec, design, varargin)
%DCE_SIMULATE Simulate the survey: can the coefficients and the WTP be estimated?
%
%   out = DCE_SIMULATE(result) or DCE_SIMULATE(spec, design) lets N simulated
%   respondents answer the design, estimates a multinomial logit on their
%   choices (or, with 'Estimate', the mixed logit that generated them) and
%   repeats this R times. It answers the questions a design is made for: are
%   the coefficients recovered, how precise are they and the willingness to
%   pay with this many respondents, and how often would each coefficient be
%   significant. Nothing is searched.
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
%                     in other software.
%     'Estimate'      which model is estimated on the simulated choices:
%                     'mnl'   the multinomial logit (default);
%                     'mxl'   the mixed logit that generated them (a model
%                             of type rp or rppanel), by maximum simulated
%                             likelihood;
%                     'auto'  'mxl' for a mixed logit, otherwise 'mnl'.
%     'Draws'         with 'mxl': quasi-random draws of the random
%                     coefficients per respondent (rp: per choice). Default:
%                     500 for every random coefficient, at least 1000. They
%                     are fixed by Seed and are the same in every iteration
%                     and replication.
%     'StartValues'   with 'mxl': 'truth' (default) starts the search at the
%                     true values, 'mnl' at the multinomial logit estimates
%                     of the same choices with spreads of half the
%                     coefficients. In a power study the truth is known, so
%                     starting there is legitimate and fastest; 'mnl' shows
%                     whether the estimates depend on it. A replication in
%                     which the multinomial logit cannot be estimated still
%                     starts at the true values, and so does a lognormal
%                     coefficient whose multinomial logit estimate has the
%                     wrong sign.
%     'Parallel'      with 'mxl': 'auto' (default) estimates the replications
%                     on a parallel pool if one is open; true opens one;
%                     false never. The choices are simulated in the same
%                     order either way, so the results are the same (up to
%                     rounding in the last digits, because workers add up
%                     in another order than a multithreaded session).
%     'Verbose'       1 (default) prints the tables; 0 is silent.
%
%   out.parameters  table: Truth, MeanEstimate, BiasPct, EmpiricalSD, MeanSE,
%                   PredictedSE (from the information matrix of the design at
%                   the true values), Power (share of replications with
%                   |t| > 1.96) and Coverage of the 95% interval.
%   out.wtp         table (with 'Cost'): Truth, Median, Q05, Q95 of the
%                   estimates, their relative precision, and the share of
%                   replications in which the cost coefficient is not negative.
%   out.respondents, out.replications, out.converged (share), out.notes,
%   out.estimated ('mnl' or 'mxl').
%
%   Estimate = 'mnl'. Power, coverage and ratios use converged fits.
%   With mixed choices, Truth is a reference point (median for lognormal).
%   Rejection rates describe the fitted MNL; coverage, relative bias and
%   predicted SE for the underlying mixed parameters are unavailable.
%   Cost requires a linear marginal price. Ratios are per regressor unit.
%   Effects coding and interactions require explicit contrasts and are
%   outside this shortcut. These quantiles describe fitted ratios across
%   surveys, not the distribution of individual WTP.
%
%   Estimate = 'mxl'. The rows of out.parameters are the parameters of the
%   mixed logit: the means, then the spreads sd(.) of the random coefficients
%   in absolute value (for a lognormal coefficient the mean and the spread of
%   the underlying normal; the estimation can end at either sign of a
%   spread, which is the same model, and with a finite set of draws the
%   simulated likelihood at the two signs differs slightly). With 'Truth' it
%   is the mixed logit of that specification. MeanSE comes from the inverse
%   of the observed Hessian at the estimates, PredictedSE from the information matrix of the same model at the
%   true values, as dce_evaluate computes it, for the respondents of this
%   simulation. A replication counts as estimated only if a maximum of the
%   simulated likelihood was found (negligible Newton step, positive definite
%   Hessian). out.estimation holds the draws, the starting values, why
%   replications were not estimated (failures), the share of estimated
%   replications in which each spread came out at zero (spreadAtZero), the
%   mean effective number of draws per respondent, and the estimates and
%   standard errors of every replication. With 'Cost' (the cost
%   coefficient must not be random) out.wtp holds minus the ratio of the
%   median of every other coefficient to the cost coefficient: the median
%   willingness to pay, and for a normal, uniform or triangular coefficient
%   also the mean.
%
%   See also dce_design, dce_evaluate, dce_update, dce_report.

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
addParameter(p, 'Estimate', 'mnl');
addParameter(p, 'Draws', []);
addParameter(p, 'StartValues', '');
addParameter(p, 'Parallel', 'auto');
addParameter(p, 'Verbose', 1);
parse(p, varargin{:});
q = p.Results;
q.Estimate = textValue(q.Estimate, 'Estimate', {'mnl', 'mxl', 'auto'}, 'estimate');
startGiven = ~isempty(q.StartValues);
if ~startGiven
    q.StartValues = 'truth';
end
q.StartValues = textValue(q.StartValues, 'StartValues', {'truth', 'mnl'}, 'start');
if strcmp(q.Estimate, 'mnl') && (~isempty(q.Draws) || startGiven)
    dd_err('simulate:estimate', ['Options Draws and StartValues belong to the estimation of the mixed logit. ' ...
        'Add ''Estimate'', ''mxl'' (or ''auto''), or leave them out.']);
end
if ~isempty(q.Draws) && ~(isnumeric(q.Draws) && isscalar(q.Draws) && isreal(q.Draws) && isfinite(q.Draws) && q.Draws >= 16 && q.Draws == round(q.Draws))
    dd_err('simulate:draws', 'Option Draws must be a whole number of at least 16.');
end
if isstring(q.Parallel) && isscalar(q.Parallel)
    q.Parallel = char(q.Parallel);
end
if ischar(q.Parallel)
    q.Parallel = lower(q.Parallel);
    if ~any(strcmp(q.Parallel, {'auto', 'on', 'off'}))
        dd_err('simulate:parallel', 'Option Parallel must be ''auto'', true or false.');
    end
elseif (islogical(q.Parallel) || isnumeric(q.Parallel)) && isscalar(q.Parallel)
    q.Parallel = logical(q.Parallel);
else
    dd_err('simulate:parallel', 'Option Parallel must be ''auto'', true or false.');
end
if isempty(result)
    result = dce_evaluate(spec, design, 'Verbose', 0, 'EvalNoiseReps', 0, 'MxlCheck', 'off');       % neither the noise of a panel criterion nor the check of a mixed logit is used here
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
mixed = ~strcmp(Mt.type, 'mnl');
estMXL = strcmp(q.Estimate, 'mxl') || (strcmp(q.Estimate, 'auto') && mixed);
if estMXL && ~mixed
    dd_err('simulate:estimate', ['Estimate = ''mxl'' needs a model of type rp or rppanel, and model %s is a multinomial logit. ' ...
        'Use ''auto'' or ''mnl'', or choose another model with option Model.'], Mt.name);
end
nDraws = q.Draws;
if isempty(nDraws)
    nDraws = max(1000, 500 * Mt.Pr);        % the integration error grows with the number of random coefficients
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
notes = {};
if mixed && ~estMXL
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
isConst = cellfun(@(nm) any(strcmp(nm, Mm.constantNames)), Mm.parBase(:));

if ic > 0
    rc = Mm.reg(cellfun(@(ix) any(ix == ic), {Mm.reg.idx}));
    tc = find(Mm.tPar == ic & Mm.tNF == 1);
    if isConst(ic) || ~strcmp(rc.coding, 'linear') || isempty(tc) || any(Mm.tNF(Mm.tPar == ic) > 1) || ...
            numel(unique(C.colAttr(Mm.tCol(tc, 1)))) ~= 1 || any(Mm.tConst(tc) ~= 1) || truth(ic) >= 0
        error('dce:simulate:cost', ['Option Cost must name the linear coefficient of one cost attribute that is negative at the true values and is ' ...
            'not part of an interaction; %s is not. A willingness to pay from another specification needs its own contrast.'], Mm.parNames{ic});
    end
    if estMXL && Mt.rdist(ic) > 0
        dd_err('simulate:cost', ['With Estimate = ''mxl'' the cost coefficient must not be random: the ratio of two random coefficients has no simple ' ...
            'mean or median, so the ratio of their parameters is not a willingness to pay. %s is random in model %s. Leave Cost out, or use a ' ...
            'model with a fixed cost coefficient.'], Mm.parNames{ic}, Mt.name);
    end
    if estMXL
        notes{end + 1} = ['WTP here is minus the ratio of the median of a coefficient to the cost coefficient, per unit of its regressor (for a dummy coded ' ...
            'level: against the base level). It is the median willingness to pay in the population and, for a normal, uniform or triangular ' ...
            'coefficient, also the mean. The quantiles describe these estimates across simulated surveys, not the distribution of individual WTP.'];
    else
        notes{end + 1} = ['WTP here is minus the ratio of a coefficient to the cost coefficient, per unit of its regressor (for a dummy coded level: against ' ...
            'the base level). The quantiles describe the estimates across simulated surveys, not the distribution of individual WTP.'];
    end
    multi = any(arrayfun(@(j) numel(unique(Mm.tPar(Mm.tAlt == j))) < nnz(Mm.tAlt == j), 1:J));
    if any(Mm.tNF > 1) || multi || any(strcmp({Mm.reg.coding}, 'effects'))
        notes{end + 1} = ['The model has interactions, effects coding or a coefficient in several terms. The ratio of an effects coded level is relative ' ...
            'to the mean of the levels; the ratio of a main effect is the WTP where the interacting variable is zero; the ratio of an interaction term ' ...
            'is the change of that WTP. If the cost attribute itself enters an interaction with another coefficient, the cost coefficient is not the ' ...
            'whole marginal utility of cost and the ratios are not WTP.'];
    end
end
data = [];
estimation = [];
if ~estMXL
    names = Mm.parNames(:);
    truthV = truth;
    nPar = P;
    est = nan(P, R);
    se = nan(P, R);
    conv = false(1, R);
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
else
    % the mixed logit that generated the choices, by maximum simulated likelihood
    names = Mt.thNames(:);
    th0 = [Mt.b0; Mt.s0(Mt.ridx)];
    truthV = [Mt.b0; abs(Mt.s0(Mt.ridx))];
    nPar = Mt.Pt;
    Cg = C;
    if ~isempty(q.Truth)
        Cg = Ct;
    end
    oe = dd_options(es);
    % The predicted standard errors are those of the result that was passed: its settings of the integration,
    % also where they were options of the call that made it and are not in the specification (a result of an
    % earlier version has them only after a search, in search.options; otherwise the defaults are used).
    used = struct();
    if isfield(result, 'evaluationOptions') && isstruct(result.evaluationOptions)
        used = result.evaluationOptions;
    elseif isfield(result, 'search') && isstruct(result.search) && isfield(result.search, 'options')
        used = result.search.options;
    end
    for key = {'DrawType', 'EvalRandomDraws', 'EvalPanelDraws', 'EvalPanelRespondents', 'PanelIntegration', 'PanelExactMax'}
        if isfield(used, key{1}), oe.(key{1}) = used.(key{1}); end
    end
    if isfield(result, 'seed') && ~isempty(result.seed)
        oe.Seed = result.seed;              % the draws behind the standard errors of the result
    end
    [pred, predHow] = predictedMixed(Cg, m, X, blocks, nPer, nTask, oe);
    K = dd_mxlsetup(Cg, m, X, blocks, nPer, nDraws, q.Seed, oe.DrawType);
    panel = strcmp(Mt.type, 'rppanel');
    nW = poolWorkers(q.Parallel);
    est = nan(nPar, R);
    se = nan(nPar, R);
    conv = false(1, R);
    why = repmat({''}, 1, R);
    essR = nan(1, R);
    evalsR = nan(1, R);
    % The choices are simulated one replication after another from one stream,
    % as for the multinomial logit, whether or not a pool is used; only the
    % estimation runs in parallel. A batch holds what memory allows.
    batch = 1;
    if nW > 0
        batch = max(1, min(R, floor(4e8 / (8 * N * max(accumarray(blocks, 1))))));
    end
    tFit = tic;
    r0 = 0;
    while r0 < R
        nb = min(batch, R - r0);
        Yb = cell(1, nb);
        S0 = repmat(th0, 1, nb);
        for i = 1:nb
            first = q.Data && r0 + i == 1;
            [cnt, chosen] = simulate(Mt, X, blocks, nPer, rs, panel || first);
            if first
                data = longData(C, result, chosen, nPer, blocks);
            end
            if panel
                Yb{i} = chosen;
            else
                Yb{i} = cnt;
            end
            if strcmp(q.StartValues, 'mnl')
                S0(:, i) = mnlStart(Mt, Xt, cnt, nTask, truth);
            end
        end
        thb = nan(nPar, nb);
        seb = nan(nPar, nb);
        okb = false(1, nb);
        whyb = cell(1, nb);
        essb = nan(1, nb);
        evb = nan(1, nb);
        parfor (i = 1:nb, nW)
            [thi, Vi, okb(i), fi] = dd_mxlfit(Mt, K, Yb{i}, S0(:, i));
            thb(:, i) = thi;
            seb(:, i) = sqrt(max(diag(Vi), 0));
            whyb{i} = fi.reason;
            essb(i) = fi.ess;
            evb(i) = fi.evaluations;
        end
        idx = r0 + (1:nb);
        est(:, idx) = thb;
        se(:, idx) = seb;
        conv(idx) = okb;
        why(idx) = whyb;
        essR(idx) = essb;
        evalsR(idx) = evb;
        r0 = r0 + nb;
    end
    secFit = toc(tFit);
    est(Mt.P + 1:end, :) = abs(est(Mt.P + 1:end, :));      % either sign of a spread is the same model; the standard error is that of the estimate found
    estimation = struct('method', 'maximum simulated likelihood', 'draws', nDraws, 'drawSets', K.sets, 'drawType', oe.DrawType, ...
        'startValues', q.StartValues, 'parallelWorkers', nW, 'seconds', secFit, 'evaluations', mean(evalsR, 'omitnan'), ...
        'effectiveDraws', NaN, 'failures', struct(), 'spreadAtZero', table(), 'predictedFrom', predHow);
end
okc = conv & all(isfinite(est) & isfinite(se) & se > 0, 1);
E = est(:, okc);
SEs = se(:, okc);
tr = E ./ SEs;
cover = mean(abs(E - truthV) <= 1.96 * SEs, 2);
if mixed && ~estMXL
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
bias = 100 * (mean(E, 2) - truthV) ./ abs(truthV);
bias(truthV == 0) = NaN;
if mixed && ~estMXL, bias(:) = NaN; pred(:) = NaN; end
sd = std(E, 0, 2);
if nnz(okc) < 2, sd = nan(nPar, 1); end
out.parameters = table(names, truthV, mean(E, 2), bias, sd, mean(SEs, 2), pred, ...
    mean(abs(tr) > 1.96, 2), cover, 'VariableNames', {'Parameter', 'Truth', 'MeanEstimate', 'BiasPct', 'EmpiricalSD', 'MeanSE', 'PredictedSE', 'Power', 'Coverage'});
out.wtp = table();
if ic > 0
    others = find(~isConst & (1:P)' ~= ic);
    if estMXL
        Em = dd_beta0(Mt, E(1:P, :));           % the median coefficient of every replication
        W = -Em(others, :) ./ E(ic, :);
    else
        W = -E(others, :) ./ E(ic, :);
    end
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
if estMXL
    [estimation, notes] = mxlNotes(estimation, notes, Mt, K, N, okc, why, essR, E, truthV);
elseif out.converged < 1
    notes{end + 1} = 'Reported rates and quantiles condition on successful fits. Check the convergence rate.';
    notes{end + 1} = sprintf(['In %.0f%% of the replications the multinomial logit could not be estimated (a coefficient not identified by the choices ' ...
        'of %d respondents, as a rule because an alternative or a level was hardly ever chosen).'], 100 * (1 - out.converged), N);
end
weak = out.parameters.Power < 0.8 & truthV ~= 0;
if any(weak) && (~mixed || estMXL)
    notes{end + 1} = sprintf('With %d respondents the power is below 80%% for %s.', N, strjoin(names(weak), ', '));
end
out.notes = notes(:);
out.data = data;
out.estimated = ternary(estMXL, 'mxl', 'mnl');
if estMXL
    est(:, ~okc) = NaN;
    se(:, ~okc) = NaN;
    estimation.estimates = est;                 % one column per replication, NaN where it was not estimated
    estimation.standardErrors = se;
    out.estimation = estimation;
end
if q.Verbose >= 1
    if estMXL
        fprintf(['\nSimulation of design "%s": model %s (%s) estimated by maximum simulated likelihood with %d draws, %d respondents (%s per block), ' ...
            '%d replications, %.0f%% estimated\n'], result.name, Mm.name, Mt.type, nDraws, N, strtrim(sprintf('%d ', nPer)), R, 100 * out.converged);
    else
        fprintf('\nSimulation of design "%s": model %s, %d respondents (%s per block), %d replications, %.0f%% estimated\n', ...
            result.name, Mm.name, N, strtrim(sprintf('%d ', nPer)), R, 100 * out.converged);
    end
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
    m = find(strcmp(char(which), {C.model.name}));
    if numel(m) > 1
        error('dce:simulate:model', 'The specification has %d models called ''%s'' (models %s). Give Model the number of the one that is meant.', ...
            numel(m), char(which), strjoin(arrayfun(@(k) sprintf('%d', k), m, 'UniformOutput', false), ', '));
    end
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
    resp = repelem(id0 + (1:n)', T * J, 1);          % columns, also for one respondent or one task
    task = repmat(repelem(rows(:), J, 1), n, 1);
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

% ---- estimation of the mixed logit ---------------------------------------------
function v = textValue(v, name, allowed, id)
if isstring(v) && isscalar(v)
    v = char(v);
end
if ~(ischar(v) && isrow(v)) || ~any(strcmpi(v, allowed))
    dd_err(['simulate:' id], 'Option %s must be %s or ''%s''.', name, strjoin(strcat('''', allowed(1:end - 1), ''''), ', '), allowed{end});
end
v = lower(v);
end

function nW = poolWorkers(par)
% Workers for the estimation: those of an open pool ('auto'), of a pool
% opened now (true), or none.
nW = 0;
if isequal(par, true) || (ischar(par) && strcmp(par, 'on'))
    if exist('gcp', 'file') ~= 2
        dd_err('simulate:parallel', 'Parallel = true needs the Parallel Computing Toolbox. Leave Parallel at ''auto'' or set it to false.');
    end
    p = gcp();
    nW = p.NumWorkers;
elseif ischar(par) && strcmp(par, 'auto')
    try
        p = gcp('nocreate');
        if ~isempty(p)
            nW = p.NumWorkers;
        end
    catch
    end
end
end

function th = mnlStart(Mt, Xt, cnt, nTask, truth)
% Starting values from the multinomial logit of the same choices: its
% coefficients as the means (for a lognormal coefficient the logarithm, if
% the sign fits) and half their size as the spreads. Where the multinomial
% logit cannot be estimated, the true values.
th = [Mt.b0; Mt.s0(Mt.ridx)];
[bh, ~, ok] = mnl(Xt, cnt, nTask, truth);
if ~ok
    return
end
mu = bh;
sg = zeros(Mt.Pr, 1);
for i = 1:Mt.Pr
    p = Mt.ridx(i);
    if Mt.rdist(p) == 2
        v = Mt.rsign(p) * bh(p);
        if v > 0
            mu(p) = log(v);
        else
            mu(p) = Mt.b0(p);
        end
        sg(i) = 0.5;
    else
        sg(i) = max(0.5 * abs(bh(p)), 0.1 / Mt.xs(p));
    end
end
th = [mu; sg];
end

function [pred, how] = predictedMixed(Cg, m, X, blocks, nPer, nTask, o)
% Standard errors that the information matrix of the mixed logit promises at
% the true values for these respondents. The information is the one of
% dce_evaluate (dd_measures at the prior means, with the same draws), added
% up with the number of respondents of every block, which need not be equal.
Cf = Cg;
for i = 1:Cf.M
    Cf.model(i).stat = 'fixed';
end
Mt = Cf.model(m);
nIS = o.EvalPanelDraws * strcmp(o.PanelIntegration, 'importance');
d = dd_draws(Cf, 1, o.EvalRandomDraws, o.Seed + 1, o.DrawType, o.EvalPanelRespondents, nIS);
d = d(m);
d.fill = true;
if strcmp(Mt.type, 'rp')
    I = sum(dd_rowinfo(Mt, X, d) .* reshape(nTask, 1, 1, []), 3);
    how = sprintf('%d draws per choice', o.EvalRandomDraws);
else
    I = zeros(Mt.Pt);
    Ip = zeros(Mt.Pt);
    used = cell(1, numel(nPer));
    corrected = false;
    for b = 1:numel(nPer)
        [Ib, used{b}, dg] = dd_panelinfo(Mt, X(:, :, blocks == b), d, 1, o.PanelExactMax);
        I = I + nPer(b) * Ib;
        if ~isempty(dg)
            Ip = Ip + nPer(b) * dg.pooled;
            corrected = true;
        end
    end
    % as in dd_designinfo: the noise-corrected estimate is a difference and can fail to be positive definite
    if corrected && ~isfinite(dd_logdet(I, Mt.xs)) && isfinite(dd_logdet(Ip, Mt.xs))
        I = Ip;
    end
    if all(strcmp(used, 'exact'))
        how = 'all choice sequences of a block';
    else
        how = sprintf('%d simulated respondents', size(d.etaSim, 2));
    end
end
pred = nan(Mt.Pt, 1);
if isfinite(dd_logdet(I, Mt.xs))
    if rcond(I) > eps
        Om = inv(I);
    else
        unit = Mt.xs * Mt.xs';
        Om = inv(I ./ unit) ./ unit;
    end
    pred = sqrt(max(diag(Om), 0));
end
end

function [estimation, notes] = mxlNotes(estimation, notes, Mt, K, N, okc, why, essR, E, truthV)
% What the estimation of the mixed logit did, in words and in out.estimation.
panel = strcmp(Mt.type, 'rppanel');
if panel
    kind = 'panel mixed logit';
    per = 'per respondent';
    if K.sets > 1
        per = sprintf('per respondent, in %d sets that the respondents of a block take in turn', K.sets);
    end
else
    kind = 'cross-sectional mixed logit';
    per = 'per choice';
end
ln = '';
if any(Mt.rdist == 2)
    ln = '; for a lognormal coefficient they are the mean and the spread of the underlying normal';
end
desc = sprintf(['The choices come from the %s %s, and the same model was estimated in every replication by maximum simulated likelihood: %d quasi-random ' ...
    'draws (%s) %s, the same in all replications; starting values: %s. The rows are the means and, as sd(.), the spreads of the random ' ...
    'coefficients in absolute value%s. MeanSE comes from the inverse of the observed Hessian, PredictedSE from the information matrix of this ' ...
    'model at the true values (%s) for the respondents of this simulation. The power of a spread is the share of replications in which its ' ...
    't-ratio exceeds 1.96; zero is the edge of the parameter space, where a t-ratio does not have its usual distribution, so read it as a guide.'], ...
    kind, Mt.name, K.draws, estimation.drawType, per, ...
    ternary(strcmp(estimation.startValues, 'truth'), 'the true values', 'the multinomial logit of the same choices'), ln, estimation.predictedFrom);
notes = [{desc} notes];

% why replications were not estimated
reasons = {'iterations', 'linesearch', 'hessian', 'diverged', 'start'};
words = {'no convergence within the iterations', 'no step that improves the likelihood', 'a Hessian that is not positive definite', ...
    'estimates that run away', 'no finite likelihood at the starting values'};
fail = struct();
parts = {};
for i = 1:numel(reasons)
    fail.(reasons{i}) = nnz(strcmp(why, reasons{i}) & ~okc);
    if fail.(reasons{i}) > 0
        parts{end + 1} = sprintf('%d with %s', fail.(reasons{i}), words{i}); %#ok<AGROW>
    end
end
estimation.failures = fail;
if any(~okc)
    notes{end + 1} = sprintf(['In %.0f%% of the replications the mixed logit could not be estimated: no maximum of the simulated likelihood was found ' ...
        '(%s). With few respondents the choices can hold too little on the spreads. Reported means, rates and quantiles condition on the ' ...
        'replications that were estimated.'], 100 * mean(~okc), strjoin(parts, ', '));
end

% spreads that came out at zero: below 1% of the value that moves utility by one at the largest level of the attribute
isd = Mt.P + (1:Mt.Pr)';
atZero = nan(Mt.Pr, 1);
if any(okc)
    atZero = mean(E(isd, :) .* Mt.xs(isd) < 0.01, 2);
end
estimation.spreadAtZero = table(Mt.thNames(isd)', atZero, 'VariableNames', {'Parameter', 'Share'});
hit = find(atZero > 0 & truthV(isd) > 0);
if ~isempty(hit)
    lst = arrayfun(@(i) sprintf('%s in %.0f%%', Mt.thNames{isd(i)}, 100 * atZero(i)), hit, 'UniformOutput', false);
    notes{end + 1} = sprintf(['Spreads estimated at zero (share of the estimated replications; zero means below 0.01 in units of utility at the ' ...
        'largest level of the attribute): %s. The choices of %d respondents then show no heterogeneity in that coefficient although it is ' ...
        'there. These replications are kept: they are what such a survey can return, they pull the mean estimate of the spread down, and a ' ...
        'standard error at zero is not reliable.'], strjoin(lst, ', '), N);
end

% few effective draws: the simulated likelihood is then a poor approximation
estimation.effectiveDraws = mean(essR(okc), 'omitnan');
if panel && isfinite(estimation.effectiveDraws) && estimation.effectiveDraws < 200
    notes{end + 1} = sprintf(['On average only %.0f of the %d draws carry weight in the probability of a respondent''s choices. With fewer than ' ...
        'about 200 the estimates can differ from the exact maximum likelihood estimates by a noticeable part of a standard error: repeat with ' ...
        'more draws (option Draws) and compare.'], estimation.effectiveDraws, K.draws);
end
end
