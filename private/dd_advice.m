function adv = dd_advice(C, result)
%DD_ADVICE Remarks on a specification and, when given, on its design. Internal.
%   adv is a struct array with fields
%     topic  'size', 'rows', 'blocks', 'priors', 'constraints', 'parameters',
%            'search' or 'efficiency'
%     level  'info' (a fact worth knowing), 'suggestion' (something that could
%            be done better) or 'warning' (something that is likely wrong)
%     text   one or two sentences, with the numbers they rest on
%   Everything is computed from the specification and the design; nothing is
%   a general rule of thumb without a number behind it.

if nargin < 2
    result = [];
end
adv = struct('topic', {}, 'level', {}, 'text', {});
S = C.S;
J = C.J;
K = C.K;
B = C.B;
M1 = C.model(1);
Pmax = max([C.model.Pt]);

% ---- size of the problem ------------------------------------------------------
nTasks = prod(C.L);
rs = RandStream('mt19937ar', 'Seed', 4711);
enumerable = nTasks <= 2e5;
if enumerable
    g = cell(1, K);
    for k = 1:K
        g{k} = 1:C.L(k);
    end
    [g{:}] = ndgrid(g{:});
    Dall = cell2mat(cellfun(@(v) v(:), g, 'UniformOutput', false));
    ok = dd_rowok(C, Dall);
    feasShare = mean(ok);
    Dfeas = Dall(ok, :);
    nFeas = size(Dfeas, 1);
    if C.unique && numel(C.mirrorPairs) <= 1
        % with one pair of interchangeable alternatives a task and its mirror image count once; with several
        % pairs the count of dd_dups is too small (see dd_precheck), and every feasible task is counted
        nFeas = nFeas - nnz(dd_dups(C, Dfeas));
    end
else
    Dr = zeros(4000, K);
    for k = 1:K
        Dr(:, k) = randi(rs, C.L(k), 4000, 1);
    end
    feasShare = mean(dd_rowok(C, Dr));
    nFeas = feasShare * nTasks;
    Dfeas = [];
end
% number of designs: sets of S feasible tasks (an upper bound when level
% frequencies are restricted), with repeated tasks where they are allowed
o = dd_options(C.spec);
again = ~C.unique * (S - 1);
log10designs = log10sets(nFeas + again, S);
% the sets that Method 'exhaustive' has to list: there both mirror images of a task count
log10listed = Inf;
if enumerable
    log10listed = log10sets(size(Dfeas, 1) + again, S);
end
rate = evaluationRate(C);
if M1.isBayes && ~strcmp(M1.stat, 'fixed')
    rate = rate / o.BayesDraws;
end
log10years = log10designs - log10(rate) - log10(3600 * 24 * 365);
if ~isfinite(log10designs)
    adv = add(adv, 'size', 'warning', sprintf('%s possible choice tasks, %s of them feasible and distinct: fewer than the %d rows of the design.', ...
        big(nTasks), big(nFeas), S));
elseif log10listed <= log10(o.ExhaustiveMax)
    adv = add(adv, 'size', 'suggestion', sprintf(['There are %s feasible choice tasks and about %s possible designs. That is few enough to evaluate ' ...
        'every one (about %s): dce_design(spec, ''Method'', ''exhaustive'') returns the global optimum.'], ...
        big(nFeas), big(10^log10designs), duration(10^log10listed / rate)));
elseif log10designs <= log10(o.ExhaustiveMax)
    adv = add(adv, 'size', 'info', sprintf(['There are %s feasible choice tasks and about %s possible designs. Method ''exhaustive'' counts both mirror images ' ...
        'of a task and would have to list about %s sets of tasks, more than its limit (option ExhaustiveMax, %s), so the search improves designs ' ...
        'step by step from several random starts.'], big(nFeas), big(10^log10designs), big10(log10listed), big(o.ExhaustiveMax)));
else
    adv = add(adv, 'size', 'info', sprintf(['%s possible choice tasks, %s of them feasible (%s); about 10^%.0f possible designs. ' ...
        'Evaluating every design at about %s per second would take %s, so the search improves designs step by step from several random starts.'], ...
        big(nTasks), big(nFeas), dd_pct(feasShare), log10designs, big(rate), longDuration(log10years)));
end

% ---- rows ------------------------------------------------------------------------
obs = S * (J - 1);
if obs < 2 * Pmax
    adv = add(adv, 'rows', 'suggestion', sprintf(['%d rows with %d alternatives give %d independent choice observations for %d parameters ' ...
        '(ratio %.1f). With a ratio below 2 the design depends strongly on the priors; %d rows or more would give a ratio of 2.'], ...
        S, J, obs, Pmax, obs / Pmax, ceil(2 * Pmax / (J - 1))));
end
Lu = unique(C.L);
lcmAll = 1;
for l = Lu
    lcmAll = lcm(lcmAll, l);
end
strictCols = cellfun(@(a, b) all(b - a <= 1), C.lo, C.hi);
unbal = find(mod(S, C.L) ~= 0 & strictCols);
if ~isempty(unbal)
    lowS = floor(S / lcmAll) * lcmAll;
    highS = ceil(S / lcmAll) * lcmAll;
    opts = unique([lowS highS]);
    opts = opts(opts >= ceil(Pmax / (J - 1)) & opts > 0);
    adv = add(adv, 'rows', 'suggestion', sprintf(['%d rows cannot balance attributes with %s levels exactly (%s): their levels appear ' ...
        'unequally often. Exact balance of all attributes needs a multiple of %d rows%s.'], S, ...
        strjoin(arrayfun(@num2str, unique(C.L(unbal)), 'UniformOutput', false), ' and '), ...
        strjoin(unique(C.colAttr(unbal), 'stable'), ', '), lcmAll, ...
        ternary(isempty(opts), '', sprintf(' (nearest: %s)', strjoin(arrayfun(@num2str, opts, 'UniformOutput', false), ' or ')))));
end
few = find(S ./ C.L < 2);
if ~isempty(few)
    adv = add(adv, 'rows', 'warning', sprintf('Each level of %s appears fewer than twice in %d rows; its effects rest on single choice tasks.', ...
        strjoin(unique(C.colAttr(few), 'stable'), ', '), S));
end

% ---- blocks ----------------------------------------------------------------------
if B > 1
    T = S / B;
    if T ~= round(T)
        adv = add(adv, 'blocks', 'suggestion', sprintf('%d rows do not divide into %d equal blocks; respondents will answer %d or %d tasks.', ...
            S, B, floor(T), ceil(T)));
    end
    Tf = floor(T);
    tooMany = find(C.L > Tf);
    if ~isempty(tooMany)
        adv = add(adv, 'blocks', 'warning', sprintf(['A block has %d tasks, but %s has more levels than that (%s): no block can show all of them ' ...
            'in one alternative. Fewer blocks (%s) would allow it.'], Tf, strjoin(unique(C.colAttr(tooMany), 'stable'), ', '), ...
            strjoin(arrayfun(@num2str, unique(C.L(tooMany)), 'UniformOutput', false), ', '), blockOptions(S, max(C.L), B)));
    else
        odd = find(mod(Tf, C.L) ~= 0);
        if ~isempty(odd) && T == Tf
            good = goodBlockCounts(S, C.L);
            adv = add(adv, 'blocks', 'suggestion', sprintf(['Blocks of %d tasks cannot show the levels of %s equally often (%s levels). ' ...
                '%s'], Tf, strjoin(unique(C.colAttr(odd), 'stable'), ', '), ...
                strjoin(arrayfun(@num2str, unique(C.L(odd)), 'UniformOutput', false), ' and '), ...
                ternary(isempty(good), 'No number of blocks of this design allows perfect balance within blocks; a different number of rows would.', ...
                sprintf('With %s block(s) every block could be perfectly balanced.', strjoin(arrayfun(@num2str, good, 'UniformOutput', false), ' or ')))));
        end
    end
    if T > 16
        adv = add(adv, 'blocks', 'suggestion', sprintf('Each respondent answers %g choice tasks; more blocks would shorten the task (%d blocks: %g tasks each).', ...
            T, 2 * B, T / 2));
    elseif T < 4
        adv = add(adv, 'blocks', 'suggestion', sprintf(['Each respondent answers only %g choice tasks. Fewer blocks would give more choices per respondent, ' ...
            'so fewer respondents for the same precision, and more information on preference heterogeneity in panel models.'], T));
    end
end

% ---- priors ----------------------------------------------------------------------
for m = 1:C.M
    Mm = C.model(m);
    if all(dd_beta0(Mm) == 0) && (strcmp(Mm.stat, 'fixed') || ~any(Mm.bdist > 0))
        adv = add(adv, 'priors', 'warning', sprintf(['Model %s: all priors are zero. The design is then optimal only if no attribute matters ' ...
            '(all alternatives equally likely), and dominated alternatives cannot be detected. Even rough priors with the right signs help.'], Mm.name));
    end
    ib = find(Mm.bdist > 0 & Mm.rdist ~= 2);       % the sign of a lognormal coefficient does not depend on its prior
    wrong = zeros(size(ib));
    for q = 1:numel(ib)
        pa = Mm.ba(ib(q));
        pb = Mm.bb(ib(q));
        if Mm.bdist(ib(q)) == 1        % normal with mean pa and standard deviation pb
            wrong(q) = 0.5 * erfc(abs(pa) / pb / sqrt(2));
        else                           % uniform between pa and pb
            wrong(q) = max(0, min(-pa, pb)) / (pb - pa);
        end
    end
    hit = wrong > 0.10;
    if any(hit)
        txt = arrayfun(@(q) sprintf('%s (%.0f%%)', Mm.parNames{ib(q)}, 100 * wrong(q)), find(hit), 'UniformOutput', false);
        adv = add(adv, 'priors', 'info', sprintf(['Model %s: the Bayesian priors put more than 10%% probability on the opposite sign for %s. ' ...
            'The design then hedges between both directions for these coefficients, at some cost if the sign is in fact known.'], Mm.name, strjoin(txt, ', ')));
    end
    % ---- size and sign of the priors against the levels they multiply
    b = dd_beta0(Mm);
    [lo, hi, names] = dd_regrange(C, Mm);
    eff = abs(b(:)) .* (hi(:) - lo(:));
    tooBig = find(eff > 6);
    if ~isempty(tooBig)
        txt = arrayfun(@(p) sprintf('%s (prior %.4g x range %.4g to %.4g = %.1f)', Mm.parNames{p}, b(p), lo(p), hi(p), eff(p)), tooBig, 'UniformOutput', false);
        adv = add(adv, 'priors', 'warning', sprintf(['Model %s: the prior of %s moves utility by more than 6 between the lowest and the highest value ' ...
            'of its regressor considered in isolation. Constraints and other terms may offset it. Check the units: is the prior per unit of the ' ...
            'attribute as it is coded here (per 1, not per 10 or 100; per zloty, not per thousand)?'], Mm.name, strjoin(txt, ', ')));
    end
    nz = eff(b ~= 0 & (hi(:) - lo(:)) > 0);
    if ~isempty(nz) && max(nz) < 0.05
        adv = add(adv, 'priors', 'suggestion', sprintf(['Model %s: no prior moves utility by more than %.2g over the whole range of its attribute, so all ' ...
            'alternatives are almost equally likely and the design is close to one for zero priors. If the coefficients are expected to be ' ...
            'larger, check their units (per unit of the attribute as coded here).'], Mm.name, max(nz)));
    end
    costly = dd_costnames();
    wrongSign = {};
    for p = 1:Mm.P
        isLinear = strcmp(Mm.reg(cellfun(@(ix) any(ix == p), {Mm.reg.idx})).coding, 'linear');
        tok = regexp(lower(names{p}), '[a-z]+', 'match');
        if isLinear && all(Mm.tNF(Mm.tPar == p) <= 1) && ~isempty(intersect(tok, costly)) && b(p) > 0 && hi(p) > lo(p)
            wrongSign{end + 1} = sprintf('%s (%.4g)', Mm.parNames{p}, b(p)); %#ok<AGROW>
        end
    end
    if ~isempty(wrongSign)
        adv = add(adv, 'priors', 'warning', sprintf(['Model %s: the prior of %s is positive, so a higher cost would make an alternative more attractive ' ...
            '(unless an interaction offsets it). A cost coefficient is normally negative: check the pilot estimates and the coding before changing it. ' ...
            'If it is a sign error, the dominance check and the design are wrong with it.'], ...
            Mm.name, strjoin(wrongSign, ', ')));
    end
    % ---- willingness to pay: an unweighted C-error over ratios of very different size
    W = Mm.wtp;
    if strcmp(Mm.crit, 'c') && ~W.weighted && numel(W.num) > 1
        val = abs(b(W.num(:)) / b(W.cost));
        [vmax, imax] = max(val);
        val(val == 0) = Inf;
        [vmin, imin] = min(val);
        if vmax > 10 * vmin
            adv = add(adv, 'priors', 'suggestion', sprintf(['Model %s is optimised for the C-error without weights, and its ratios at the prior means differ by a factor ' ...
                'of %.0f in absolute size (%s: %.4g; %s: %.4g). The C-error is a sum of variances in squared units of the cost attribute, so the largest ratios ' ...
                'decide and the design can make the small ones less precise. wtp.weights = ''relative'' weights every ratio by 1 / value^2: the criterion is ' ...
                'then the sum of the squared relative standard errors of the ratios.'], Mm.name, vmax / vmin, Mm.parNames{W.num(imax)}, vmax, Mm.parNames{W.num(imin)}, vmin));
        end
    end
end
% ---- coefficients that no design can tell apart
idn = dd_identify(C);
for i = 1:numel(idn)
    adv = add(adv, 'parameters', 'warning', idn{i});
end
if ~C.constantsIn && ~isempty(C.constantNames)
    adv = add(adv, 'parameters', 'info', sprintf(['The constants (%s) are estimated but do not count in the criterion (spec.constants = false). ' ...
        'The design then pays no attention to how precisely they are estimated; this is Ngene''s default, not this toolbox''s.'], strjoin(C.constantNames, ', ')));
end

% ---- constraints -----------------------------------------------------------------
if feasShare < 0.25
    adv = add(adv, 'constraints', 'info', sprintf(['The constraints exclude %s of all possible choice tasks. Exact level balance is then hard to ' ...
        'combine with efficiency; spec.frequency with a minimum and a maximum count gives the search room.'], dd_pct(1 - feasShare)));
end
if nFeas < 3 * S
    adv = add(adv, 'constraints', 'warning', sprintf(['Only about %s distinct feasible choice tasks exist for a design of %d rows, so the design uses a ' ...
        'large part of them and has little to choose from.'], big(nFeas), S));
end

if isempty(result)
    return
end

% ---- parameters ------------------------------------------------------------------
for m = 1:numel(result.models)
    r = result.models(m);
    if ~r.identified
        % a prior in the wrong unit makes choices certain: say so, with the size and the task
        why = dd_certain(C.model(m), result.levels);
        adv = add(adv, 'parameters', 'warning', strtrim(sprintf('Model %s is not identified by this design at the prior means. %s', r.name, why)));
        continue
    end
    if ~isempty(r.bayes) && r.bayes.shareNotIdentified > 0
        adv = add(adv, 'parameters', 'warning', sprintf('Model %s is not identified for %s of the prior draws.', r.name, dd_pct(r.bayes.shareNotIdentified, 1)));
    end
    if isfield(r, 'panelIntegration') && ~isempty(r.panelIntegration)
        pg = r.panelIntegration;
        if strcmp(pg.integration, 'prior') && pg.tasks > 4 && C.model(m).Pr > 0
            adv = add(adv, 'parameters', 'warning', sprintf(['Model %s: the panel information was simulated with the same draws for all choice ' ...
                'sequences (PanelIntegration = ''prior''). With %d tasks per respondent this overstates the information, so the D-error and ' ...
                'the sample sizes are too low unless the number of draws is very large. The default, ''importance'', does not have this problem.'], r.name, pg.tasks));
        elseif strcmp(pg.integration, 'importance') && (pg.pooled || pg.noise > 0.05)
            adv = add(adv, 'parameters', 'suggestion', sprintf(['Model %s: the simulated panel information is noisy for this design ' ...
                '(simulation noise %.0f%% of the information%s). More EvalPanelDraws would make the reported D-error more exact.'], r.name, ...
                100 * max(pg.noise, 0), ternary(pg.pooled, '; the noise-corrected estimate was not positive definite', '')));
        end
    end
    % ---- a mean of the S-error or of the C-error over the prior draws as the criterion, when it rests on the draws nearest zero
    % (asked for with stat = 'mean': the default statistic of these two criteria is the median)
    if isfield(r, 'criterionName') && any(strcmp(r.criterionName, {'c', 's'})) && strcmp(r.stat, 'mean') && ~isempty(r.bayes)
        nm = [upper(r.criterionName) 'error'];
        bs = r.bayes.(nm);
        if ~isempty(bs) && bs.topShare > 0.2
            adv = add(adv, 'priors', 'warning', sprintf(['Model %s has the mean %s-error over the prior draws as its criterion, but %.0f%% of that mean comes from the ' ...
                'largest 1%% of the draws, those with a coefficient near zero (mean %.4g, median %.4g, at the prior means %.4g). A design for this mean is ' ...
                'tuned to those few draws and can be worse for typical values, and the mean itself changes with the draws. Set stat = ''median'' for this ' ...
                'model (the default), or use priors that stay away from zero, and search again.'], r.name, upper(r.criterionName), 100 * bs.topShare, bs.mean, bs.median, r.([nm 'Fixed'])));
        end
    end
    sest = r.Sestimate;
    sest(~r.inCriterion) = NaN;
    if any(isfinite(sest))
        [worst, iw] = max(sest);
        med = median(sest(isfinite(sest)));
        nb = max(result.blocks);
        each = ternary(nb > 1, sprintf(' answering %g tasks each', result.rows / nb), '');
        if nb > 1 && strcmp(r.type, 'rppanel') && strcmp(C.panelUnit, 'design')
            nb = 1;                % one replication is one respondent, and the information does not add up over blocks
            each = sprintf(' answering all %d rows', result.rows);
        end
        if worst > 5 * med && worst > 30
            med = median(sest(isfinite(sest) & (1:numel(sest))' ~= iw));
            adv = add(adv, 'parameters', 'info', sprintf(['Model %s: %s is the weakest parameter. A t-ratio of 1.96 needs about %.0f replications of the ' ...
                'design (%.0f respondents%s), against a median of %.0f for the other parameters. A wider range of its attribute, or a larger prior if it ' ...
                'was set cautiously, would change this.'], r.name, r.parameters{iw}, worst, worst * nb, each, med));
        else
            adv = add(adv, 'parameters', 'info', sprintf(['Model %s: a t-ratio of 1.96 for every parameter with a non-zero prior needs about %.0f replications ' ...
                'of the design, i.e. %.0f respondents%s (weakest: %s). This holds only if the priors are right.'], r.name, worst, worst * nb, ...
                each, r.parameters{iw}));
        end
    end
    if isfield(r, 'panelIntegration') && ~isempty(r.panelIntegration) && isfield(r.panelIntegration, 'repetitions') && ~isempty(r.panelIntegration.repetitions) && ...
            any(~isfinite(r.panelIntegration.repetitions.criterion))
        rp = r.panelIntegration.repetitions;
        adv = add(adv, 'parameters', 'warning', sprintf(['Model %s: %d of the %d evaluations of the simulated panel %s-error with independent draws ' ...
            'are not finite (with those draws the design does not identify the model), so the noise of the reported value cannot be given as a ' ...
            'number: it is larger than the spread of the other evaluations. The reported value is one draw from a distribution that includes ' ...
            'such failures. Use more draws (EvalPanelRespondents where choice sequences are simulated, EvalPanelDraws where all of them are ' ...
            'listed) before the value is compared with another, and check that the design identifies the model (rows, blocks, parameters).'], ...
            r.name, nnz(~isfinite(rp.criterion)), numel(rp.criterion), upper(r.criterionName)));
    end
    if isfield(r, 'panelIntegration') && ~isempty(r.panelIntegration) && isfield(r.panelIntegration, 'seMethod') && ...
            strcmp(r.panelIntegration.seMethod, 'repetitions') && r.panelIntegration.se > 0.01
        pg = r.panelIntegration;
        atMeans = '';
        more = 'EvalPanelRespondents where choice sequences are simulated, EvalPanelDraws where all of them are listed';
        if ~isempty(r.bayes)
            atMeans = sprintf(' At the prior means the figure is %.1f%%.', 100 * pg.seFixed);
            more = ['PanelBayesDraws for the prior draws, ' more];
        end
        adv = add(adv, 'parameters', 'warning', sprintf(['Model %s: the reported panel %s-error is simulated, and one evaluation of it has a relative standard deviation of %.1f%% ' ...
            '(the spread of %d evaluations of this design with independent draws; 95%% interval %.1f%% to %.1f%%).%s A difference of that order between two seeds, ' ...
            'or between two designs, says nothing by itself. Evaluate designs that are to be compared with the same Seed and the same numbers of draws: ' ...
            'designs that differ in a few levels then share nearly all of this noise. Designs with little in common share much less of it; to rank those, use more draws ' ...
            '(%s; panelIntegration.drawsPerSetByBlock shows what was used) or the mean over several seeds. More repetitions (EvalNoiseReps in dce_evaluate) ' ...
            'narrow the interval of the figure itself.'], ...
            r.name, upper(r.criterionName), 100 * pg.se, pg.repetitions.df + 1, 100 * pg.seInterval(1), 100 * pg.seInterval(2), atMeans, more));
    end
end
% ---- would the design also serve a mixed logit? (dd_mxlcheck; silent when all is well)
if isfield(result, 'mxlCheck') && ~isempty(result.mxlCheck) && result.models(1).identified
    mc = result.mxlCheck;
    remedy = 'list both models in models, the multinomial logit and a panel mixed logit (type ''rppanel'') with the spreads that you expect, with equal weights';
    guard = ~isempty(mc.guard);
    if ~mc.identified && ~isempty(mc.reason)
        adv = add(adv, 'parameters', ternary(guard, 'warning', 'suggestion'), sprintf(['Mixed logit check: no design of this size identifies a panel mixed logit with a ' ...
            'spread for every coefficient of an attribute of model %s: %s. If a mixed logit will be estimated, let respondents answer more tasks (fewer blocks, more ' ...
            'rows) or keep more coefficients fixed.'], mc.model, mc.reason));
    elseif ~mc.identified
        adv = add(adv, 'parameters', ternary(guard, 'warning', 'suggestion'), sprintf(['Mixed logit check: %s a panel mixed logit with a spread for every coefficient of ' ...
            'an attribute of model %s (no usable information on %s). If a mixed logit will be estimated, let respondents answer more tasks (fewer blocks, more rows) or ' ...
            'keep more coefficients fixed, and make the design for it: %s.%s'], ...
            ternary(guard, 'MxlCheck = ''guard'' found no final design of a start that identifies', 'this design does not identify'), mc.model, ...
            strjoin(mc.notIdentified, ', '), remedy, ternary(guard, ' The design returned is the best for the multinomial logit.', ...
            ' ''MxlCheck'', ''guard'' looks among the final designs of the starts for one that identifies it.')));
    elseif mc.ratioToMnl > 10 && mc.respondentsSpreads > 1000
        adv = add(adv, 'parameters', 'suggestion', sprintf(['Mixed logit check: a panel mixed logit is identified, but a t-ratio of 1.96 on every spread needs about %s ' ...
            'respondents (weakest: %s, for the spreads that the check assumes), against %s for the multinomial logit. A sample planned for the multinomial logit will ' ...
            'not show this heterogeneity. If a mixed logit will be estimated, make the design for it as well (%s), and plan more respondents or more tasks for each, or ' ...
            'keep this coefficient fixed: the design alone changes the number little.'], ...
            dd_people(mc.respondentsSpreads), mc.weakestSpread, dd_people(mc.respondentsMnl), remedy));
    end
end
% ---- designed alternatives that are no better than a fixed one (status quo) on any attribute
fixedAlt = find(~any(C.colIndex > 0, 2))';
designed = find(any(C.colIndex > 0, 1));              % attributes that vary in some alternative
fixedAlt = fixedAlt(arrayfun(@(j) isfield(C.fixed, C.altNames{j}) && all(isfield(C.fixed.(C.altNames{j}), C.attrNames(designed))), fixedAlt));   % with a level of each of them: a status quo, not an opt-out
dm = getfield0(C.spec, 'dominance');
domOff = isequal(dm, false) || ((ischar(dm) || (isstring(dm) && isscalar(dm))) && strcmpi(char(dm), 'off'));    % as dd_compile reads it
domList = iscell(dm) || (isstring(dm) && ~isscalar(dm));
if ~isempty(fixedAlt) && any(any(C.colIndex > 0, 2)) && ~domList && ~domOff
    try
        s2 = C.spec;
        s2.rows = size(result.levels, 1);
        s2.balance = 'none';
        if isfield(s2, 'frequency'), s2 = rmfield(s2, 'frequency'); end
        list = C.altNames(sort([find(any(C.colIndex > 0, 2))' fixedAlt]));
        s2.dominance = list;
        if max(result.blocks) > 1, s2.blocks = max(result.blocks); elseif isfield(s2, 'blocks'), s2 = rmfield(s2, 'blocks'); end
        C2 = dd_compile(s2, true, accumarray(result.blocks(:), 1));
        Cx = C;                               % only the comparisons with the fixed alternative
        Cx.rejectFun = {};
        Cx.requireFun = {};
        Cx.maxProb = [];
        Cx.dom = C2.dom(arrayfun(@(q) any(q.a == fixedAlt) || any(q.b == fixedAlt), C2.dom));
        [okx, whyx] = dd_rowok(Cx, result.levels);
        nDom = nnz(~okx & ismember(whyx, [3 4]));
        if nDom > 0
            adv = add(adv, 'constraints', 'suggestion', sprintf(['In %d of the %d tasks a designed alternative and %s are identical or one of them is at least as good as ' ...
                'the other on every attribute by the signs of the priors (as a rule a programme that only costs more). Whether such tasks belong in the survey is for ' ...
                'the researcher to decide: excluding them costs efficiency. spec.dominance = {%s} excludes them (it compares all pairs on the list in both directions; ' ...
                'for one direction only use reject). The constant of %s is not part of the comparison.'], nDom, size(result.levels, 1), strjoin(C.altNames(fixedAlt), ' or '), ...
                strjoin(cellfun(@(a) ['''' a ''''], list, 'UniformOutput', false), ', '), strjoin(C.altNames(fixedAlt), ', ')));
        end
    catch
    end
end
P = result.probabilities;
dom = mean(result.maxProbability > 0.9);
if dom > 0.1
    adv = add(adv, 'priors', 'suggestion', sprintf(['In %.0f%% of the tasks one alternative is chosen with probability above 0.9 at the prior means. ' ...
        'Such tasks tell little; spec.maxProb = 0.9 excludes them.'], 100 * dom));
end
[shareMax, jmax] = max(result.meanShare);
if shareMax > 0.7 && size(P, 2) > 2
    adv = add(adv, 'priors', 'warning', sprintf(['%s is predicted to be chosen in %.0f%% of all tasks. If that is not expected in the survey, ' ...
        'check its constant''s prior; if it is, most choices will carry little information on trade-offs.'], result.alternatives{jmax}, 100 * shareMax));
end

% ---- efficiency bound -------------------------------------------------------------
if enumerable && ~isempty(Dfeas) && size(Dfeas, 1) <= 5000 && strcmp(M1.type, 'mnl') && all(M1.eff) && strcmp(M1.crit, 'd') && result.models(1).identified
    bound = dBound(M1, Dfeas, S);
    eff = bound / result.models(1).DerrorFixed;
    if isfinite(eff) && eff > 0 && eff <= 1 + 1e-6
        adv = add(adv, 'efficiency', 'info', sprintf(['Model %s at the prior means: no design of %d feasible tasks can have a D-error below %.5g, even without ' ...
            'level balance or whole numbers of tasks. This design has %.5g, i.e. at least %.1f%% of the highest possible D-efficiency.'], ...
            M1.name, S, bound, result.models(1).DerrorFixed, 100 * min(eff, 1)));
    end
end

% ---- search -----------------------------------------------------------------------
if ~isempty(result.search) && isfield(result.search, 'startObjectives')
    s = result.search;
    % the starts that were developed further say how reliable the result is; the others stopped at their first local optimum
    ends = s.startObjectives;
    what = 'starts';
    if isfield(s, 'startKicks') && nnz(s.startKicks) >= 2
        ends = ends(s.startKicks > 0);
        what = 'best starts, which were developed further,';
    end
    best = min(ends);
    near = nnz(ends <= best * 1.01);
    nEnds = numel(ends);
    if isfield(s, 'method')
        adv = add(adv, 'search', 'info', sprintf('Search method: %s (%s).', methodName(s.method), s.methodReason));
    end
    if s.starts >= 3 && near < 2
        adv = add(adv, 'search', 'suggestion', sprintf(['Of the %d %s only one came within 1%% of the best objective ' ...
            '(range %.4g to %.4g). More rounds (''Kicks'') or starts (''Restarts'') may still find a better design.'], nEnds, what, best, max(ends)));
    elseif s.starts >= 3
        adv = add(adv, 'search', 'info', sprintf(['%d of the %d %s ended within 1%% of the best objective ' ...
            '(range %.4g to %.4g), so a longer search is unlikely to change the result much.'], near, nEnds, what, best, max(ends)));
    end
    if s.timedOut
        adv = add(adv, 'search', 'warning', 'The time limit stopped the search; the design is the best found until then.');
    end
end
if ~isempty(result.blocking) && isfield(result.blocking, 'absentAvoidable') && result.blocking.absentAvoidable > 0
    adv = add(adv, 'blocks', 'warning', sprintf('%d attribute level(s) never appear in some block although the block is large enough and the level occurs often enough.', result.blocking.absentAvoidable));
end
end

% =============================================================================
function adv = add(adv, topic, level, text)
adv(end + 1) = struct('topic', topic, 'level', level, 'text', text);
end

function v = getfield0(s, name)
% Field of a struct, [] when it is not there.
v = [];
if isfield(s, name)
    v = s.(name);
end
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end

function s = big(x)
if x < 1e4
    s = sprintf('%.0f', x);
elseif x < 1e6
    s = sprintf('%.0f thousand', x / 1e3);
elseif x < 1e9
    s = sprintf('%.1f million', x / 1e6);
elseif x < 1e12
    s = sprintf('%.1f billion', x / 1e9);
else
    s = sprintf('10^%.0f', log10(x));
end
end

function s = big10(l)
% The number 10^l (which can overflow) in words.
if l < 12
    s = big(10^l);
else
    s = sprintf('10^%.0f', l);
end
end

function l = log10sets(n, S)
% log10 of the number of sets of S out of n, factor by factor: a difference of
% gammaln values has no correct digit left when n is above about 1e15.
l = -Inf;
if n >= S
    l = sum(log10(n - (0:S - 1))) - gammaln(S + 1) / log(10);
end
end

function s = duration(sec)
if sec < 90
    s = sprintf('%.0f s', max(sec, 1));
elseif sec < 5400
    s = sprintf('%.0f min', sec / 60);
else
    s = sprintf('%.1f h', sec / 3600);
end
end

function s = longDuration(l)
% l is log10 of the number of years: 10^l itself can overflow.
years = 10^l;
if years < 1 / (365 * 24)
    s = ['about ' duration(years * 365 * 24 * 3600)];
elseif years < 1 / 365
    s = sprintf('about %.0f hours', years * 365 * 24);
elseif years < 1
    s = sprintf('about %.0f days', years * 365);
elseif years < 1000
    s = sprintf('about %.0f years', years);
else
    s = sprintf('about 10^%.0f years', l);
end
end

function rate = evaluationRate(C)
% Designs evaluated per second for model 1 at its prior means (order of magnitude).
Mm = C.model(1);
if ~strcmp(Mm.type, 'mnl')
    rate = 2e4;
    return
end
n = 2000;
rs = RandStream('mt19937ar', 'Seed', 1);
Dr = zeros(n, C.K);
for k = 1:C.K
    Dr(:, k) = randi(rs, C.L(k), n, 1);
end
d = struct('R', 1, 'B', Mm.b0);
I = dd_rowinfo(Mm, dd_X(Mm, Dr), d);
A = sum(I(:, :, 1:min(n, 4 * Mm.P), :), 3) + I;
% The fastest of five timings after a first call that is not timed: the first
% call also pays for loading the function, and on a busy computer single
% timings are several times too long, which moved the figure by powers of ten.
% Each timing repeats the call until a millisecond has passed.
f = dd_crit(A, Mm, 'd'); %#ok<NASGU>
el = Inf;
for i = 1:5
    reps = 0;
    t = tic;
    while true
        f = dd_crit(A, Mm, 'd'); %#ok<NASGU>
        reps = reps + 1;
        e = toc(t);
        if e >= 1e-3 || reps >= 100
            break
        end
    end
    el = min(el, e / reps);
end
rate = 10^round(log10(max(n / max(el, 1e-6), 1)));
end

function txt = blockOptions(S, Lmax, B)
opts = [];
for b = 1:B - 1
    if mod(S, b) == 0 && S / b >= Lmax
        opts(end + 1) = b; %#ok<AGROW>
    end
end
if isempty(opts)
    txt = 'none with this number of rows';
else
    txt = sprintf('%s', strjoin(arrayfun(@num2str, opts(max(1, end - 2):end), 'UniformOutput', false), ' or '));
end
end

function good = goodBlockCounts(S, L)
good = [];
for b = 2:S
    if mod(S, b) == 0 && all(mod(S / b, L) == 0)
        good(end + 1) = b; %#ok<AGROW>
    end
end
end

function n = methodName(m)
switch m
    case 'swap', n = 'exchanges within columns';
    case 'rowexchange', n = 'row exchange';
    case 'both', n = 'row exchange and exchanges within columns';
    case 'exhaustive', n = 'all designs evaluated';
    otherwise, n = m;
end
end

function bound = dBound(Mm, Dfeas, S)
% Lower bound on the D-error of any design of S tasks drawn from Dfeas: the
% D-optimal approximate design (weights on the candidate tasks, found by the
% multiplicative algorithm), with the standard correction for not having
% converged: log det M* <= log det M + max_i tr(M^-1 I_i) - P.
P = Mm.P;
I = dd_rowinfo(Mm, dd_X(Mm, Dfeas), struct('R', 1, 'B', Mm.b0));
n = size(I, 3);
w = ones(n, 1) / n;
I2 = reshape(I, P * P, n);
bound = NaN;
for it = 1:2000
    M = reshape(I2 * w, P, P);
    [R, flag] = chol((M + M') / 2);
    if flag ~= 0
        return
    end
    Minv = R \ (R' \ eye(P));
    d = (Minv(:)' * I2)';
    if max(d) <= P * (1 + 1e-5)
        break
    end
    w = w .* d / P;
    w = w / sum(w);
end
ld = 2 * sum(log(diag(R))) + (max(d) - P);
bound = exp(-ld / P) / S;
end
