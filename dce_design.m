function result = dce_design(spec, varargin)
%DCE_DESIGN Generate an efficient design for a discrete choice experiment.
%
%   result = DCE_DESIGN(spec) searches for the design that minimises the
%   D-error of the model(s) in spec (or, with spec.criterion, the A-error 'a',
%   the C-error 'c' of the willingness to pay or the S-error 's' of the sample
%   size), subject to its constraints, assigns blocks, evaluates the design and
%   returns everything in one struct.
%   spec is a struct, a JSON file with the same fields, or an Ngene script
%   (.ngs file, translated by dce_ngene). SPEC.md documents every field; the
%   essentials are:
%
%     spec.alternatives = {'A','B','sq'};
%     spec.rows   = 24;
%     spec.blocks = 3;
%     spec.attributes.price   = [10 20 30 40];
%     spec.attributes.quality = [0 1 2];
%     spec.model.type = 'mnl';                    % 'mnl', 'rp' or 'rppanel'
%     spec.model.utility.A  = 'b_price*price + b_q.dummy*quality';
%     spec.model.utility.B  = 'b_price*price + b_q.dummy*quality';
%     spec.model.utility.sq = 'asc_sq';
%     spec.model.priors.b_price = -0.05;          % fixed prior
%     spec.model.priors.b_q     = {'N(0.3,0.1)', 'N(0.6,0.1)'};   % Bayesian priors
%     spec.model.priors.asc_sq  = 0.2;
%     spec.wtp.cost = 'b_price';                  % cost coefficient of the willingness to pay
%
%   spec.criterion = 'c' minimises the sum of the variances of the ratios
%   -b / b_cost (delta method; spec.wtp names the cost coefficient and, if not
%   all of them, the coefficients and their weights; spec.wtp.weights =
%   'relative' weights every ratio by 1 / value^2 at the prior means, which is
%   the choice when the ratios differ in size). 's' minimises the number
%   of replications of the design that gives every coefficient of the
%   criterion with a non-zero prior a t-ratio of 1.96. With Bayesian priors
%   these two criteria are summarised by the median over the prior draws
%   unless the model says stat = 'mean'. A model can have a
%   criterion of its own (model.criterion): the same model listed twice in
%   spec.models with two criteria and spec.weights gives a weighted sum of
%   them, each scaled by its own optimum. Whatever the criterion, the result
%   holds the S-error of every model and, when a cost coefficient is declared
%   or found by its name, the C-error and the willingness to pay.
%
%   spec.type selects another kind of design: 'full' (all feasible choice
%   tasks, or a random fraction of spec.rows of them; see dce_full),
%   'orthogonal' or 'orthogonal-sequential' (see dce_orthogonal). The default,
%   'efficient', is described here.
%
%   result = DCE_DESIGN(spec, Name, Value, ...) sets options (also accepted in
%   spec.search). The main ones:
%     'Seed'            1     one seed fixes the starts and all draws
%     'Restarts'        12    independent random starts (4 for costly problems)
%     'Kicks'           960   perturb-and-reoptimise rounds of the best start
%                             (multinomial logit with fixed priors; 60 with a
%                             panel model, 24 with Bayesian priors or rp models)
%     'Method'          'auto' 'swap' (exchanges within columns), 'rowexchange'
%                             (whole tasks from the feasible candidates), 'both',
%                             or 'exhaustive' (every design; small problems).
%                             'auto' uses 'both' where the level frequencies
%                             have room and 'swap' where they are fixed exactly.
%     'MaxTime'         Inf   seconds; the best design so far is then returned
%     'BayesDraws'      128   prior draws in the search (reported values use
%                             'EvalBayesDraws', 2048; mixed logit models fewer,
%                             64 for 'rp' and 16 for 'rppanel', see
%                             'PanelBayesDraws')
%     'Parallel'        'auto' use an open parallel pool; true opens one
%     'Start'           []    starting design (level values) or an earlier result
%     'PanelSurrogate'  'laplace' how panel mixed logit models enter the search
%     'Normalize'       []    several models: scale each by its own optimum
%     'MxlCheck'        'report' multinomial logits only: would the design also
%                             serve a panel mixed logit? The companion model
%                             (normal coefficients, see 'MxlSpread') is evaluated
%                             on the finished design and reported in
%                             result.mxlCheck; 'off' leaves it out; 'guard'
%                             returns the best of the final designs of the starts
%                             that identifies it
%     'MxlSpread'       [0.5 0.25] [Rel Abs]: the spreads of that model are
%                             max(Rel * |prior mean|, Abs / range of the regressor)
%     'Verbose'         1     0 silent, 1 summary, 2 progress
%   See dd_options (private) or README.md for the full list.
%
%   Main fields of result:
%     design          table: Task, Block and one column per attribute of each
%                     alternative, in level values, sorted by block
%     objective       weighted criterion; models(m).Derror etc. per model
%     models(m)       parameters, priors, D-error, A-error, information matrix,
%                     covariance, standard errors and S-estimates for one
%                     replication of the design, Bayesian summary; Serror
%                     (with Sweakest, the coefficient that needs the most
%                     replications) and, when a cost coefficient is known,
%                     Cerror (with Bayesian priors both are medians over the
%                     prior draws unless one of them is the criterion; the
%                     values at the prior means are SerrorFixed, CerrorFixed)
%                     and the table wtp (ratio, value at the prior
%                     means, standard error for one replication, replications
%                     for t = 1.96, standard error at the S-error); for a panel
%                     mixed logit, panelIntegration.se: how much the simulated
%                     criterion moves with the seed (relative standard
%                     deviation of one evaluation, from 'EvalNoiseReps'
%                     repetitions of the final evaluation; see dce_evaluate)
%     probabilities   predicted choice shares of every task at the prior means
%     checks          constraints, duplicate tasks, level frequencies
%     mxlCheck        multinomial logits only: whether the design identifies
%                     the panel mixed logit that goes with the model, and how
%                     many respondents its means and its spreads need ([]
%                     when there is a mixed logit in the specification)
%     blocking        balance of the blocks (see dce_block)
%     search          options, method, starts, time, candidates considered
%     advice          remarks on the specification and the design (dce_advise)
%     notes           what the tool assumed or wants you to know
%
%   The same seed and specification always give the same design.
%
%   See also dce_check, dce_evaluate, dce_simulate, dce_update, dce_advise,
%   dce_block, dce_full, dce_orthogonal, dce_report, dce_export, dce_ngene,
%   dce_cli.

t0 = tic;
spec = dd_readspec(spec);
if isfield(spec, 'type') && ~isempty(spec.type)
    switch lower(char(spec.type))
        case 'efficient'
        case 'full'
            args = varargin;
            if isfield(spec, 'rows') && ~isempty(spec.rows)
                args = [{'Rows', spec.rows} args];
            end
            result = dce_full(spec, args{:});
            return
        case {'orthogonal', 'orthogonal-simultaneous'}
            result = dce_orthogonal(spec, 'Type', 'simultaneous', varargin{:});
            return
        case 'orthogonal-sequential'
            result = dce_orthogonal(spec, 'Type', 'sequential', varargin{:});
            return
        otherwise
            dd_err('spec:type', 'spec.type must be ''efficient'', ''full'', ''orthogonal'' or ''orthogonal-sequential''.');
    end
end
C = dd_compile(spec);
o = dd_options(C.spec, varargin{:});
[~, idn] = dd_identify(C);
if ~isempty(idn)
    dd_err('search:notIdentified', '%s', strjoin(idn, ' '));
end
say = @(lvl, varargin) printIf(o.Verbose >= lvl, varargin{:});

% ---- starting design ---------------------------------------------------------
D0 = [];
start = o.Start;
if isempty(start) && isfield(spec, 'start') && ~isempty(spec.start)
    start = spec.start;
end
if ~isempty(start)
    if isstruct(start) && isfield(start, 'design')
        start = start.design;
    elseif ischar(start) || (isstring(start) && isscalar(start))
        if exist(char(start), 'file') ~= 2
            dd_err('design:file', 'Starting design file not found: %s', char(start));
        end
        [~, ~, ext] = fileparts(char(start));
        if strcmpi(ext, '.ngd')
            start = dce_readngd(char(start));
        else
            start = readtable(char(start), 'VariableNamingRule', 'preserve');
        end
    end
    D0 = dd_tolevels(C, start, 'The starting design');
    if size(D0, 1) ~= C.S
        dd_err('design:rows', 'The starting design has %d rows; spec.rows is %d.', size(D0, 1), C.S);
    end
    bad = ~dd_rowok(C, D0) | dd_dups(C, D0);
    okFreq = true;
    for k = 1:C.K
        c = accumarray(D0(:, k), 1, [C.L(k) 1]);
        okFreq = okFreq && all(c >= C.lo{k} & c <= C.hi{k});
    end
    if any(bad) || ~okFreq
        C.notes{end + 1} = sprintf(['The starting design breaks the constraints or level frequencies (%d tasks), ' ...
            'so it was not used as a start.'], nnz(bad));
        D0 = [];
    end
end
if dd_precheck(C, ~isempty(D0))
    o.Restarts = 1;
    C.notes{end + 1} = ['None of 4000 random choice tasks satisfies the constraints, so the search starts from the given design only ' ...
        '(no random starts).'];
end

% ---- search -------------------------------------------------------------------
Cs = dd_searchmodel(C, o);
[DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0);
act = find(C.w > 0)';
% default effort: cheap problems get more starts
costly = any([DR(act).R] > 1) || any(strcmp({Cs.model(act).type}, 'rp')) || max([Cs.model(act).Pt]) >= 25 || C.S * C.K >= 600;
if isempty(o.Restarts)
    if costly, o.Restarts = 4; else, o.Restarts = 12; end
end
if isempty(o.PanelPolish)
    if strcmp(o.PanelSurrogate, 'laplace'), o.PanelPolish = 0; else, o.PanelPolish = 3; end
end
if isempty(o.Kicks)
    noLap = act(arrayfun(@(m) isempty(Cs.model(m).lap), act));
    if any([DR(noLap).R] > 1) || any(strcmp({Cs.model(act).type}, 'rp'))
        o.Kicks = 24;                   % Bayesian priors, cross-sectional mixed logit: every round is costly
    elseif numel(noLap) < numel(act)
        o.Kicks = 60;                   % panel mixed logit (Laplace approximation)
    else
        o.Kicks = 960;                  % multinomial logit with fixed priors: a round is cheap, and more rounds keep paying (README, Search)
    end
end
% search method: exchanges within columns always work; whole tasks can be
% replaced only where the level frequencies are not fixed exactly
freedom = any(cellfun(@(a, b) any(b > a), C.lo, C.hi));
method = o.Method;
if strcmp(method, 'exhaustive')
    methodReason = 'every design is evaluated, as requested';
elseif strcmp(method, 'auto')
    if freedom
        method = 'both';
        methodReason = ['level frequencies have room, so whole tasks are replaced from the feasible candidates (row exchange) ' ...
            'in turn with exchanges within columns'];
    else
        method = 'swap';
        methodReason = 'level frequencies are fixed exactly, so the design can only change by exchanges within columns';
    end
elseif ~freedom && ~strcmp(method, 'swap')
    methodReason = sprintf('Method ''%s'' was requested, but the level frequencies are fixed exactly, so only exchanges within columns can change the design', method);
    method = 'swap';
else
    methodReason = 'as requested';
end
o.method = method;
pool = [];
if ~strcmp(method, 'swap')
    pool = dd_candidates(Cs, DR, o);
    say(2, 'Row exchange: %d candidate tasks%s\n', size(pool.D, 1), ternaryText(pool.all, ' (all feasible tasks)', ' (a random sample of the feasible tasks)'));
end
normalize = o.Normalize;
if isempty(normalize)
    normalize = numel(act) > 1;
end
normalize = normalize && numel(act) > 1;
ref = ones(C.M, 1);
kappa = ones(C.M, 1);
panelIdx = act(strcmp({C.model(act).type}, 'rppanel'));
panel = ~isempty(panelIdx);
oV = o;
bayes = act(arrayfun(@(m) strcmp(Cs.model(m).type, 'mnl') && isempty(Cs.model(m).lap) && DR(m).R > 1, act));
if panel || ~isempty(bayes)
    oV.Seed = o.Seed + 7331;
    oV.EvalPanelRespondents = min(o.EvalPanelRespondents, 2000);
end
scale = ones(1, C.M);
oRef = o;                         % shorter searches for the reference values
oRef.Kicks = ceil(o.Kicks / 6);
oRef.Checkpoint = '';
if normalize
    % each model is scaled by the best value found for it alone
    say(2, 'Reference optimum of each model:\n');
    for m = act
        Cm = Cs;
        Cm.w = zeros(C.M, 1);
        Cm.w(m) = 1;
        if strcmp(method, 'exhaustive')
            [Dm, ref(m)] = dd_exhaustive(Cm, DR, o, pool);
        else
            cm = dd_search(Cm, DR, oRef, D0, max(2, ceil(o.Restarts / 3)), pool);
            ref(m) = cm(1).f;
            Dm = cm(1).D;
        end
        ym = [];
        if panel
            [Dm, ym] = blockDesign(C, Dm, o);
        end
        referenceEval = dd_measures(C, Dm, ym, oV);
        scale(m) = referenceEval.models(m).criterion;
        if ~isfinite(scale(m)) || scale(m) <= 0 || ~isfinite(ref(m)) || ref(m) <= 0
            dd_err('search:notIdentified', 'No finite positive reference criterion was found for model %s.', C.model(m).name);
        end
        say(2, '  %-12s %.6g\n', C.model(m).name, ref(m));
    end
    Cs.w = C.w ./ ref;
elseif numel(act) > 1 && ~isempty(panelIdx) && ~strcmp(method, 'exhaustive')
    % raw weights refer to the panel criterion; rescale its surrogate so that
    % the weighted sum in the search has the same balance
    c0 = dd_search(Cs, DR, oRef, D0, max(1, ceil(o.Restarts / 4)), pool);
    [Dk, yk] = blockDesign(C, c0(1).D, o);
    mk = dd_measures(C, Dk, yk, o);
    for m = panelIdx
        fsur = dd_crit(dd_designinfo(Cs, m, Dk, [], DR(m), o), Cs.model(m), Cs.model(m).crit, DR(m));
        kappa(m) = mk.models(m).criterion / fsur;
    end
    Cs.w = C.w .* kappa;
    D0 = c0(1).D;
    say(2, 'Surrogate scale of the panel model(s): %s\n', mat2str(kappa(panelIdx)', 4));
end
exhaustive = [];
sinfo = [];
nLeftOut = 0;
if strcmp(method, 'exhaustive')
    tx = tic;
    [Dx, fx, nTried, nValid] = dd_exhaustive(Cs, DR, o, pool);
    cand = struct('D', Dx, 'f', fx);
    slog = struct('passes', 0, 'evaluations', nValid, 'moves', 0, 'timedOut', false, 'rowMoves', 0, 'kicks', 0, ...
        'seconds', toc(tx), 'objective', fx);
    exhaustive = struct('sets', nTried, 'designs', nValid);
else
    [cand, slog, nLeftOut, sinfo] = dd_search(Cs, DR, o, D0, [], pool);
end
say(2, 'Search (%s): %d starts, %d distinct local optima, best search objective %.6g\n', method, numel(slog), numel(cand), cand(1).f);
nDistinct = numel(cand);
nc = min(o.Candidates, numel(cand));
reserve = cand(nc + 1:end);              % used only by MxlCheck = 'guard'
cand = cand(1:nc);
candMethod = repmat({method}, 1, nc);
if ~isempty(bayes) && ~strcmp(method, 'exhaustive')
    % A design tuned to the prior draws of the search does less well on others.
    % So the best design on a larger sample is optimised once more on that
    % sample. One local search is enough where the draws agree. Where a few
    % draws dominate the mean D-error (1% of them make up more than a fifth of
    % it, which happens with wide priors), an iterated search is run on an even
    % larger sample.
    nBig = max(1024, 4 * o.BayesDraws);
    DRb = DR;
    big = dd_draws(Cs, nBig, 1, o.Seed + 5437, o.DrawType, 0);
    DRb(bayes) = big(bayes);
    fb = arrayfun(@(c) searchObjective(Cs, c.D, DRb), cand);
    [~, ib] = min(fb);
    heavy = tailShare(Cs, cand(ib).D, DRb, bayes) > 0.2;
    if heavy
        big = dd_draws(Cs, 4 * nBig, 1, o.Seed + 5437, o.DrawType, 0);
        DRb(bayes) = big(bayes);
        fb = arrayfun(@(c) searchObjective(Cs, c.D, DRb), cand);
        [~, ib] = min(fb);
    end
    if heavy
        oB = o;
        oB.method = 'swap';
        oB.Checkpoint = '';
        oB.Candidates = 1;
        oB.Kicks = ceil(o.Kicks / 3);
        cb = dd_search(Cs, DRb, oB, cand(ib).D, 1, []);
        Db = cb(1).D;
    else
        rs = RandStream('mrg32k3a', 'Seed', o.Seed);
        rs.Substream = 5e6;
        Db = dd_localsearch(Cs, cand(ib).D, DRb, o, rs, {}, true);
    end
    oV.EvalBayesDraws = max(o.EvalBayesDraws, 8192);
    if ~isequal(Db, cand(ib).D)
        cand = [struct('D', Db, 'f', searchObjective(Cs, Db, DR)), cand];
        candMethod = [{'swap, more prior draws'}, candMethod];
        nc = nc + 1;
    end
    say(2, 'Prior draws: best design optimised again on %d draws, objective %.6g -> %.6g\n', DRb(bayes(1)).R, fb(ib), searchObjective(Cs, Db, DRb));
end
if panel && strcmp(method, 'both') && strcmp(o.Method, 'auto') && ~strcmp(o.PanelSurrogate, 'laplace')
    % A panel model is searched through a surrogate, and in some problems the
    % surrogate gains more from the freedom of row exchange than the panel
    % criterion does. So the search is also run with exchanges within columns
    % only, and the panel criterion chooses among the designs of both.
    o2 = o;
    o2.method = 'swap';
    [cand2, slog2, more] = dd_search(Cs, DR, o2, D0, [], []);
    nLeftOut = nLeftOut + more;
    nDistinct = nDistinct + numel(cand2);
    n2 = min(o.Candidates, numel(cand2));
    cand = [cand cand2(1:n2)];
    candMethod = [candMethod repmat({'swap'}, 1, n2)];
    slog = [slog slog2];
    nc = numel(cand);
    methodReason = [methodReason '; because of the panel model the search was also run with exchanges within columns only, ' ...
        'and the designs of both were compared on the panel criterion'];
end

% ---- block and evaluate the best candidates -------------------------------------
% The blocking changes the information only in panel models (a respondent
% answers one block). With panel models every candidate is blocked before it
% is evaluated; otherwise only the chosen design is blocked.
%
% A panel criterion is simulated. Choosing the best of several designs on the
% sample that also gives the reported values would flatter those values, so
% with panel models the choices (among the candidates, and whether to keep
% the result of the second stage) are made on a separate validation sample.
res = cell(nc, 1);
score = zeros(nc, 1);
crit = zeros(nc, C.M);
for i = 1:nc
    D = cand(i).D;
    y = [];
    bout = [];
    if panel
        [D, y, bout] = blockDesign(C, D, o);
    end
    meas = dd_measures(C, D, y, oV);
    res{i} = struct('D', D, 'y', y, 'bout', bout, 'meas', meas);
    crit(i, :) = [meas.models.criterion];
end
scored = crit;
lapStage = [];
if panel && strcmp(o.PanelSurrogate, 'laplace')
    % The simulation noise of the panel criterion (one to two percent with
    % 2000 respondents) is larger than the differences among good designs.
    % The Laplace approximation has none, and with many draws of its own,
    % which the search has not seen, it orders them more reliably. Where a
    % respondent answers one block, the designs are first improved on it by
    % exchanges within blocks, every block with its own tasks.
    oL = o;
    oL.LaplaceDraws = 8 * o.LaplaceDraws;
    oL.Seed = o.Seed + 7331;
    CL = dd_searchmodel(C, oL);
    [DRL, CL] = dd_draws(CL, o.BayesDraws, o.RandomDraws, oL.Seed, o.DrawType, 0);
    lc = zeros(nc, C.M);
    for i = 1:nc
        lc(i, panelIdx) = laplaceCriterion(C, CL, DRL, res{i}.D, res{i}.y, panelIdx);
    end
    toPanel = ones(1, C.M);                 % units of the panel criterion
    toPanel(panelIdx) = exp(mean(log(crit(:, panelIdx) ./ lc(:, panelIdx)), 1));
    toPanel(~isfinite(toPanel)) = 1;
    lapStage = struct('moves', zeros(1, nc), 'before', [], 'after', []);
    if strcmp(C.panelUnit, 'block') && C.B > 1 && o.Block
        lapStage.before = lc .* toPanel;
        for i = 1:nc
            [Dp, ps] = dd_panelpolish(C, res{i}.D, res{i}.y, o, scale(:) ./ toPanel(:), CL, DRL);
            lapStage.moves(i) = ps.moves;
            if ps.moves > 0
                res{i}.D = Dp;
                res{i}.meas = dd_measures(C, Dp, res{i}.y, oV);
                crit(i, :) = [res{i}.meas.models.criterion];
                lc(i, panelIdx) = laplaceCriterion(C, CL, DRL, Dp, res{i}.y, panelIdx);
            end
        end
        lapStage.after = lc .* toPanel;
        say(2, 'Exchanges within blocks (Laplace approximation): %s\n', mat2str(lapStage.moves));
    end
    scored = crit;
    scored(:, panelIdx) = lc(:, panelIdx) .* toPanel(panelIdx);
end
for i = 1:nc
    score(i) = sum(C.w(act)' .* scored(i, act) ./ scale(act));
end
[~, best] = min(score);
D = res{best}.D;
y = res{best}.y;
bout = res{best}.bout;
meas = res{best}.meas;
measV = meas;
if ~isempty(lapStage) && lapStage.moves(best) > 0
    [~, ~, bout] = blockDesign(C, D, o, y);              % the exchanges change the information of the blocks
end
if panel
    meas = dd_measures(C, D, y, o);       % the reported values: not the sample the design was chosen on
end
polish = [];
if ~panel
    [D, y, bout] = blockDesign(C, D, o);
    meas = dd_measures(C, D, y, o);
elseif o.PanelPolish > 0
    % second stage: the objective with the panel model itself, by exchanges
    % within blocks (the first stage could only use a surrogate)
    [Dp, polish] = dd_panelpolish(C, D, y, o, scale(:));
    say(2, 'Panel stage: %d moves in %d pass(es), %d evaluations\n', polish.moves, polish.passes, polish.evaluations);
    polish.accepted = false;
    polish.evalBefore = [meas.models.criterion];
    polish.evalAfter = polish.evalBefore;
    if polish.moves > 0
        % keep the result only if it is also better on the validation sample
        measP = dd_measures(C, Dp, y, oV);
        cb = [measV.models.criterion];
        ca = [measP.models.criterion];
        if sum(C.w(act)' .* ca(act) ./ scale(act)) < sum(C.w(act)' .* cb(act) ./ scale(act))
            D = Dp;
            meas = dd_measures(C, Dp, y, o);
            [~, ~, bout] = blockDesign(C, D, o, y);      % the exchanges change the information of the blocks
            polish.accepted = true;
            polish.evalAfter = [meas.models.criterion];
        end
    end
end
meas = dd_evalnoise(C, D, y, o, meas);       % panel models: how far the reported values move with the seed
% ---- would the design also serve a mixed logit? (a specification with multinomial logits only)
mxl = dd_mxlcheck(C, D, y, o);
if strcmp(o.MxlCheck, 'guard') && ~isempty(mxl)
    % The design has to identify the companion model as well: the best of the final designs of the starts that
    % does. The best design is looked at first, so the guard changes nothing unless it fails.
    scoreOf = @(ms) sum(C.w(act)' .* [ms.models(act).criterion] ./ scale(act));
    first = struct('mxl', mxl, 'score', scoreOf(meas));
    tried = 1;
    if ~mxl.identified && isempty(mxl.reason)       % (with a reason no design of this size can identify it)
        [~, order] = sort(score);
        order = [order(order ~= best); (nc + 1:nc + numel(reserve))'];
        for i = order'
            if i > nc
                cand(i) = reserve(i - nc);           % a design that was not evaluated so far
                candMethod{i} = method;
                mi = dd_measures(C, cand(i).D, [], oV);
                crit(i, :) = [mi.models.criterion];
                score(i, 1) = scoreOf(mi);           % (i, 1): with one candidate, score(i) would turn the scalar into a row
            end
            [Di, yi, bi] = blockDesign(C, cand(i).D, o);
            mxi = dd_mxlcheck(C, Di, yi, o);
            tried = tried + 1;
            if mxi.identified
                [D, y, bout, mxl, best] = deal(Di, yi, bi, mxi, i);
                meas = dd_measures(C, D, y, o);
                break
            end
        end
        nc = numel(cand);
    end
    loss = scoreOf(meas) / first.score - 1;
    if abs(loss) < 1e-12                            % a design as good as the best one: zero, not the last digit of a sum
        loss = 0;
    end
    mxl.guard = struct('designsChecked', tried, 'passed', mxl.identified, 'changedDesign', mxl.identified && ~first.mxl.identified, ...
        'loss', loss, 'notIdentifiedByBest', {first.mxl.notIdentified});
end
result = dd_result(C, D, y, o, meas);
result.mxlCheck = mxl;
result.blocking = bout;

% ---- search record ----------------------------------------------------------------
sr = struct();
sr.options = rmfield(o, {'deadline', 'Start'});
sr.seconds = toc(t0);
sr.starts = numel(slog);
sr.evaluations = sum([slog.evaluations]);
sr.startObjectives = [slog.objective];
sr.startKicks = [slog.kicks];
sr.schedule = sinfo;
sr.timedOut = any([slog.timedOut]);
sr.distinctOptima = nDistinct;
sr.method = method;
sr.methodReason = methodReason;
sr.moves = sum([slog.moves]);
sr.rowMoves = sum([slog.rowMoves]);
sr.candidatePool = 0;
if ~isempty(pool)
    sr.candidatePool = size(pool.D, 1);
end
sr.exhaustive = exhaustive;
if ~isempty(exhaustive)
    result.notes{end + 1} = sprintf(['Stage 1 enumerated %d designs that satisfy the constraints and level frequencies ' ...
        '(%d sets of feasible tasks) and selected its minimum search criterion.'], exhaustive.designs, exhaustive.sets);
end
sr.normalized = normalize;
sr.reference = ref';
sr.evaluationReference = scale;
sr.evaluatedScore = sum(C.w(act)' .* [meas.models(act).criterion] ./ scale(act));
sr.surrogateScale = kappa';
sr.candidates = table((1:nc)', candMethod(:), [cand(1:nc).f]', score, crit, (1:nc)' == best, ...
    'VariableNames', {'Candidate', 'Method', 'SearchObjective', 'Score', 'Criterion', 'Chosen'});
sr.chosenMethod = candMethod{best};
sr.panelSurrogate = '';
sr.panelStage = polish;
sr.laplaceStage = lapStage;
if panel
    sr.panelSurrogate = o.PanelSurrogate;
    unitTxt = 'one block';
    if strcmp(C.panelUnit, 'design') || C.B < 2
        unitTxt = 'every row';
    end
    if ~isempty(lapStage) && isempty(polish)
        txt = 'compared';
        if ~isempty(lapStage.before)
            txt = sprintf('improved by exchanges within blocks (%d in the chosen design) and compared', lapStage.moves(best));
        end
        result.notes{end + 1} = sprintf(['Panel mixed logit (a respondent answers %s): the search used a Laplace approximation of the panel information. ' ...
            'The best designs (%d) were %s on the same approximation with more draws. The reported values use the panel model itself.'], unitTxt, nc, txt);
    elseif isempty(polish)
        result.notes{end + 1} = sprintf(['Panel mixed logit (a respondent answers %s): the search used the %s surrogate; the reported ' ...
            'values and the choice among the %d best designs use the panel model itself.'], unitTxt, upper(o.PanelSurrogate), nc);
    else
        base = sprintf(['Panel mixed logit (a respondent answers %s): stage 1 searched with the %s surrogate and the best of ' ...
            '%d designs was chosen on the panel criterion; stage 2 optimised the objective with the panel model itself ' ...
            'by exchanges within blocks'], unitTxt, upper(o.PanelSurrogate), nc);
        if polish.accepted
            chg = arrayfun(@(m) sprintf('%s %.4g -> %.4g', C.model(m).name, polish.evalBefore(m), polish.evalAfter(m)), act, 'UniformOutput', false);
            result.notes{end + 1} = sprintf('%s: %d exchange(s), %s.', base, polish.moves, strjoin(chg, ', '));
        elseif polish.moves > 0
            result.notes{end + 1} = sprintf(['%s, but its %d exchange(s) did not improve the objective on the validation sample, ' ...
                'so the stage-1 design was kept. More PanelRespondents or PanelDraws make stage 2 more reliable.'], base, polish.moves);
        else
            result.notes{end + 1} = sprintf('%s and found nothing to improve.', base);
        end
        if polish.timedOut
            sr.timedOut = true;
        end
    end
end
if nLeftOut > 0
    result.notes{end + 1} = sprintf(['%d of %d starts were left out: no random design was found for them that satisfies the constraints ' ...
        'together with the level frequencies.'], nLeftOut, nLeftOut + numel(slog));
end
if sr.timedOut
    result.notes{end + 1} = sprintf('MaxTime (%g s) was reached; the design is the best found so far.', o.MaxTime);
end
if sr.normalized
    result.notes{end + 1} = 'The search score scales each active model by its single-model reference design. A panel reference is generated with the stage-1 surrogate and scored on the panel model.';
end
result.search = sr;
if ~result.checks.constraintsOK || ~isempty(result.checks.duplicateTasks) || ~result.checks.frequenciesOK
    dd_err('internal:check', 'The final design fails its own checks. Please report this specification.');
end
result.advice = dd_advice(C, result);
if o.Verbose >= 1
    dce_report(result);
end
end

% =============================================================================
function [D, y, bout] = blockDesign(C, D, o, y0)
% Assign blocks with dce_block and sort the rows by block. With y0 these blocks
% are evaluated and none are searched for.
S = size(D, 1);
y = ones(S, 1);
bout = [];
if C.B < 2 || ~o.Block
    return
end
V = zeros(S, C.K);
for k = 1:C.K
    V(:, k) = C.LV{k}(D(:, k));
end
Mm = C.model(1);
X = dd_X(Mm, D);
args = {'Names', C.colName, 'Verbose', false, 'Seed', o.Seed};
info = struct('X', permute(X, [3 1 2]), 'beta', dd_beta0(Mm));
lin = dd_lincols(C);        % lowest and highest level of numeric attributes that enter linearly
if any(lin)
    args = [args {'Extremes', find(lin)}];
end
if nargin > 3
    args = [args {'Evaluate', y0}];
end
[y, b] = dce_block(V, C.B, args{:}, 'Info', info, 'Restarts', o.BlockRestarts, 'Iterations', max(1000, 20 * S));
[y, ord] = sort(y, 'ascend');
D = D(ord, :);
bout = struct('Psi', b.Psi, 'PsiBound', b.PsiBound, 'absentLevels', height(b.absent), ...
    'absentAvoidable', nnz(b.absent.Avoidable), 'blockSizes', b.blockSizes, 'extremeColumns', {C.colName(lin)}, ...
    'extremesOK', isempty(b.extremes) || all(b.extremes.HasLowest & b.extremes.HasHighest), ...
    'informationShare', [], 'leaveOneBlockOut', []);
if ~isempty(b.info)
    bout.informationShare = b.info.share;
    bout.leaveOneBlockOut = b.info.LOBOratio;
end
end

function f = searchObjective(Cs, D, DR)
% Objective of the search for the design D (level indices).
f = 0;
for m = find(Cs.w > 0)'
    Mm = Cs.model(m);
    f = f + Cs.w(m) * dd_crit(sum(dd_rowinfo(Mm, dd_X(Mm, D), DR(m)), 3), Mm, Mm.crit, DR(m));
end
end

function s = tailShare(Cs, D, DR, bayes)
% Share of the largest 1% of the prior draws in the mean criterion (largest share of the models).
s = 0;
for m = bayes(:)'
    Mm = Cs.model(m);
    if strcmp(Mm.stat, 'mean')
        [~, fr] = dd_crit(sum(dd_rowinfo(Mm, dd_X(Mm, D), DR(m)), 3), Mm, Mm.crit, DR(m));
        s = max(s, sum(maxk(fr(:), ceil(0.01 * numel(fr)))) / sum(fr));
    end
end
end

function f = laplaceCriterion(C, CL, DRL, D, y, panelIdx)
% Criterion of the panel models under the Laplace approximation, block by block.
if strcmp(C.panelUnit, 'block') && ~isempty(y)
    groups = arrayfun(@(b) find(y == b), unique(y(:))', 'UniformOutput', false);
else
    groups = {(1:size(D, 1))'};
end
f = zeros(1, numel(panelIdx));
for i = 1:numel(panelIdx)
    Mm = CL.model(panelIdx(i));
    I = dd_lapdesign(Mm, dd_X(Mm, D), DRL(panelIdx(i)), groups);
    Mm.lap = [];
    f(i) = dd_crit(I, Mm, Mm.crit, DRL(panelIdx(i)));
end
end

function printIf(cond, varargin)
if cond
    fprintf(varargin{:});
end
end

function t = ternaryText(c, a, b)
if c, t = a; else, t = b; end
end
