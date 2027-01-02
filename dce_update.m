function out = dce_update(spec, estimates, oldDesign, varargin)
%DCE_UPDATE Update a design after a pilot: new priors from the estimates, a new design from the old cards.
%
%   out = DCE_UPDATE(spec, estimates, oldDesign) takes the specification of
%   the pilot (or a new one), the estimates of the pilot and the cards that
%   were fielded, and
%     1. writes the estimates into the specification as its priors: by default
%        as a Bayesian prior with the sampling distribution of the estimates
%        (normal around the estimates; with their covariance matrix a
%        correlated prior, see priorCovariance in SPEC.md);
%     2. evaluates the old design under the new priors;
%     3. searches a new design, with the old cards as one of the starts, and
%        keeps the old cards if the search finds nothing better;
%     4. compares the two: D-error, standard errors and respondents needed, at
%        the estimates and over draws from the distribution of the estimates,
%        with the share of draws in which the new design is better.
%   Nothing is written to disk; dce_cli(spec, folder, 'Update', estimates,
%   'Start', oldDesign) does the same and writes the files.
%
%   spec       a struct, a .json file or an Ngene .ngs script (see dce_design).
%   estimates  one of
%     - a struct or a .json file with the fields
%         names        names of the estimates
%         estimates    their values
%         se           standard errors, or
%         covariance   the covariance matrix of the estimates (rows and columns
%                      in the order of names)
%       and optionally map (see 'Map'), model (see 'Model'), source (text that
%       says where the estimates come from) and respondents. Instead of names,
%       estimates and se the file may hold a list coefficients of objects with
%       name, estimate and se;
%     - a table, or a .csv / .xlsx file, with a column of names, a column of
%       estimates and, if there are any, a column of standard errors;
%     - a result of the estimation package DCE (github.com/czaj/DCE), or a
%       .mat file that holds one: Results.MNL, or Results.MXL_d for a mixed
%       logit with uncorrelated normal and lognormal coefficients, both in
%       preference space and without covariates. Its estimates are named by
%       EstimOpt.NamesA (the standard deviations sd(name)), so a 'Map' says
%       which coefficient of the specification each one is. The result must
%       be usable: an estimation that DCE marks as not identified, without
%       valid standard errors or not converged (a Newton step of more than
%       0.1 standard errors), one with robust standard errors (RobustStd = 1:
%       ihess is then not the inverse of the Hessian) and one without any
%       standard error are errors. A lognormal coefficient of DCE (the mean
%       and the standard deviation of its logarithm) can only become a
%       lognormal coefficient of the specification, and other coefficients
%       only coefficients that are not lognormal; for anything else pass the
%       converted estimates and their covariance matrix as a struct.
%   oldDesign  the cards of the pilot, as in dce_evaluate: a matrix or table
%              of level values (a variable Block gives the blocks), a result
%              of dce_design, or a .csv / .xlsx / .ngd file. [] if there are
%              none: then the priors are updated and a new design is searched.
%
%   Names. An estimate belongs to the coefficient of the same name; dummy and
%   effects coded levels are called par[level], as dce_check lists them
%   (b_q[1], b_q[2]), and the spread of a random coefficient sd(par). Names
%   that are equal are matched first, then names that differ in upper and
%   lower case, then names that differ in spaces, underscores and brackets
%   (b_q_1 is b_q[1]). A minus sign and a decimal point always count: b_q_1
%   is not b_q[-1], and -cost is not cost. Where two names could be meant,
%   the update stops and asks for a 'Map'. An estimate that fits no
%   coefficient and a coefficient without an estimate are errors, so that a
%   misspelt name is not passed over.
%
%   Options (name-value):
%     'Model'         the model of the specification that the estimates belong
%                     to, by name or number (default 1), or several of them.
%                     The other models keep their priors.
%     'Priors'        'bayesian' (default when standard errors or a covariance
%                     matrix are given): normal priors around the estimates;
%                     'fixed': the estimates as fixed priors.
%     'SEMultiplier'  1 (default): the standard deviations of the Bayesian
%                     priors are the standard errors times this number. 1 is
%                     the sampling distribution of the estimates; 2 allows for
%                     a pilot that differs from the main survey.
%     'Correlated'    true (default with a covariance matrix): the prior has
%                     the covariances of the estimates (priorCovariance);
%                     false: independent priors with their standard errors.
%     'Map'           which estimate each coefficient takes, where the names
%                     differ, and a multiplier where the units do: a cell
%                     array {coefficient, estimate} or {coefficient, estimate,
%                     scale} with one row per coefficient, or a struct array
%                     (or .json file with a list of objects) with the fields
%                     coefficient, estimate and, optionally, scale. The
%                     coefficient is scale times the estimate: -0.1 for an
%                     estimate of minus the cost in tens. For a lognormal
%                     coefficient log(|scale|) is added to the mean of its
%                     logarithm.
%     'Partial'       false (default). true: coefficients without an estimate
%                     keep their priors and estimates that fit no coefficient
%                     are left out; both are listed in out.notes.
%     'MaxEffect'     20: an estimate that moves utility by more than this
%                     between the lowest and the highest value of its attribute
%                     is an error (dce:update:unit), because it is as a rule in
%                     another unit than the levels. Inf switches the check off.
%     'Field'         for a result of the package DCE: the field that holds the
%                     model, e.g. 'MXL_d' (default: the only one, or MNL).
%     'Search'        true (default). false: no new design; the priors are
%                     updated and the old design is evaluated.
%     'Blocks'        blocks of the old design, when it has no variable Block.
%     'Verbose'       1 (default) prints the summary; 0 is silent; 2 also
%                     shows the progress of the search.
%   All other options are passed to dce_design and dce_evaluate ('Seed',
%   'Restarts', 'Kicks', 'MaxTime', 'EvalBayesDraws', ...).
%
%   out.spec          the updated specification. jsonencode(out.spec) is the
%                     file to keep; dce_cli writes it.
%   out.coefficients  table: every parameter of the updated model(s) with its
%                     prior before, the estimate, its standard error and the
%                     new prior
%   out.old           the old design evaluated under the new priors
%   out.new           the new design (a result of dce_design). When the search
%                     found nothing better than the old cards, out.new is
%                     out.old, out.kept is true and out.searched holds what the
%                     search returned. The old cards are kept only with the
%                     blocks that the specification asks for: an old design
%                     with other block sizes is a start of the search, and a
%                     note says how its criterion compares
%   out.startUsed     true if the old cards were one of the starts. They are
%                     not with Method 'exhaustive', which lists all designs,
%                     when they have another number of rows than the
%                     specification, or break its constraints under the new
%                     priors: the dominance check ranks the levels by the
%                     priors, so new priors can make old cards inadmissible,
%                     and a design made with zero priors had no such check.
%                     The D-errors of the two designs are then not comparable
%                     (a note says so)
%   out.comparison    for every model: DerrorOld, DerrorNew (as reported: over
%                     the prior draws for a Bayesian model), the same at the
%                     estimates, standard errors for one replication of the
%                     design (seOld, seNew), respondentsOld, respondentsNew
%                     with the weakest parameter, and under draws, over the
%                     draws of the Bayesian prior: n, shareNewBetter (share of
%                     draws with a lower D-error of the new design), the median
%                     and the 5% and 95% quantiles of the ratio of the
%                     D-errors new / old, mean standard errors, the median of
%                     the respondents needed and the share of draws in which
%                     the new design needs fewer (of the nComparableRespondents
%                     draws in which the number is finite for both designs).
%                     With 'Priors', 'fixed' the
%                     draws still come from the distribution of the estimates,
%                     so that the comparison shows how the designs do when the
%                     estimates are not exactly right.
%   out.notes, out.text   remarks, and the printed summary as text
%
%   Example:
%     est = struct('names', {{'b_q', 'b_access', 'b_cost', 'asc_sq'}}, ...
%         'estimates', [0.58 0.21 -0.066 0.31], 'se', [0.11 0.16 0.012 0.19]);
%     out = dce_update('pilot_spec.json', est, 'pilot_design.csv');
%
%   See also dce_design, dce_evaluate, dce_simulate, dce_cli.

if nargin < 2
    dd_err('update:estimates', 'dce_update needs a specification and the estimates of the pilot: dce_update(spec, estimates, oldDesign).');
end
if nargin < 3
    oldDesign = [];
elseif (ischar(oldDesign) || (isstring(oldDesign) && isscalar(oldDesign))) && mod(numel(varargin), 2) == 1
    varargin = [{oldDesign} varargin];          % dce_update(spec, estimates, 'Option', value): no old design
    oldDesign = [];
end
if mod(numel(varargin), 2) ~= 0
    dd_err('options:pairs', 'Options must be name-value pairs.');
end
q = struct('Model', [], 'Priors', '', 'SEMultiplier', 1, 'Correlated', [], 'Map', [], 'Partial', false, 'MaxEffect', 20, ...
    'Field', '', 'Search', true, 'Verbose', 1);
qn = fieldnames(q);
pass = {};
blocksArg = {};
for i = 1:2:numel(varargin)
    name = char(varargin{i});
    hit = find(strcmpi(name, qn), 1);
    if ~isempty(hit)
        q.(qn{hit}) = varargin{i + 1};
    elseif strcmpi(name, 'Blocks')
        blocksArg = varargin(i:i + 1);
    elseif strcmpi(name, 'Start')
        dd_err('options:value', 'dce_update starts the search from the old design, its third argument; option Start is not used.');
    else
        pass = [pass varargin(i:i + 1)]; %#ok<AGROW>
    end
end
q = checkOptions(q);
notes = {};

% ---- the specification as it is ------------------------------------------------
spec = dd_readspec(spec);
if isfield(spec, 'type') && ~isempty(spec.type) && ~strcmpi(char(spec.type), 'efficient')
    dd_err('update:type', ['The specification asks for a design of type ''%s'', which is constructed without priors. dce_update searches an ' ...
        'efficient design: take spec.type out, or evaluate the design under new priors with dce_evaluate.'], char(spec.type));
end
C0 = dd_compile(spec);
dd_options(C0.spec, pass{:});                     % a misspelt option is an error now, not after the first evaluation

% ---- the estimates ------------------------------------------------------------------
E = readEstimates(estimates, q.Field);
if isempty(q.Map), q.Map = E.map; end
if isempty(q.Model), q.Model = E.model; end
if isempty(q.Model), q.Model = 1; end
map = readMap(q.Map);
mlist = modelIndices(C0, q.Model);
hasSE = ~isempty(E.V) || (~isempty(E.se) && any(isfinite(E.se) & E.se > 0));
if isempty(q.Priors)
    if hasSE, q.Priors = 'bayesian'; else, q.Priors = 'fixed'; end
    if ~hasSE
        notes{end + 1} = 'The estimates come without standard errors, so they are used as fixed priors.';
    end
elseif strcmp(q.Priors, 'bayesian') && ~hasSE
    dd_err('update:se', ['Bayesian priors need the standard errors (field se) or the covariance matrix (field covariance) of the estimates; ' ...
        'the estimates have neither. Add them, or use ''Priors'', ''fixed''.']);
end
if isempty(q.Correlated)
    q.Correlated = ~isempty(E.V);
elseif q.Correlated && isempty(E.V)
    dd_err('update:se', 'A correlated prior needs the covariance matrix of the estimates (field covariance); only standard errors were given.');
end

% ---- names ------------------------------------------------------------------------------
M = struct('m', {}, 'src', {}, 'scale', {}, 'a', {}, 'shift', {}, 'th', {}, 'sd', {}, 'V', {});
usedSrc = false(numel(E.names), 1);
usedMap = false(numel(map), 1);
for m = mlist
    Mm = C0.model(m);
    [src, scl, um] = matchNames(Mm, E.names, map);
    usedMap = usedMap | um;
    usedSrc(src(src > 0)) = true;
    P = Mm.P;
    isSpread = [false(P, 1); true(Mm.Pr, 1)];
    par = [(1:P)'; Mm.ridx(:)];
    ln = Mm.rdist(par) == 2;
    % parameter = a * estimate + shift
    a = scl;
    shift = zeros(Mm.Pt, 1);
    got = src > 0;
    if ~isempty(E.logScale)
        % A result of the package DCE says what each of its parameters is: a mean or a standard deviation, of a
        % coefficient or of its logarithm. It can only become the same kind of parameter here; a number in
        % levels taken for the mean of a logarithm (or the reverse) is a prior for another coefficient.
        s = src(got);
        bad = find(got);
        bad = bad(E.logScale(s) ~= ln(got) | E.isSpread(s) ~= isSpread(got));
        if ~isempty(bad)
            t = bad(1);
            kinds = {'a coefficient in levels (fixed or normal)', 'the mean of the logarithm of a lognormal coefficient'; ...
                'the standard deviation of a normal coefficient', 'the standard deviation of the logarithm of a lognormal coefficient'};
            dd_err('update:results', ['In the result of the package DCE ''%s'' is %s, and in the specification %s of model %s is %s. ' ...
                'One cannot become the prior of the other as it is. Give the coefficient the same distribution in both, or convert the ' ...
                'estimates and their covariance matrix to the parameters of the specification and pass them as a struct ' ...
                '(names, estimates, covariance).'], E.names{src(t)}, kinds{E.isSpread(src(t)) + 1, E.logScale(src(t)) + 1}, ...
                Mm.thNames{t}, Mm.name, kinds{isSpread(t) + 1, ln(t) + 1});
        end
        logMean = find(got & ln & ~isSpread);
        wrong = logMean(sign(scl(logMean)) ~= reshape(Mm.rsign(par(logMean)), [], 1));
        if ~isempty(wrong)
            t = wrong(1);
            dd_err('update:map', ['A lognormal coefficient of the package DCE is positive, and %s of model %s is a %s lognormal coefficient: ' ...
                'the scale of ''%s'' in Map must be %s (the estimate then belongs to %s the attribute of the specification).'], ...
                Mm.thNames{t}, Mm.name, tern(Mm.rsign(par(t)) < 0, 'negative', 'positive'), E.names{src(t)}, ...
                tern(Mm.rsign(par(t)) < 0, 'negative', 'positive'), tern(Mm.rsign(par(t)) < 0, 'minus', 'plus'));
        end
        for t = find(got & isSpread & ~ln)'
            p = par(t);
            if got(p) && abs(scl(p)) ~= abs(scl(t))
                dd_err('update:map', ['Map gives %s the scale %g and its standard deviation %s the scale %g. Both come from one model and ' ...
                    'are in the same unit: give them the same scale (its sign does not matter for the standard deviation).'], ...
                    Mm.thNames{p}, scl(p), Mm.thNames{t}, scl(t));
            end
        end
    end
    bsrc = zeros(Mm.Pt, 1);
    bsrc(got) = E.b(src(got));
    a(ln & ~isSpread) = 1;                                   % mean of the logarithm: the unit shifts it
    shift(ln & ~isSpread) = log(abs(scl(ln & ~isSpread)));
    sg = sign(bsrc);
    sg(sg == 0) = 1;
    a(isSpread) = abs(scl(isSpread)) .* sg(isSpread);        % a spread is positive; estimation leaves its sign open
    a(isSpread & ln) = sg(isSpread & ln);
    th = [Mm.b0; Mm.s0(Mm.ridx)];
    th(got) = a(got) .* bsrc(got) + shift(got);
    sdv = nan(Mm.Pt, 1);
    V = [];
    if ~isempty(E.V)
        V = (a(got) * a(got)') .* E.V(src(got), src(got)) * q.SEMultiplier^2;
        sdv(got) = sqrt(max(diag(V), 0));
    elseif ~isempty(E.se)
        sdv(got) = abs(a(got)) .* E.se(src(got)) * q.SEMultiplier;
    end
    M(end + 1) = struct('m', m, 'src', src, 'scale', scl, 'a', a, 'shift', shift, 'th', th, 'sd', sdv, 'V', V); %#ok<AGROW>
end
parAll = unique([C0.model(mlist).thNames], 'stable');
if any(~usedMap)
    dd_err('update:map', 'Map names %s, which is not a parameter of the updated model(s). Parameters: %s.', ...
        strjoin({map(~usedMap).coefficient}, ', '), strjoin(parAll, ', '));
end
% estimates that fit no coefficient, and coefficients without an estimate
extra = E.names(~usedSrc);
left = '';
if ~isempty(extra)
    left = sprintf(' Estimates that fit no coefficient: %s.', strjoin(extra, ', '));
    base = unique([C0.model(mlist).parBase], 'stable');
    coded = extra(ismember(extra, setdiff(base, parAll)));
    if ~isempty(coded)
        left = sprintf('%s %s is dummy or effects coded and has one coefficient for each level.', left, strjoin(coded, ', '));
    end
end
for i = 1:numel(M)
    Mm = C0.model(M(i).m);
    isSpread = [false(Mm.P, 1); true(Mm.Pr, 1)];
    missing = Mm.thNames(M(i).src == 0 & ~isSpread);
    if ~isempty(missing) && ~q.Partial
        dd_err('update:missing', ['The estimates have no value for %s of model %s.%s Name the estimates as the coefficients (dce_check lists ' ...
            'them: %s), pass ''Map'' to say which estimate is which coefficient, or set ''Partial'' to true to keep the present priors of the ' ...
            'coefficients without an estimate.'], strjoin(missing, ', '), Mm.name, left, strjoin(Mm.thNames, ', '));
    elseif ~isempty(missing)
        notes{end + 1} = sprintf('Model %s: no estimate for %s; the prior in the specification is kept.', Mm.name, strjoin(missing, ', ')); %#ok<AGROW>
    end
    noSpread = Mm.thNames(M(i).src == 0 & isSpread);
    if ~isempty(noSpread)
        notes{end + 1} = sprintf(['Model %s: the estimates have no spread for %s; the spreads in the specification are kept. Check that they ' ...
            'still fit the new means.'], Mm.name, strjoin(noSpread, ', ')); %#ok<AGROW>
    end
end
if ~isempty(extra)
    if ~q.Partial
        dd_err('update:unknown', ['The estimates hold values that fit no coefficient of the updated model(s).%s Coefficients: %s. Rename the ' ...
            'estimates, pass ''Map'', or set ''Partial'' to true to leave them out.'], left, strjoin(parAll, ', '));
    end
    notes{end + 1} = sprintf('Estimates left out, because they fit no coefficient: %s.', strjoin(extra, ', '));
end

% ---- the new specification -----------------------------------------------------------------
if strcmp(q.Priors, 'fixed')
    mode = 'fixed';
elseif q.Correlated
    mode = 'correlated';
else
    mode = 'independent';
end
[specNew, tab, n1] = buildSpec(spec, C0, M, E, mode);
notes = [notes n1];
drawMode = '';
if ~isempty(E.V) && ~isequal(q.Correlated, false)
    drawMode = 'correlated';
elseif hasSE
    drawMode = 'independent';
end
specDraw = [];
if ~isempty(drawMode)
    specDraw = buildSpec(spec, C0, M, E, drawMode);
    specDraw = forceDraws(specDraw, mlist);
    try
        dd_compile(specDraw);                     % a covariance matrix that cannot be one is an error now, not after the search
    catch err
        if strcmp(err.identifier, 'dce:spec:priorCovariance')
            dd_err('update:estimates', 'The covariance matrix of the estimates cannot be the covariance of a prior. %s', err.message);
        end
        rethrow(err);
    end
end
Cn = dd_compile(specNew);
for i = 1:numel(M)
    Mo = C0.model(M(i).m);
    Mn = Cn.model(M(i).m);
    got = M(i).src(1:Mn.P) > 0;
    b = dd_beta0(Mn);
    [lo, hi] = dd_regrange(Cn, Mn);
    eff = abs(b) .* (hi - lo);
    bad = find(got & eff > q.MaxEffect);
    if ~isempty(bad)
        txt = arrayfun(@(p) sprintf('%s (%.4g x range %.4g to %.4g = %.4g)', Mn.parNames{p}, b(p), lo(p), hi(p), eff(p)), bad, 'UniformOutput', false);
        dd_err('update:unit', ['The estimate of %s moves utility by more than %g between the lowest and the highest value of its attribute, which no ' ...
            'choice data can show. The estimate is probably per another unit than the levels of the specification (per 10 or 1000 instead of per 1) ' ...
            'or belongs to another coefficient. Convert it with a scale in ''Map'', e.g. {''%s'', ''%s'', 0.001}, or raise ''MaxEffect''.'], ...
            strjoin(txt, ', '), q.MaxEffect, Mn.parNames{bad(1)}, E.names{M(i).src(bad(1))});
    end
    bo = dd_beta0(Mo);
    flip = find(got & bo ~= 0 & b ~= 0 & sign(bo) ~= sign(b));
    if ~isempty(flip)
        notes{end + 1} = sprintf('Model %s: the estimate of %s has the opposite sign of the prior it replaces.', Mn.name, strjoin(Mn.parNames(flip), ', ')); %#ok<AGROW>
    end
    far = find(got & bo ~= 0 & b ~= 0 & (abs(b ./ bo) > 10 | abs(b ./ bo) < 0.1));
    if ~isempty(far)
        txt = arrayfun(@(p) sprintf('%s (%.4g, prior before %.4g)', Mn.parNames{p}, b(p), bo(p)), far, 'UniformOutput', false);
        notes{end + 1} = sprintf(['Model %s: the estimate of %s differs from the prior it replaces by more than a factor of 10. Check that it is ' ...
            'per unit of the attribute as the specification codes it.'], Mn.name, strjoin(txt, ', ')); %#ok<AGROW>
    end
    if ~isempty(E.se)
        se = nan(Mn.Pt, 1);
        k = M(i).src > 0;
        se(k) = E.se(M(i).src(k));
        est = nan(Mn.Pt, 1);
        est(k) = E.b(M(i).src(k));
        weak = find(k(1:Mn.P) & abs(est(1:Mn.P)) < se(1:Mn.P) & Mn.rdist ~= 2);
        if ~isempty(weak)
            notes{end + 1} = sprintf(['Model %s: the estimate of %s is less than one standard error from zero. The number of respondents ' ...
                'computed at the estimates then says little (it grows without bound as an estimate approaches zero); read the median over ' ...
                'the draws instead.'], Mn.name, strjoin(Mn.parNames(weak), ', ')); %#ok<AGROW>
        end
    end
    if strcmp(mode, 'fixed'), continue; end
    if isfield(getModel(specNew, M(i).m), 'stat') && strcmpi(char(getModel(specNew, M(i).m).stat), 'fixed')
        notes{end + 1} = sprintf(['Model %s has stat = ''fixed'': its priors are now Bayesian, but the design is optimised at their means. ' ...
            'Take stat out of the model to optimise over the prior draws.'], Mn.name); %#ok<AGROW>
    end
    low = Mn.ridx(Mn.sdist(Mn.ridx) == 1 & Mn.sa(Mn.ridx) - 2 * Mn.sb(Mn.ridx) <= 0);
    if ~isempty(low)
        notes{end + 1} = sprintf(['Model %s: the prior of the spread of %s reaches zero within two standard deviations. Draws at zero are a model ' ...
            'without heterogeneity, in which the spread is not identified; they make the mean D-error very large or infinite. Use fixed priors ' ...
            'for these spreads, or more pilot data.'], Mn.name, strjoin(Mn.parNames(low), ', ')); %#ok<AGROW>
    end
end
from = E.source;
if isempty(from), from = 'the estimates given'; end
switch mode
    case 'fixed',       how = 'fixed priors at the estimates';
    case 'correlated',  how = sprintf('Bayesian priors with the covariance matrix of the estimates, standard errors x %g', q.SEMultiplier);
    otherwise,          how = sprintf('independent Bayesian priors, standard errors x %g', q.SEMultiplier);
end
stamp = sprintf('Priors of model %s updated by dce_update from %s: %s.', strjoin({C0.model(mlist).name}, ', '), from, how);
old = {};
if isfield(specNew, 'notes') && ~isempty(specNew.notes)
    old = cellstr(specNew.notes);
end
specNew.notes = [old(:); {stamp}];

% ---- the old design under the new priors ----------------------------------------------------
rOld = [];
startOK = false;
if ~isempty(oldDesign)
    rOld = dce_evaluate(specNew, oldDesign, 'Verbose', 0, blocksArg{:}, pass{:});
    ck = rOld.checks;
    startOK = rOld.rows == C0.S && ck.constraintsOK && isempty(ck.duplicateTasks) && ck.frequenciesOK;
    if rOld.rows ~= C0.S
        notes{end + 1} = sprintf('The old design has %d rows and the specification asks for %d, so the search could not start from the old cards.', rOld.rows, C0.S);
    elseif ~startOK
        why = {};
        if ~ck.constraintsOK, why{end + 1} = sprintf('%d task(s) break the constraints', size(ck.violations, 1)); end
        if ~isempty(ck.duplicateTasks), why{end + 1} = sprintf('%d task(s) are repeated', numel(ck.duplicateTasks)); end
        if ~ck.frequenciesOK, why{end + 1} = 'the level frequencies are outside their bounds'; end
        notes{end + 1} = sprintf(['Under the new priors the old design does not satisfy the specification (%s; the ranking of levels in the dominance ' ...
            'check follows the priors, and a design made with zero priors had no such check), so the search did not start from the old cards and ' ...
            'the old design cannot be kept. Its D-error is not comparable with that of the new design: a design that may break the rules has more ' ...
            'to choose from and can have the lower D-error. If such tasks are acceptable in the main survey, relax the rule in the specification ' ...
            '(for dominated alternatives "dominance": false) and update again.'], strjoin(why, ', '));
    end
end

% ---- the new design ------------------------------------------------------------------------------
rNew = [];
searched = [];
kept = false;
startUsed = false;
if q.Search
    args = pass;
    if startOK
        args = [{'Start', rOld.design} args];
    end
    rNew = dce_design(specNew, 'Verbose', 2 * (q.Verbose >= 2), args{:});
    startUsed = startOK && ~strcmp(rNew.search.method, 'exhaustive');      % the exhaustive method lists all designs and has no starts
    if startOK
        % no worse than the cards in the field: the search and the reported
        % values use different prior draws, so a design found on the first can
        % lose on the second
        w = rNew.weights(:)';
        act = w > 0;
        scale = rNew.search.evaluationReference;
        cn = [rNew.models.criterion];
        co = [rOld.models.criterion];
        oldNoWorse = all(isfinite(co(act))) && sum(w(act) .* co(act) ./ scale(act)) <= sum(w(act) .* cn(act) ./ scale(act));
        % The old cards can take the place of the new design only with the blocks that the specification asks
        % for: the result is the design to field, and its blocks are the cards of one respondent.
        sizesOld = sort(accumarray(rOld.blocks(:), 1))';
        sizesNew = sort(accumarray(rNew.blocks(:), 1))';
        guarded = ~isempty(rNew.mxlCheck) && ~isempty(rNew.mxlCheck.guard) && rNew.mxlCheck.identified && ...
            ~isempty(rOld.mxlCheck) && ~rOld.mxlCheck.identified;
        if oldNoWorse && guarded
            notes{end + 1} = ['The old cards have a criterion that is no higher than that of the new design under the new priors, but they do not identify ' ...
                'the mixed logit of the check (MxlCheck = ''guard''), and the new design does: the new design is returned.'];
        elseif oldNoWorse && isequal(sizesOld, sizesNew)
            kept = true;
            searched = rNew;
            rNew = rOld;
            notes{end + 1} = ['The search found no design that is better than the old cards under the new priors: the old design is kept ' ...
                '(out.searched holds the result of the search).'];
        elseif oldNoWorse
            notes{end + 1} = sprintf(['The search found no design with a lower criterion than the old cards under the new priors, but the old design is ' ...
                'not kept: it has %d block(s) of %s task(s) and the specification asks for %d block(s) of %s. The new design has the blocks asked ' ...
                'for. To keep the old cards, divide them into these blocks (a variable Block in the old design, or ''Blocks'') and update again.'], ...
                numel(sizesOld), mat2str(sizesOld), numel(sizesNew), mat2str(sizesNew));
        end
    end
end

if ~isempty(rOld) && ~isempty(rNew) && max(rOld.blocks) ~= max(rNew.blocks)
    notes{end + 1} = sprintf(['The old design has %d block(s) and the new one %d, so a respondent answers %g and %g cards: the numbers of ' ...
        'respondents needed are not comparable one to one (give the blocks of the old design in a variable Block or with ''Blocks'').'], ...
        max(rOld.blocks), max(rNew.blocks), rOld.rows / max(rOld.blocks), rNew.rows / max(rNew.blocks));
end

% ---- comparison ----------------------------------------------------------------------------------------
cmp = compare(rOld, rNew, specDraw, kept, pass, mlist);

out = struct();
out.name = C0.name;
out.spec = specNew;
out.models = {C0.model(mlist).name};
out.priors = q.Priors;
out.correlated = strcmp(mode, 'correlated');
out.seMultiplier = q.SEMultiplier;
out.estimates = struct('names', {E.names}, 'estimates', E.b, 'se', E.se, 'covariance', E.V, 'source', E.source, 'respondents', E.respondents);
out.coefficients = tab;
out.old = rOld;
out.new = rNew;
out.searched = searched;
out.kept = kept;
out.startUsed = startUsed;
out.comparison = cmp;
out.notes = notes(:);
out.text = summaryText(out);
if q.Verbose >= 1
    fprintf('\n%s\n\n', out.text);
end
if nargout == 0
    clear out
end
end

% =============================================================================
function q = checkOptions(q)
if ~isempty(q.Priors)
    if ~(ischar(q.Priors) || (isstring(q.Priors) && isscalar(q.Priors))) || ~any(strcmpi(char(q.Priors), {'bayesian', 'fixed'}))
        dd_err('options:value', 'Option Priors must be ''bayesian'' or ''fixed''.');
    end
    q.Priors = lower(char(q.Priors));
end
k = q.SEMultiplier;
if ~(isnumeric(k) && isscalar(k) && isreal(k) && isfinite(k) && k > 0)
    dd_err('options:value', 'Option SEMultiplier must be a positive number (1 for the standard errors as they are, 2 for twice as wide priors).');
end
q.SEMultiplier = double(k);
flags = {'Partial', 'Search'};
for i = 1:numel(flags)
    v = q.(flags{i});
    if ~((islogical(v) || isnumeric(v)) && isscalar(v))
        dd_err('options:value', 'Option %s must be true or false.', flags{i});
    end
    q.(flags{i}) = logical(v);
end
if ~isempty(q.Correlated)
    if ~((islogical(q.Correlated) || isnumeric(q.Correlated)) && isscalar(q.Correlated))
        dd_err('options:value', 'Option Correlated must be true or false.');
    end
    q.Correlated = logical(q.Correlated);
end
if ~(isnumeric(q.MaxEffect) && isscalar(q.MaxEffect) && isreal(q.MaxEffect) && q.MaxEffect > 0)
    dd_err('options:value', 'Option MaxEffect must be a positive number (Inf for no check).');
end
if ~((isnumeric(q.Verbose) || islogical(q.Verbose)) && isscalar(q.Verbose))
    dd_err('options:value', 'Option Verbose must be 0 (silent), 1 (summary) or 2 (progress).');
end
if ~(ischar(q.Field) || (isstring(q.Field) && isscalar(q.Field)))
    dd_err('options:value', 'Option Field must be the name of a field, e.g. ''MXL_d''.');
end
q.Field = char(q.Field);
end

% =============================================================================
function E = readEstimates(in, field)
% Names, values, standard errors and covariance matrix of the estimates, from
% any of the accepted forms.
% logScale and isSpread are filled for a result of the package DCE only: which estimates are the mean or the
% standard deviation of the logarithm of a lognormal coefficient, and which are standard deviations.
E = struct('names', {{}}, 'b', [], 'se', [], 'V', [], 'map', [], 'model', [], 'source', '', 'respondents', [], 'logScale', [], 'isSpread', []);
if ischar(in) || (isstring(in) && isscalar(in))
    file = char(in);
    if ~isfile(file)
        dd_err('update:estimates', 'File with the estimates not found: %s', file);
    end
    [~, nm, ext] = fileparts(file);
    E.source = [nm ext];
    switch lower(ext)
        case '.json'
            try
                in = jsondecode(fileread(file));
            catch err
                dd_err('update:estimates', 'Cannot read %s as JSON (%s).', file, err.message);
            end
        case '.mat'
            S = load(file);
            fn = fieldnames(S);
            if isfield(S, 'Results')
                in = S.Results;
            elseif isscalar(fn)
                in = S.(fn{1});
            else
                dd_err('update:estimates', '%s holds several variables (%s); save the result of the estimation as Results, or pass the struct itself.', ...
                    file, strjoin(fn, ', '));
            end
        case {'.csv', '.xlsx', '.xls', '.txt'}
            in = readtable(file, 'VariableNamingRule', 'preserve');
        otherwise
            dd_err('update:estimates', 'Unknown type of file with estimates ''%s''. Use .json, .csv, .xlsx or .mat.', ext);
    end
end
if istable(in)
    E = fromTable(in, E);
elseif isstruct(in) && isscalar(in) && (isDCE(in) || any(structfun(@isDCE, in)))
    E = fromDCE(in, field, E);
elseif isstruct(in)
    E = fromStruct(in, E);
else
    dd_err('update:estimates', 'The estimates must be a struct, a table or a file (.json, .csv, .xlsx, .mat); see the help of dce_update.');
end
n = numel(E.names);
E.names = strtrim(E.names(:)');
E.b = double(E.b(:));
if n == 0
    dd_err('update:estimates', 'The estimates are empty.');
end
if numel(E.b) ~= n || ~isreal(E.b) || any(~isfinite(E.b))
    dd_err('update:estimates', 'The estimates must hold one finite number for each of the %d names (%d given).', n, numel(E.b));
end
if numel(unique(E.names)) < n
    [~, first] = unique(E.names, 'stable');
    dup = unique(E.names(setdiff(1:n, first)));
    dd_err('update:estimates', 'The estimates list %s more than once.', strjoin(dup, ', '));
end
if ~isempty(E.se)
    E.se = double(E.se(:));
    if numel(E.se) ~= n || ~isreal(E.se) || any(E.se < 0) || any(isinf(E.se))
        dd_err('update:estimates', 'The standard errors must be one non-negative number for each of the %d estimates (NaN where there is none).', n);
    end
end
if ~isempty(E.V)
    V = double(E.V);
    if ~isnumeric(E.V) || ~isreal(V) || ~isequal(size(V), [n n]) || any(~isfinite(V(:)))
        dd_err('update:estimates', ['The covariance matrix of the estimates must be a %d-by-%d matrix of finite numbers, rows and columns in the ' ...
            'order of the names. For estimates without a variance give the standard errors (se) instead.'], n, n);
    end
    s = sqrt(max(diag(V), 0));
    if any(diag(V) < 0) || any(abs(V - V') > 1e-8 * (s * s'), 'all')
        dd_err('update:estimates', 'The covariance matrix of the estimates is not symmetric with a non-negative diagonal. Check that all of it was copied.');
    end
    k = find(s == 0 & any(V ~= 0, 2), 1);
    if ~isempty(k)
        % looked at before the estimates without a variance are set aside: afterwards the matrix that is left can be valid
        dd_err('update:estimates', ['The covariance matrix of the estimates cannot be one: %s has the variance 0 and a covariance with another ' ...
            'estimate that is not 0. An estimate without a variance has a row and a column of zeros. Check that all of the matrix was copied, ' ...
            'in the order of the names.'], E.names{k});
    end
    if ~isempty(E.se) && any(abs(E.se - s) > 0.01 * s + 1e-12 & isfinite(E.se))
        k = find(abs(E.se - s) > 0.01 * s + 1e-12 & isfinite(E.se), 1);
        dd_err('update:estimates', ['The standard errors and the covariance matrix of the estimates disagree (%s: se %.6g, square root of its ' ...
            'variance %.6g). Give one of the two, or check the order of the rows.'], E.names{k}, E.se(k), s(k));
    end
    E.V = (V + V') / 2;
    E.se = s;
end
end

function tf = isDCE(s)
tf = isstruct(s) && isscalar(s) && all(isfield(s, {'bhat', 'EstimOpt'}));
end

function E = fromStruct(in, E)
% {names, estimates, se | covariance}, or coefficients: a list of {name, estimate, se}
if ~isscalar(in) && all(isfield(in, {'name', 'estimate'}))
    in = struct('coefficients', in);          % a bare list of objects
end
if ~isscalar(in)
    dd_err('update:estimates', 'The estimates must be one struct (or JSON object) with the fields names and estimates.');
end
known = {'names', 'estimates', 'se', 'covariance', 'coefficients', 'map', 'model', 'source', 'respondents', 'notes'};
extra = setdiff(fieldnames(in), known);
if ~isempty(extra)
    dd_err('update:estimates', 'The estimates have an unknown field ''%s''. Known fields: %s.', extra{1}, strjoin(known, ', '));
end
if isfield(in, 'coefficients') && ~isempty(in.coefficients)
    if any(isfield(in, {'names', 'estimates', 'se'}))
        dd_err('update:estimates', 'Give the estimates either as names, estimates and se, or as the list coefficients, not both.');
    end
    c = in.coefficients;
    if isstruct(c), c = num2cell(c(:)); end
    if ~iscell(c) || ~all(cellfun(@(x) isstruct(x) && isscalar(x) && all(isfield(x, {'name', 'estimate'})), c))
        dd_err('update:estimates', 'coefficients must be a list of objects with the fields name and estimate (and se).');
    end
    n = numel(c);
    E.names = cell(1, n);
    E.b = nan(n, 1);
    se = nan(n, 1);
    for i = 1:n
        bad = setdiff(fieldnames(c{i}), {'name', 'estimate', 'se'});
        if ~isempty(bad)
            dd_err('update:estimates', 'An entry of coefficients has an unknown field ''%s''. Known fields: name, estimate, se.', bad{1});
        end
        E.names{i} = textOf(c{i}.name, 'name in coefficients');
        E.b(i) = numberOf(c{i}.estimate, sprintf('estimate of %s', E.names{i}));
        if isfield(c{i}, 'se') && ~isempty(c{i}.se)
            se(i) = numberOf(c{i}.se, sprintf('se of %s', E.names{i}));
        end
    end
    if any(isfinite(se)), E.se = se; end
else
    if ~all(isfield(in, {'names', 'estimates'}))
        dd_err('update:estimates', 'The estimates need the fields names and estimates (and se or covariance); fields given: %s.', strjoin(fieldnames(in), ', '));
    end
    nm = in.names;
    if ischar(nm), nm = {nm}; end
    if isstring(nm), nm = cellstr(nm); end
    if ~iscell(nm) || ~all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), nm(:)))
        dd_err('update:estimates', 'names must be a list of text values, one for each estimate.');
    end
    E.names = cellfun(@char, nm(:)', 'UniformOutput', false);
    if ~isnumeric(in.estimates)
        dd_err('update:estimates', 'estimates must be numbers, one for each name.');
    end
    E.b = in.estimates;
    if isfield(in, 'se') && ~isempty(in.se)
        if ~isnumeric(in.se)
            dd_err('update:estimates', 'se must be numbers, one for each name.');
        end
        E.se = in.se;
    end
end
if isfield(in, 'covariance') && ~isempty(in.covariance)
    if ~isnumeric(in.covariance)
        dd_err('update:estimates', 'covariance must be a square matrix of numbers (in JSON a list of rows of equal length).');
    end
    E.V = in.covariance;
end
if isfield(in, 'map'), E.map = in.map; end
if isfield(in, 'model'), E.model = in.model; end
if isfield(in, 'respondents'), E.respondents = in.respondents; end
if isfield(in, 'source') && ~isempty(in.source)
    E.source = textOf(in.source, 'source');
end
end

function E = fromTable(T, E)
vn = lower(regexprep(T.Properties.VariableNames, '[^A-Za-z]', ''));
iN = find(ismember(vn, {'name', 'names', 'parameter', 'parameters', 'coefficient', 'coefficients', 'variable', 'var'}), 1);
iB = find(ismember(vn, {'estimate', 'estimates', 'coef', 'coeff', 'value', 'b', 'beta'}), 1);
iS = find(ismember(vn, {'se', 'stderr', 'sterr', 'std', 'standarderror', 'standarderrors'}), 1);
if isempty(iN) || isempty(iB)
    dd_err('update:estimates', ['A table of estimates needs a column of names (name, parameter or coefficient) and a column of values (estimate, ' ...
        'coef or value), and may have one of standard errors (se); its columns are %s.'], strjoin(T.Properties.VariableNames, ', '));
end
nm = T{:, iN};
if isstring(nm) || iscategorical(nm), nm = cellstr(nm); end
if ~iscellstr(nm)
    dd_err('update:estimates', 'The column of names in the table of estimates must be text.');
end
E.names = nm(:)';
if ~isnumeric(T{:, iB}) || (~isempty(iS) && ~isnumeric(T{:, iS}))
    dd_err('update:estimates', 'The estimates and standard errors in the table must be numbers.');
end
E.b = T{:, iB};
if ~isempty(iS), E.se = T{:, iS}; end
end

function E = fromDCE(R, field, E)
% A result of the estimation package DCE (github.com/czaj/DCE): the first NVarA
% entries of bhat are the coefficients of the columns of Xa, named by
% EstimOpt.NamesA, and ihess is their covariance matrix. In MXL with
% uncorrelated coefficients (MXL_d) the next NVarA are the standard deviations.
if ~isDCE(R)
    fn = fieldnames(R);
    cand = fn(cellfun(@(f) isDCE(R.(f)), fn));
    cand = setdiff(cand, {'MNL0'}, 'stable');
    if ~isempty(field)
        if ~isfield(R, field) || ~isDCE(R.(field))
            dd_err('update:results', 'The results have no model ''%s''. Models: %s.', field, strjoin(cand, ', '));
        end
    elseif isscalar(cand)
        field = cand{1};
    elseif any(strcmp(cand, 'MNL'))
        field = 'MNL';
    else
        dd_err('update:results', 'The results hold several models (%s). Name one with ''Field''.', strjoin(cand, ', '));
    end
    R = R.(field);
    if isempty(E.source), E.source = 'results of the package DCE'; end
    E.source = sprintf('%s (%s)', E.source, field);
elseif isempty(E.source)
    E.source = 'a result of the package DCE';
end
O = R.EstimOpt;
num = @(f) isfield(O, f) && ~isempty(O.(f)) && any(O.(f)(:) ~= 0);
if num('WTP_space')
    dd_err('update:results', ['The model was estimated in WTP space: its coefficients are willingness to pay, not utilities, and cannot be priors ' ...
        'of a utility function. Estimate the pilot model in preference space, or convert the estimates and their covariance matrix yourself ' ...
        '(coefficient = WTP x cost coefficient, delta method) and pass them as a struct.']);
end
bad = {'NVarM', 'covariates of the means (Xm)'; 'NVarS', 'covariates of scale (Xs)'; 'NVarNLT', 'transformed attributes (NLTVariables)'; ...
    'Spike', 'probability masses (Spike)'; 'ExpB', 'exponentiated parameters (ExpB)'};
for i = 1:size(bad, 1)
    if num(bad{i, 1})
        dd_err('update:results', ['The model has %s; its coefficients are then not those of the utility functions of a design specification. ' ...
            'Pass the estimates that are (names, estimates and covariance matrix) as a struct.'], bad{i, 2});
    end
end
if ~isfield(O, 'NVarA') || ~isfield(R, 'ihess')
    dd_err('update:results', 'The results have no EstimOpt.NVarA or no ihess; they do not look like a model of the package DCE.');
end
% An estimation that failed must not become priors, least of all fixed ones that look certain. The package says so
% in its diagnostics (versions that write them), and a failed Hessian leaves no standard error at all.
asStruct = 'If these estimates are to be used all the same, pass names, estimates and standard errors as a struct.';
dg = struct();
if isfield(R, 'diagnostics') && isstruct(R.diagnostics) && isscalar(R.diagnostics), dg = R.diagnostics; end
if isfield(dg, 'Identified') && isequal(dg.Identified, false)
    dd_err('update:results', ['The package DCE reports that this model is not identified by the data (Results.diagnostics.Identified is false), ' ...
        'so its estimates are no basis for priors. Simplify the model or collect more data. %s'], asStruct);
end
if isfield(R, 'HessDiagnostics') && isstruct(R.HessDiagnostics) && isfield(R.HessDiagnostics, 'ValidInference') && isequal(R.HessDiagnostics.ValidInference, false)
    dd_err('update:results', ['The package DCE reports that this model has no valid standard errors (Results.HessDiagnostics.ValidInference is ' ...
        'false: the Hessian at the estimates cannot be inverted to a covariance matrix). Check the estimation before it becomes priors. %s'], asStruct);
end
if isfield(dg, 'MaxNewtonStepSE') && isnumeric(dg.MaxNewtonStepSE) && isscalar(dg.MaxNewtonStepSE) && dg.MaxNewtonStepSE > 0.1
    dd_err('update:results', ['The estimation did not converge: a Newton step at the estimates is %.3g standard errors long ' ...
        '(Results.diagnostics.MaxNewtonStepSE; the package DCE warns above 0.1). Estimate the model again, starting from these values. %s'], ...
        dg.MaxNewtonStepSE, asStruct);
end
if num('RobustStd')
    dd_err('update:results', ['The model was estimated with RobustStd = 1, so ihess holds the robust (sandwich) covariance matrix and not the ' ...
        'inverse of the Hessian. The priors take the covariance of the estimates from the inverse of the observed Hessian: estimate the model ' ...
        'with EstimOpt.RobustStd = 0. If the robust covariance is what the prior should have, pass names, estimates and that covariance ' ...
        'matrix as a struct.']);
end
nA = O.NVarA;
b = double(R.bhat(:));
if isfield(O, 'NamesA') && iscell(O.NamesA) && numel(O.NamesA) == nA
    nmA = cellfun(@(x) strtrim(char(string(x))), O.NamesA(:)', 'UniformOutput', false);
else
    nmA = arrayfun(@(i) sprintf('x%d', i), 1:nA, 'UniformOutput', false);         % no names: the columns of Xa in their order
end
V = double(R.ihess);
if numel(b) == nA
    take = 1:nA;
    names = nmA;
elseif numel(b) == 2 * nA && isfield(O, 'FullCov') && isequal(O.FullCov, 0) && isfield(O, 'Dist') && numel(O.Dist) == nA && all(ismember(O.Dist(:), [-1 0 1]))
    rnd = reshape(O.Dist(:) >= 0, 1, []);
    take = [1:nA, nA + find(rnd)];
    names = [nmA, cellfun(@(s) ['sd(' s ')'], nmA(rnd), 'UniformOutput', false)];
else
    dd_err('update:results', ['Only two models of the package DCE can be read directly: MNL, and MXL with uncorrelated coefficients (FullCov = 0) ' ...
        'that are fixed, normal or lognormal. This result has %d parameters for %d attributes. With correlated coefficients the parameters ' ...
        'are a Cholesky factor: pass the means, the standard deviations and their covariance matrix as a struct.'], numel(b), nA);
end
E.names = names;
E.b = b(take);
E.isSpread = reshape(take > nA, [], 1);
E.logScale = false(numel(take), 1);
if numel(b) == 2 * nA
    attr = take(:);
    attr(E.isSpread) = attr(E.isSpread) - nA;
    E.logScale = reshape(double(O.Dist(attr)) == 1, [], 1);        % mean and standard deviation of the logarithm
end
if isequal(size(V), [numel(b) numel(b)]) && all(isfinite(V(take, take)), 'all')
    E.V = V(take, take);
elseif isfield(R, 'std') && numel(R.std) == numel(b) && any(isfinite(R.std(take)) & R.std(take) > 0)
    E.se = double(R.std(take));               % some parameters have no standard error (NaN): they get fixed priors
else
    dd_err('update:results', ['The result has no standard error for any of its coefficients (ihess and std are missing or not finite), as after ' ...
        'an estimation whose Hessian could not be inverted. Check the estimation before it becomes priors. %s'], asStruct);
end
if isfield(O, 'NP') && isscalar(O.NP), E.respondents = double(O.NP); end
end

function t = textOf(v, what)
if ~(ischar(v) || (isstring(v) && isscalar(v)))
    dd_err('update:estimates', 'The %s must be text.', what);
end
t = char(v);
end

function x = numberOf(v, what)
if ~(isnumeric(v) && isscalar(v))
    dd_err('update:estimates', 'The %s must be one number.', what);
end
x = double(v);
end

% =============================================================================
function map = readMap(in)
% Rows {coefficient, estimate, scale} as a struct array.
map = struct('coefficient', {}, 'estimate', {}, 'scale', {});
if isempty(in)
    return
end
if ischar(in) || (isstring(in) && isscalar(in))
    file = char(in);
    if ~isfile(file)
        dd_err('update:map', 'Map file not found: %s', file);
    end
    try
        in = jsondecode(fileread(file));
    catch err
        dd_err('update:map', 'Cannot read %s as JSON (%s).', file, err.message);
    end
end
rows = {};
if iscell(in) && ismatrix(in) && any(size(in, 2) == [2 3]) && all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), in(:, 1:2)), 'all')
    for i = 1:size(in, 1)
        r = struct('coefficient', in{i, 1}, 'estimate', in{i, 2}, 'scale', 1);
        if size(in, 2) == 3 && ~isempty(in{i, 3}), r.scale = in{i, 3}; end
        rows{end + 1} = r; %#ok<AGROW>
    end
elseif isstruct(in)
    rows = num2cell(in(:))';
elseif iscell(in) && all(cellfun(@isstruct, in(:)))
    rows = in(:)';
else
    dd_err('update:map', ['Map must be a cell array with the rows {coefficient, estimate} or {coefficient, estimate, scale}, or a list of ' ...
        'structs (JSON objects) with the fields coefficient, estimate and scale.']);
end
for i = 1:numel(rows)
    r = rows{i};
    if ~isscalar(r) || ~all(isfield(r, {'coefficient', 'estimate'})) || ~isempty(setdiff(fieldnames(r), {'coefficient', 'estimate', 'scale'}))
        dd_err('update:map', 'An entry of Map needs the fields coefficient and estimate, and may have scale.');
    end
    s = 1;
    if isfield(r, 'scale') && ~isempty(r.scale), s = r.scale; end
    if ~(isnumeric(s) && isscalar(s) && isreal(s) && isfinite(s) && s ~= 0)
        dd_err('update:map', 'Map: the scale of %s must be a number other than zero.', char(r.coefficient));
    end
    if ~(ischar(r.coefficient) || isstring(r.coefficient)) || ~(ischar(r.estimate) || isstring(r.estimate))
        dd_err('update:map', 'Map: coefficient and estimate must be names (text).');
    end
    map(end + 1) = struct('coefficient', strtrim(char(r.coefficient)), 'estimate', strtrim(char(r.estimate)), 'scale', double(s)); %#ok<AGROW>
end
if numel(unique({map.coefficient})) < numel(map)
    dd_err('update:map', 'Map names a coefficient twice.');
end
end

function mlist = modelIndices(C, which)
if ischar(which) || (isstring(which) && isscalar(which))
    which = {char(which)};
elseif isstring(which)
    which = cellstr(which);
elseif isnumeric(which)
    which = num2cell(which(:)');
end
if ~iscell(which) || isempty(which)
    dd_err('update:model', 'Option Model must be the name or the number of a model, or a list of them.');
end
mlist = zeros(1, numel(which));
for i = 1:numel(which)
    w = which{i};
    if ischar(w) || (isstring(w) && isscalar(w))
        m = find(strcmp(char(w), {C.model.name}));
        if numel(m) > 1
            dd_err('update:model', 'The specification has %d models called ''%s'' (models %s). Give Model the number of the one that is meant.', ...
                numel(m), char(w), strjoin(arrayfun(@(k) sprintf('%d', k), m, 'UniformOutput', false), ', '));
        end
        if isempty(m)
            dd_err('update:model', 'Model ''%s'' is not in the specification (%s).', char(w), strjoin({C.model.name}, ', '));
        end
    elseif isnumeric(w) && isscalar(w) && w >= 1 && w <= C.M && w == round(w)
        m = w;
    else
        dd_err('update:model', 'Option Model must be the name or the number (1 to %d) of a model.', C.M);
    end
    mlist(i) = m;
end
mlist = unique(mlist, 'stable');
end

function [src, scl, usedMap] = matchNames(Mm, names, map)
% src(t): the estimate that parameter t of the model takes (0: none); scl(t): its multiplier.
T = Mm.thNames;
src = zeros(Mm.Pt, 1);
scl = ones(Mm.Pt, 1);
usedMap = false(numel(map), 1);
for i = 1:numel(map)
    t = find(strcmp(map(i).coefficient, T), 1);
    if isempty(t)
        continue                    % a parameter of another model of the list, or of none (checked by the caller)
    end
    s = find(strcmp(map(i).estimate, names), 1);
    if isempty(s)
        dd_err('update:map', 'Map gives %s the estimate ''%s'', which the estimates do not hold. Estimates given: %s.', ...
            map(i).coefficient, map(i).estimate, strjoin(names, ', '));
    end
    if any(src == s)
        dd_err('update:map', 'Map gives the estimate ''%s'' to two coefficients.', map(i).estimate);
    end
    src(t) = s;
    scl(t) = map(i).scale;
    usedMap(i) = true;
end
% Names that are equal first, for all parameters, then names that differ in case, then names that differ in
% spaces, underscores and brackets as well. A weaker rule never takes an estimate that a stronger one gives to
% another parameter. A minus sign and a decimal point always count: b_q[-1] is not b_q[1], and -cost is not cost.
plain = @(c) lower(regexprep(c, '[\s_\[\]\(\)]', ''));
for rule = 1:3
    targets = find(src == 0)';
    free = setdiff(1:numel(names), src(src > 0));
    if isempty(free) || isempty(targets), break, end
    left = T(targets);
    right = names(free);
    if rule == 2
        left = lower(left);
        right = lower(right);
    elseif rule == 3
        left = plain(left);
        right = plain(right);
    end
    for j = 1:numel(targets)
        hits = find(strcmp(left{j}, right));
        if isempty(hits), continue, end
        same = targets(strcmp(left{j}, left));
        if numel(hits) > 1
            dd_err('update:unknown', 'The estimates %s could all be %s. Name the estimates as the coefficients, or pass ''Map''.', ...
                strjoin(names(free(hits)), ', '), T{targets(j)});
        elseif numel(same) > 1
            dd_err('update:unknown', 'The estimate %s could be %s. Name the estimates as the coefficients, or pass ''Map''.', ...
                names{free(hits)}, strjoin(T(same), ' or '));
        end
        src(targets(j)) = free(hits);
    end
end
end

% =============================================================================
function mdl = getModel(spec, m)
if isfield(spec, 'model')
    mdl = spec.model;
elseif iscell(spec.models)
    mdl = spec.models{m};
else
    mdl = spec.models(m);
end
end

function spec = setModel(spec, m, mdl)
if isfield(spec, 'model')
    spec.model = mdl;
    return
end
if isstruct(spec.models)
    spec.models = num2cell(spec.models(:))';     % the models no longer have the same fields
end
spec.models{m} = mdl;
end

function spec = forceDraws(spec, mlist)
% The draws of the comparison are those of the Bayesian priors also where the design is optimised at their means.
for m = mlist
    mdl = getModel(spec, m);
    if isfield(mdl, 'stat') && strcmpi(char(mdl.stat), 'fixed')
        mdl.stat = 'mean';
        spec = setModel(spec, m, mdl);
    end
end
end

function [spec, tab, notes] = buildSpec(spec, C0, M, E, mode)
% The specification with the estimates as priors. mode: 'fixed', 'independent'
% (N(estimate, sd) for each parameter) or 'correlated' (priorCovariance).
notes = {};
tab = table();
dn = {'', 'normal', 'lognormal', 'uniform', 'triangular'};
for i = 1:numel(M)
    m = M(i).m;
    Mm = C0.model(m);
    P = Mm.P;
    got = M(i).src > 0;
    th = M(i).th;
    sdv = M(i).sd;
    bayes = ~strcmp(mode, 'fixed') & got & isfinite(sdv) & sdv > 0;
    noSE = got & ~bayes & ~strcmp(mode, 'fixed');
    if any(noSE)
        notes{end + 1} = sprintf('Model %s: %s has no standard error, so its prior is fixed at the estimate.', Mm.name, strjoin(Mm.thNames(noSE), ', ')); %#ok<AGROW>
    end
    inOld = false(Mm.Pt, 1);                      % members of a correlated prior that the specification already had
    if ~isempty(Mm.pcov)
        inOld([Mm.pcov.par(~Mm.pcov.spread), P + arrayfun(@(p) find(Mm.ridx == p), Mm.pcov.par(Mm.pcov.spread))]) = true;
    end
    keepOld = inOld & ~got;
    mdl = getModel(spec, m);
    pri = struct();
    if isfield(mdl, 'priors') && isstruct(mdl.priors), pri = mdl.priors; end
    rnd = struct();
    if isfield(mdl, 'random') && isstruct(mdl.random), rnd = mdl.random; end
    newText = cell(Mm.Pt, 1);
    for ri = 1:numel(Mm.reg)
        r = Mm.reg(ri);
        ix = r.idx(:)';
        % ---- means
        if any(got(ix)) || any(inOld(ix))
            ent = cell(1, numel(ix));
            for k = 1:numel(ix)
                p = ix(k);
                if got(p) && bayes(p) && strcmp(mode, 'independent')
                    ent{k} = sprintf('N(%s, %s)', num(th(p)), num(sdv(p)));
                elseif got(p) || keepOld(p)
                    ent{k} = th(p);
                else
                    ent{k} = priorText(Mm.bdist(p), Mm.ba(p), Mm.bb(p), Mm.b0(p));
                end
                newText{p} = shown(th(p), sdv(p), bayes(p), mode);
            end
            pri.(r.name) = pack(ent);
            mdl = stripInline(mdl, r.name);
        end
        % ---- spreads
        sx = ix(Mm.rdist(ix) > 0);
        tx = P + arrayfun(@(p) find(Mm.ridx == p), sx);
        if ~isempty(sx) && (any(got(tx)) || any(inOld(tx)))
            ent = cell(1, numel(ix));
            for k = 1:numel(ix)
                p = ix(k);
                if Mm.rdist(p) == 0
                    ent{k} = 'fixed';
                    continue
                end
                t = P + find(Mm.ridx == p);
                if got(t) && bayes(t) && strcmp(mode, 'independent')
                    sp = sprintf('N(%s, %s)', num(th(t)), num(sdv(t)));
                elseif got(t) || keepOld(t)
                    sp = num(th(t));
                else
                    sp = priorText(Mm.sdist(p), Mm.sa(p), Mm.sb(p), Mm.s0(p));
                    if isnumeric(sp), sp = num(sp); end
                end
                sgn = '';
                if Mm.rsign(p) < 0, sgn = '-'; end
                ent{k} = sprintf('%s%s(%s)', sgn, dn{Mm.rdist(p) + 1}, sp);
                newText{t} = shown(th(t), sdv(t), bayes(t), mode);
            end
            if isscalar(ent), ent = ent{1}; end
            rnd.(r.name) = ent;
        end
    end
    mdl.priors = pri;
    if ~isempty(fieldnames(rnd)), mdl.random = rnd; end
    if isfield(mdl, 'priorCovariance'), mdl = rmfield(mdl, 'priorCovariance'); end
    if strcmp(mode, 'correlated') && any(bayes)
        sub = bayes(got);                          % M(i).V has the rows of the parameters with an estimate
        mdl.priorCovariance = struct('names', {reshape(Mm.thNames(bayes), 1, [])}, 'matrix', M(i).V(sub, sub));
    end
    if any(keepOld)
        % Parameters of a correlated prior that get no estimate keep their part of its covariance matrix (Mm.pcov
        % lists its members in the order of the parameters). The estimates say nothing about their covariances
        % with the parameters that are updated, so these are zero from now on.
        saved = keepOld(inOld);
        V0 = Mm.pcov.V(saved, saved);
        names0 = reshape(Mm.thNames(keepOld), 1, []);
        if isfield(mdl, 'priorCovariance')
            V0 = blkdiag(V0, mdl.priorCovariance.matrix);
            names0 = [names0, mdl.priorCovariance.names];
        end
        mdl.priorCovariance = struct('names', {names0}, 'matrix', V0);
        if any(~saved) && any(Mm.pcov.V(saved, ~saved) ~= 0, 'all')
            notes{end + 1} = sprintf(['Model %s: %s keep the covariances that their correlated prior had among them. Their covariances with ' ...
                'the parameters that were updated (%s) are set to zero, because the estimates say nothing about them.'], ...
                Mm.name, strjoin(Mm.thNames(keepOld), ', '), strjoin(Mm.thNames(inOld & got), ', ')); %#ok<AGROW>
        end
    end
    spec = setModel(spec, m, mdl);
    % ---- one row per parameter for the summary
    before = [Mm.b0; Mm.s0(Mm.ridx)];
    est = nan(Mm.Pt, 1);
    se = nan(Mm.Pt, 1);
    srcName = repmat({''}, Mm.Pt, 1);
    est(got) = E.b(M(i).src(got));
    if ~isempty(E.se), se(got) = E.se(M(i).src(got)); end
    srcName(got) = E.names(M(i).src(got));
    for t = find(~got)'
        newText{t} = '(kept)';
    end
    psd = nan(Mm.Pt, 1);
    psd(bayes) = sdv(bayes);
    tab = [tab; table(repmat({Mm.name}, Mm.Pt, 1), Mm.thNames(:), before, srcName, est, se, M(i).scale, th, psd, newText, ...
        'VariableNames', {'Model', 'Parameter', 'PriorBefore', 'EstimateName', 'Estimate', 'SE', 'Scale', 'PriorMean', 'PriorSD', 'NewPrior'})]; %#ok<AGROW>
end
end

function v = pack(ent)
% One entry of priors: a number, a vector, a text, or a list of numbers and texts.
if all(cellfun(@isnumeric, ent))
    v = [ent{:}];
elseif isscalar(ent)
    v = ent{1};
else
    v = ent;
end
end

function t = shown(mean0, sd, bayes, mode)
% The new prior of a parameter as the summary shows it (the specification holds all digits).
if ~bayes
    t = sprintf('%.5g', mean0);
elseif strcmp(mode, 'correlated')
    t = sprintf('N(%.5g, %.4g), correlated', mean0, sd);
else
    t = sprintf('N(%.5g, %.4g)', mean0, sd);
end
end

function v = priorText(dist, a, b, mean0)
% A prior as the specification writes it.
switch dist
    case 1, v = sprintf('N(%s, %s)', num(a), num(b));
    case 2, v = sprintf('U(%s, %s)', num(a), num(b));
    otherwise, v = mean0;
end
end

function s = num(x)
s = sprintf('%.15g', x);
end

function mdl = stripInline(mdl, par)
% Take an inline prior, par[0.3] or par.dummy[0.3|0.6], out of the utility strings: the prior is now in priors.
if ~isfield(mdl, 'utility') || ~isstruct(mdl.utility)
    return
end
fu = fieldnames(mdl.utility);
for i = 1:numel(fu)
    u = mdl.utility.(fu{i});
    if ischar(u) || (isstring(u) && isscalar(u))
        mdl.utility.(fu{i}) = regexprep(char(u), ['(?<![A-Za-z0-9_])(' regexptranslate('escape', par) '(\.(dummy|effects|linear|d|e))?)\s*\[[^\]]*\]'], '$1');
    end
end
end

% =============================================================================
function cmp = compare(rOld, rNew, specDraw, kept, pass, mlist)
% Old against new: reported values, values at the estimates and values over the draws of the Bayesian prior.
cmp = struct('model', {}, 'type', {}, 'updated', {}, 'parameters', {}, 'priorMeans', {}, 'DerrorOld', {}, 'DerrorNew', {}, ...
    'DerrorAtEstimatesOld', {}, 'DerrorAtEstimatesNew', {}, 'seOld', {}, 'seNew', {}, 'respondentsOld', {}, 'respondentsNew', {}, ...
    'weakestOld', {}, 'weakestNew', {}, 'draws', {});
ref = rNew;
if isempty(ref), ref = rOld; end
if isempty(ref)
    return
end
pdOld = [];
pdNew = [];
if ~isempty(specDraw)
    if ~isempty(rOld), pdOld = perDraw(specDraw, rOld, pass); end
    if ~isempty(rNew) && ~kept, pdNew = perDraw(specDraw, rNew, pass); end
    if kept, pdNew = pdOld; end
end
for m = 1:numel(ref.models)
    c = struct('model', ref.models(m).name, 'type', ref.models(m).type, 'updated', any(mlist == m), ...
        'parameters', {ref.models(m).parameters(:)'}, 'priorMeans', ref.models(m).prior(:)', ...
        'DerrorOld', NaN, 'DerrorNew', NaN, 'DerrorAtEstimatesOld', NaN, 'DerrorAtEstimatesNew', NaN, 'seOld', [], 'seNew', [], ...
        'respondentsOld', NaN, 'respondentsNew', NaN, 'weakestOld', '', 'weakestNew', '', 'draws', []);
    if ~isempty(rOld)
        r = rOld.models(m);
        c.DerrorOld = r.Derror;
        c.DerrorAtEstimatesOld = r.DerrorFixed;
        c.seOld = r.se(:)';
        [c.respondentsOld, c.weakestOld] = needed(rOld, m);
    end
    if ~isempty(rNew)
        r = rNew.models(m);
        c.DerrorNew = r.Derror;
        c.DerrorAtEstimatesNew = r.DerrorFixed;
        c.seNew = r.se(:)';
        [c.respondentsNew, c.weakestNew] = needed(rNew, m);
    end
    d = struct('n', 0, 'DerrorMeanOld', NaN, 'DerrorMeanNew', NaN, 'shareNewBetter', NaN, 'ratioMedian', NaN, 'ratioQ05', NaN, 'ratioQ95', NaN, ...
        'seMeanOld', [], 'seMeanNew', [], 'respondentsMedianOld', NaN, 'respondentsMedianNew', NaN, 'shareNewFewerRespondents', NaN, ...
        'nComparableRespondents', 0);
    if ~isempty(pdOld) && ~isempty(pdOld(m).D)
        d.n = numel(pdOld(m).D);
        d.DerrorMeanOld = mean(pdOld(m).D);
        d.seMeanOld = mean(pdOld(m).se, 2, 'omitnan')';
        d.respondentsMedianOld = median(pdOld(m).respondents, 'omitnan');
    end
    if ~isempty(pdNew) && ~isempty(pdNew(m).D)
        d.n = numel(pdNew(m).D);
        d.DerrorMeanNew = mean(pdNew(m).D);
        d.seMeanNew = mean(pdNew(m).se, 2, 'omitnan')';
        d.respondentsMedianNew = median(pdNew(m).respondents, 'omitnan');
    end
    if ~isempty(pdOld) && ~isempty(pdNew) && ~isempty(pdOld(m).D) && numel(pdOld(m).D) == numel(pdNew(m).D)
        ratio = pdNew(m).D ./ pdOld(m).D;
        ratio(isinf(pdNew(m).D) & isinf(pdOld(m).D)) = 1;          % neither design identifies the model at this draw
        d.shareNewBetter = mean(pdNew(m).D < pdOld(m).D);
        rs = sort(ratio(~isnan(ratio)));
        d.ratioMedian = dd_quant(rs, 0.5);
        d.ratioQ05 = dd_quant(rs, 0.05);
        d.ratioQ95 = dd_quant(rs, 0.95);
        % the share is taken over the draws in which both designs have a number of respondents; how many these are is reported with it
        both = isfinite(pdOld(m).respondents) & isfinite(pdNew(m).respondents);
        d.nComparableRespondents = nnz(both);
        if any(both)
            d.shareNewFewerRespondents = mean(pdNew(m).respondents(both) < pdOld(m).respondents(both));
        end
    end
    if d.n > 0
        c.draws = d;
    end
    cmp(end + 1) = c; %#ok<AGROW>
end
end

function [n, weakest] = needed(R, m)
% Respondents that model m needs, from R.sampleSize. dd_result writes one entry for every model that has a finite
% S-estimate, in the order of the models; the entry is found by counting and not by the name, which two models
% can share.
n = NaN;
weakest = '';
if ~isfield(R, 'sampleSize') || isempty(R.sampleSize)
    return
end
has = arrayfun(@(r) any(isfinite(r.Sestimate(logical(r.inCriterion)))), R.models);
if has(m) && numel(R.sampleSize) == nnz(has)
    k = nnz(has(1:m));
    n = R.sampleSize(k).respondents;
    weakest = R.sampleSize(k).weakest;
end
end

function pd = perDraw(spec, R, args)
% For every prior draw of every Bayesian model: D-error, standard errors for one
% replication of the design, and respondents for a t-ratio of 1.96 on the
% parameters of the criterion that have a non-zero prior mean. The draws are
% those of the reported values (dd_measures), so the mean of D is the reported
% Bayesian D-error.
S = R.rows;
y = R.blocks(:);
nb = max(y);
es = spec;
es.rows = S;
if nb > 1
    es.blocks = nb;
elseif isfield(es, 'blocks')
    es = rmfield(es, 'blocks');
end
C = dd_compile(es, true, accumarray(y, 1));
o = dd_options(C.spec, args{:});
D = R.levels;
nIS = o.EvalPanelDraws * strcmp(o.PanelIntegration, 'importance');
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
    nSim = max(min(nSim, 2000), ceil(nSim / o.PanelBayesDraws));
end
DR = dd_draws(C, nB, o.EvalRandomDraws, o.Seed + 1, o.DrawType, nSim, nIS);
pd = struct('D', cell(1, C.M), 'se', [], 'respondents', []);
for m = 1:C.M
    Mm = C.model(m);
    if strcmp(Mm.stat, 'fixed')
        continue
    end
    DR(m).fill = true;
    rsub = 1:DR(m).R;
    if strcmp(Mm.type, 'rppanel')
        rsub = 1:min(DR(m).R, o.PanelBayesDraws);
    end
    I = dd_designinfo(C, m, D, y, DR(m), o, rsub);
    [~, fr] = dd_crit(I, Mm, 'd');
    est = true(Mm.Pt, 1);
    if strcmp(Mm.exMode, 'known')
        est = Mm.eff;
    end
    xs = Mm.xs(est);
    th = [DR(m).B(:, rsub); DR(m).Sg(:, rsub)];
    se = nan(Mm.Pt, numel(rsub));
    Ie = reshape(I(est, est, 1, :), nnz(est), nnz(est), []);
    ok = isfinite(dd_logdet(Ie, xs));
    if any(ok)
        % inverted in the units of the regressors, so that attributes in very different units do no harm
        unit = xs * xs';
        Om = pageinv(Ie(:, :, ok) ./ unit) ./ unit;
        k = find(est);
        for j = 1:numel(k)
            se(k(j), ok) = sqrt(max(reshape(Om(j, j, :), 1, []), 0));
        end
    end
    N = (1.96 * se ./ abs(th)).^2;
    N(th == 0) = NaN;
    N(~Mm.eff | [Mm.b0; Mm.s0(Mm.ridx)] == 0, :) = NaN;
    k = nb;
    if strcmp(Mm.type, 'rppanel') && strcmp(C.panelUnit, 'design')
        k = 1;
    end
    pd(m).D = fr(:)';
    pd(m).se = se;
    pd(m).respondents = ceil(max(N, [], 1) * k - 1e-9);
end
end

% =============================================================================
function txt = summaryText(out)
L = {};
add = @(varargin) sprintf(varargin{:});
switch out.priors
    case 'fixed'
        how = 'fixed priors at the estimates';
    otherwise
        if out.correlated
            how = add('Bayesian priors with the covariance matrix of the estimates (standard errors x %g)', out.seMultiplier);
        else
            how = add('independent Bayesian priors (standard errors x %g)', out.seMultiplier);
        end
end
L{end + 1} = add('Update of design "%s" after a pilot: model %s, %s', out.name, strjoin(out.models, ', '), how);
if ~isempty(out.estimates.source)
    L{end + 1} = add('Estimates: %s', out.estimates.source);
end
L{end + 1} = '';
T = out.coefficients;
several = numel(unique(T.Model)) > 1;
L{end + 1} = add('  %-24s %12s %12s %10s   %s', 'Parameter', 'Prior before', 'Estimate', 's.e.', 'New prior');
for i = 1:height(T)
    nm = T.Parameter{i};
    if several, nm = [T.Model{i} ': ' nm]; end %#ok<AGROW>
    if isnan(T.Estimate(i))
        L{end + 1} = add('  %-24s %12.5g %12s %10s   %s', nm, T.PriorBefore(i), '-', '-', T.NewPrior{i}); %#ok<AGROW>
    else
        se = '-';
        if isfinite(T.SE(i)), se = add('%.4g', T.SE(i)); end
        L{end + 1} = add('  %-24s %12.5g %12.5g %10s   %s', nm, T.PriorBefore(i), T.Estimate(i), se, T.NewPrior{i}); %#ok<AGROW>
        if T.Scale(i) ~= 1
            L{end} = add('%s   (from %s, scale %g)', L{end}, T.EstimateName{i}, T.Scale(i));
        elseif ~strcmp(T.EstimateName{i}, T.Parameter{i})
            L{end} = add('%s   (from %s)', L{end}, T.EstimateName{i});
        end
    end
end
hasOld = ~isempty(out.old);
hasNew = ~isempty(out.new);
for m = 1:numel(out.comparison)
    c = out.comparison(m);
    L{end + 1} = ''; %#ok<AGROW>
    L{end + 1} = add('Model %s (%s)%s', c.model, c.type, tern(c.updated, '', ', priors not updated')); %#ok<AGROW>
    L{end + 1} = add('  %-52s %12s %12s %9s', '', tern(hasOld, 'old design', ''), tern(hasNew, tern(out.kept, 'kept', 'new design'), ''), tern(hasOld && hasNew, 'change', '')); %#ok<AGROW>
    L{end + 1} = row('D-error at the estimates', c.DerrorAtEstimatesOld, c.DerrorAtEstimatesNew, '%12.5g'); %#ok<AGROW>
    d = c.draws;
    if ~isempty(d)
        L{end + 1} = row(add('D-error, mean over %d draws of the prior', d.n), d.DerrorMeanOld, d.DerrorMeanNew, '%12.5g'); %#ok<AGROW>
    end
    L{end + 1} = row('Respondents for t = 1.96 at the estimates', c.respondentsOld, c.respondentsNew, '%12.0f'); %#ok<AGROW>
    if ~isempty(c.weakestOld) || ~isempty(c.weakestNew)
        L{end + 1} = add('  %-52s %12s %12s', '  weakest parameter', c.weakestOld, c.weakestNew); %#ok<AGROW>
    end
    if ~isempty(d)
        L{end + 1} = row('Respondents, median over the draws', d.respondentsMedianOld, d.respondentsMedianNew, '%12.0f'); %#ok<AGROW>
        if hasOld && hasNew && ~out.kept && isfinite(d.shareNewBetter)
            L{end + 1} = add('  The new design has the lower D-error in %.1f%% of the %d draws (ratio new / old: median %.3f, 5%% to 95%% %.3f to %.3f)', ...
                100 * d.shareNewBetter, d.n, d.ratioMedian, d.ratioQ05, d.ratioQ95); %#ok<AGROW>
            if isfinite(d.shareNewFewerRespondents)
                if d.nComparableRespondents == d.n
                    L{end + 1} = add('  and needs fewer respondents in %.1f%% of them.', 100 * d.shareNewFewerRespondents); %#ok<AGROW>
                else
                    L{end + 1} = add('  and needs fewer respondents in %.1f%% of the %d draws in which both designs have a number of respondents (of %d draws).', ...
                        100 * d.shareNewFewerRespondents, d.nComparableRespondents, d.n); %#ok<AGROW>
                end
            end
        end
    end
    if hasOld || hasNew
        L{end + 1} = '  Standard errors for one replication of the design, at the estimates:'; %#ok<AGROW>
        for p = 1:numel(c.parameters)
            so = NaN; sn = NaN;
            if ~isempty(c.seOld), so = c.seOld(p); end
            if ~isempty(c.seNew), sn = c.seNew(p); end
            L{end + 1} = row(['  ' c.parameters{p}], so, sn, '%12.4g'); %#ok<AGROW>
        end
    end
end
if hasOld
    ck = out.old.checks;
    L{end + 1} = '';
    L{end + 1} = add('Old design under the new priors: constraints %s; duplicate tasks %s; level frequencies %s%s', ...
        tern(ck.constraintsOK, 'OK', add('VIOLATED in %d task(s)', size(ck.violations, 1))), ...
        tern(isempty(ck.duplicateTasks), 'none', add('%d', numel(ck.duplicateTasks))), tern(ck.frequenciesOK, 'OK', 'outside the bounds'), ...
        tern(~hasNew, '', tern(out.startUsed, '; used as a start of the search', '; not used as a start of the search')));
end
for i = 1:numel(out.notes)
    L{end + 1} = ['Note: ' out.notes{i}]; %#ok<AGROW>
end
txt = strjoin(L, newline);
end

function s = row(label, a, b, fmt)
fa = '';
fb = '';
ch = '';
w = regexp(fmt, '\d+', 'match', 'once');
if isfinite(a), fa = sprintf(fmt, a); elseif isinf(a), fa = 'Inf'; end
if isfinite(b), fb = sprintf(fmt, b); elseif isinf(b), fb = 'Inf'; end
if isfinite(a) && isfinite(b) && a ~= 0
    ch = sprintf('%+.1f%%', 100 * (b / a - 1));
end
s = sprintf(['  %-52s %' w 's %' w 's %9s'], label, strtrim(fa), strtrim(fb), ch);
end

function v = tern(c, a, b)
if c, v = a; else, v = b; end
end
