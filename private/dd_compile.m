function C = dd_compile(spec, evaluating, blockSizes)
%DD_COMPILE Validate a design specification and compile it for the engine. Internal.
%   See SPEC.md for the specification format. Every problem raises an error
%   with identifier dce:spec:* and a message that names the offending field.
%   evaluating: the design exists already (level frequencies are not enforced);
%   blockSizes: the number of rows in each of its blocks. Without them the
%   blocks are those that dce_block makes, as equal as possible.

if nargin < 2
    evaluating = false;
end
if ~isstruct(spec) || ~isscalar(spec)
    dd_err('spec:type', 'The specification must be a scalar struct (or a JSON object).');
end
known = {'name', 'type', 'alternatives', 'rows', 'blocks', 'attributes', 'altLevels', 'scenario', ...
    'fixed', 'base', 'labels', 'model', 'models', 'weights', 'criterion', 'constants', 'exclude', ...
    'excludeMode', 'reject', 'require', 'dominance', 'maxProb', 'balance', 'frequency', ...
    'unique', 'mirror', 'panelUnit', 'start', 'search', 'notes', 'source', 'wtp'};
checkFields(spec, known, 'spec');

C = struct();
C.version = dd_version();
nm = getf(spec, 'name', 'design');
if ~((ischar(nm) && isrow(nm)) || (isstring(nm) && isscalar(nm)))
    dd_err('spec:name', 'spec.name must be text.');
end
C.name = char(nm);
C.notes = {};
if isfield(spec, 'notes') && ~isempty(spec.notes)
    C.notes = toCellstr(spec.notes, 'spec.notes');
end

% ---- alternatives ----------------------------------------------------------
if ~isfield(spec, 'alternatives')
    dd_err('spec:alternatives', 'spec.alternatives is required, e.g. {''A'',''B'',''sq''}.');
end
alts = toCellstr(spec.alternatives, 'spec.alternatives');
J = numel(alts);
if J < 2
    dd_err('spec:alternatives', 'At least two alternatives are required.');
end
for j = 1:J
    if ~isvarname(alts{j})
        dd_err('spec:alternatives', 'Alternative name ''%s'' is not a valid identifier (letters, digits, underscore).', alts{j});
    end
end
if numel(unique(alts)) < J
    dd_err('spec:alternatives', 'Alternative names must be unique.');
end
C.J = J;
C.altNames = alts;

% ---- rows and blocks -------------------------------------------------------
S = reqInt(spec, 'rows', 2);
B = 1;
if isfield(spec, 'blocks') && ~isempty(spec.blocks)
    B = reqInt(spec, 'blocks', 1);
end
if B > S
    dd_err('spec:blocks', 'spec.blocks (%d) exceeds spec.rows (%d).', B, S);
end
C.S = S;
C.B = B;

% ---- attributes ------------------------------------------------------------
if ~isfield(spec, 'attributes') || ~isstruct(spec.attributes) || ~isscalar(spec.attributes)
    dd_err('spec:attributes', 'spec.attributes must be a struct: attribute name -> vector of levels.');
end
attrNames = fieldnames(spec.attributes)';
G = struct();
for i = 1:numel(attrNames)
    a = attrNames{i};
    if any(strcmp(a, alts))
        dd_err('spec:attributes', 'Attribute ''%s'' has the same name as an alternative.', a);
    end
    G.(a) = levelVector(spec.attributes.(a), ['spec.attributes.' a], 1);
end

% alternative-specific level sets
AL = struct();
if isfield(spec, 'altLevels') && ~isempty(spec.altLevels)
    if ~isstruct(spec.altLevels)
        dd_err('spec:altLevels', 'spec.altLevels must be a struct: alternative -> attribute -> levels.');
    end
    fa = fieldnames(spec.altLevels)';
    for i = 1:numel(fa)
        mustBeAlt(fa{i}, alts, 'spec.altLevels');
        if ~isstruct(spec.altLevels.(fa{i})) || ~isscalar(spec.altLevels.(fa{i}))
            dd_err('spec:altLevels', 'spec.altLevels.%s must be a struct: attribute -> levels, e.g. {"cost": [20, 40, 80]}.', fa{i});
        end
        fb = fieldnames(spec.altLevels.(fa{i}))';
        for q = 1:numel(fb)
            mustBeAttr(fb{q}, attrNames, ['spec.altLevels.' fa{i}]);
            AL.(fa{i}).(fb{q}) = levelVector(spec.altLevels.(fa{i}).(fb{q}), ...
                sprintf('spec.altLevels.%s.%s', fa{i}, fb{q}), 2);
        end
    end
end

% scenario variables
scen = {};
if isfield(spec, 'scenario') && ~isempty(spec.scenario)
    scen = toCellstr(spec.scenario, 'spec.scenario');
    for i = 1:numel(scen)
        mustBeAttr(scen{i}, attrNames, 'spec.scenario');
    end
end

% fixed levels (status quo / opt-out)
FX = struct();
if isfield(spec, 'fixed') && ~isempty(spec.fixed)
    if ~isstruct(spec.fixed)
        dd_err('spec:fixed', 'spec.fixed must be a struct: alternative -> attribute -> value.');
    end
    fa = fieldnames(spec.fixed)';
    for i = 1:numel(fa)
        mustBeAlt(fa{i}, alts, 'spec.fixed');
        if ~isstruct(spec.fixed.(fa{i})) || ~isscalar(spec.fixed.(fa{i}))
            dd_err('spec:fixed', 'spec.fixed.%s must be a struct: attribute -> value, e.g. {"quality": 0, "cost": 0}.', fa{i});
        end
        fb = fieldnames(spec.fixed.(fa{i}))';
        for q = 1:numel(fb)
            mustBeAttr(fb{q}, attrNames, ['spec.fixed.' fa{i}]);
            v = spec.fixed.(fa{i}).(fb{q});
            if ~isnumeric(v) || ~isscalar(v) || ~isfinite(v)
                dd_err('spec:fixed', 'spec.fixed.%s.%s must be one finite number.', fa{i}, fb{q});
            end
            if any(strcmp(fb{q}, scen))
                dd_err('spec:fixed', 'Attribute ''%s'' is a scenario variable and cannot be fixed for alternative ''%s''.', fb{q}, fa{i});
            end
            FX.(fa{i}).(fb{q}) = asDecimal(double(v), G.(fb{q}));
        end
    end
end
% an attribute with a single level is a constant wherever it is used
for i = 1:numel(attrNames)
    a = attrNames{i};
    if isscalar(G.(a))
        if any(strcmp(a, scen))
            dd_err('spec:scenario', 'Scenario variable ''%s'' needs at least two levels.', a);
        end
        for j = 1:J
            own = isfield(AL, alts{j}) && isfield(AL.(alts{j}), a);      % altLevels gives this alternative levels of its own
            if ~(isfield(FX, alts{j}) && isfield(FX.(alts{j}), a)) && ~own
                FX.(alts{j}).(a) = G.(a);
            end
        end
    end
end

% base levels of dummy / effects coded attributes
BASE = struct();
for i = 1:numel(attrNames)
    BASE.(attrNames{i}) = G.(attrNames{i})(1);
end
if isfield(spec, 'base') && ~isempty(spec.base)
    if ~isstruct(spec.base) || ~isscalar(spec.base)
        dd_err('spec:base', 'spec.base must be a struct: attribute -> base level, e.g. {"quality": 2}.');
    end
    fb = fieldnames(spec.base)';
    for q = 1:numel(fb)
        mustBeAttr(fb{q}, attrNames, 'spec.base');
        raw = spec.base.(fb{q});
        if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && isfinite(raw))
            dd_err('spec:base', 'spec.base.%s must be a numeric scalar.', fb{q});
        end
        v = asDecimal(double(raw), G.(fb{q}));
        if ~isscalar(v) || ~any(G.(fb{q}) == v)
            dd_err('spec:base', 'spec.base.%s must be one of the levels of %s (%s).', fb{q}, fb{q}, num2str(G.(fb{q})));
        end
        BASE.(fb{q}) = v;
    end
end

% ---- models: parse utilities -------------------------------------------------
if isfield(spec, 'model') && isfield(spec, 'models')
    dd_err('spec:models', 'Give either spec.model or spec.models, not both.');
elseif isfield(spec, 'model')
    ms = {spec.model};
elseif isfield(spec, 'models')
    ms = spec.models;
    if isstruct(ms)
        ms = num2cell(ms(:))';
    end
    if ~iscell(ms) || isempty(ms)
        dd_err('spec:models', 'spec.models must be a struct array or a cell array of model structs.');
    end
    ms = ms(:)';
else
    dd_err('spec:models', 'spec.model is required: a struct with fields type, utility, priors.');
end
M = numel(ms);
U = cell(M, J);
mtype = cell(1, M);
for m = 1:M
    mdl = ms{m};
    where = sprintf('model %d', m);
    if ~isstruct(mdl) || ~isscalar(mdl)
        dd_err('spec:models', '%s must be a struct.', where);
    end
    checkFields(mdl, {'name', 'type', 'utility', 'priors', 'random', 'stat', 'criterion', 'wtp', 'priorCovariance'}, where);
    ty = lower(char(getf(mdl, 'type', 'mnl')));
    switch ty
        case 'mnl'
        case {'rp', 'mxl-cross', 'cross'}
            ty = 'rp';
        case {'rppanel', 'mxl', 'panel', 'mxl-panel'}
            ty = 'rppanel';
        otherwise
            dd_err('spec:models', '%s: unknown type ''%s''. Use ''mnl'', ''rp'' (cross-sectional mixed logit) or ''rppanel'' (panel mixed logit).', where, ty);
    end
    mtype{m} = ty;
    if ~isfield(mdl, 'utility') || ~isstruct(mdl.utility)
        dd_err('spec:utility', '%s: utility must be a struct: alternative -> utility string.', where);
    end
    fu = fieldnames(mdl.utility)';
    for q = 1:numel(fu)
        mustBeAlt(fu{q}, alts, [where '.utility']);
    end
    for j = 1:J
        if isfield(mdl.utility, alts{j})
            U{m, j} = parseUtility(mdl.utility.(alts{j}), sprintf('%s, utility of %s', where, alts{j}));
        else
            U{m, j} = parseUtility('', '');
        end
        for t = 1:numel(U{m, j})
            for f = 1:numel(U{m, j}(t).attrs)
                mustBeAttr(U{m, j}(t).attrs{f}, attrNames, sprintf('%s, utility of %s', where, alts{j}));
            end
        end
    end
end

% ---- design columns ----------------------------------------------------------
nA = numel(attrNames);
used = false(J, nA);
has = false(J, nA);             % attributes in the utility of an alternative (in any model), designed or fixed
scenUsed = false(1, nA);
referenced = false(1, nA);
for m = 1:M
    for j = 1:J
        for t = 1:numel(U{m, j})
            for f = 1:numel(U{m, j}(t).attrs)
                ia = find(strcmp(U{m, j}(t).attrs{f}, attrNames));
                referenced(ia) = true;
                if any(strcmp(attrNames{ia}, scen))
                    scenUsed(ia) = true;
                else
                    has(j, ia) = true;
                    used(j, ia) = ~(isfield(FX, alts{j}) && isfield(FX.(alts{j}), attrNames{ia}));
                end
            end
        end
    end
end
unusedAttr = attrNames(~referenced);
if ~isempty(unusedAttr)
    dd_err('spec:attributes', 'Attribute(s) not used in any utility function: %s. Remove them or add them to a utility.', strjoin(unusedAttr, ', '));
end
colName = {};
colAlt = [];
colAttr = {};
levels = {};
colIndex = zeros(J, nA);
scenCol = zeros(1, nA);
for ia = find(scenUsed)
    colName{end + 1} = attrNames{ia}; %#ok<AGROW>
    colAlt(end + 1) = 0; %#ok<AGROW>
    colAttr{end + 1} = attrNames{ia}; %#ok<AGROW>
    levels{end + 1} = G.(attrNames{ia}); %#ok<AGROW>
    scenCol(ia) = numel(colName);
end
for j = 1:J
    for ia = 1:nA
        if used(j, ia)
            a = attrNames{ia};
            colName{end + 1} = [alts{j} '.' a]; %#ok<AGROW>
            colAlt(end + 1) = j; %#ok<AGROW>
            colAttr{end + 1} = a; %#ok<AGROW>
            if isfield(AL, alts{j}) && isfield(AL.(alts{j}), a)
                levels{end + 1} = AL.(alts{j}).(a); %#ok<AGROW>
            else
                levels{end + 1} = G.(a); %#ok<AGROW>
            end
            colIndex(j, ia) = numel(colName);
        end
    end
end
K = numel(colName);
if K == 0
    dd_err('spec:attributes', 'No attribute varies in the design (all are fixed).');
end
C.K = K;
C.colName = colName;
C.colAlt = colAlt;
C.colAttr = colAttr;
C.levels = levels;
C.L = cellfun(@numel, levels);
C.LV = cellfun(@(v) v(:), levels, 'UniformOutput', false);
C.attrNames = attrNames;
C.colIndex = colIndex;
C.scenCol = scenCol;
C.fixed = FX;
C.base = BASE;

ctx = struct('alts', {alts}, 'attrNames', {attrNames}, 'G', G, 'BASE', BASE, 'FX', FX, ...
    'colIndex', colIndex, 'has', has, 'scenCol', scenCol, 'levels', {levels}, 'scen', {scen}, 'K', K, 'J', J);

% ---- compile models ------------------------------------------------------------
for m = 1:M
    Mm = compileModel(ms{m}, m, mtype{m}, U(m, :), ctx);
    if m == 1
        C.model = Mm;
    else
        C.model(m) = Mm;
    end
end
C.M = M;

% ---- criterion, weights, excluded parameters ------------------------------------
crit = critName(textOf(spec, 'criterion', 'd'), 'spec.criterion');
C.criterion = crit;
w = ones(M, 1);
if isfield(spec, 'weights') && ~isempty(spec.weights)
    if ~isnumeric(spec.weights)
        dd_err('spec:weights', 'spec.weights must be numbers, one per model (%d).', M);
    end
    w = double(spec.weights(:));
    if numel(w) ~= M || any(~isfinite(w)) || any(w < 0) || ~any(w > 0)
        dd_err('spec:weights', 'spec.weights must have one non-negative weight per model (%d).', M);
    end
end
C.w = w;
exMode = lower(textOf(spec, 'excludeMode', 'nuisance'));
if ~any(strcmp(exMode, {'nuisance', 'known'}))
    dd_err('spec:excludeMode', 'spec.excludeMode must be ''nuisance'' or ''known''.');
end
ex = {};
if isfield(spec, 'exclude') && ~isempty(spec.exclude)
    ex = toCellstr(spec.exclude, 'spec.exclude');
end
% constants (parameters that multiply no attribute) are part of the criterion
% unless spec.constants is false. What is a constant is decided model by model
% (C.model(m).constantNames): a name can be a constant in one model and the
% coefficient of an attribute in another, and there it stays in the criterion.
% C.constantNames lists the constants of all models, for the note.
C.constantNames = {};
for m = 1:M
    C.model(m).constantNames = {};
    for j = 1:J
        for t = 1:numel(U{m, j})
            if isempty(U{m, j}(t).attrs)
                C.constantNames = union(C.constantNames, {U{m, j}(t).par}, 'stable');
                C.model(m).constantNames = union(C.model(m).constantNames, {U{m, j}(t).par}, 'stable');
            end
        end
    end
end
cin = getf(spec, 'constants', true);
if ~(islogical(cin) || isnumeric(cin)) || ~isscalar(cin)
    dd_err('spec:constants', 'spec.constants must be true (constants are part of the criterion; default) or false.');
end
C.constantsIn = logical(cin);
if ~C.constantsIn && ~isempty(C.constantNames)
    C.notes{end + 1} = sprintf('spec.constants = false: the constants (%s) are estimated but left out of the criterion.', strjoin(C.constantNames, ', '));
end
for m = 1:M
    Mm = C.model(m);
    eff = true(Mm.Pt, 1);
    if ~C.constantsIn
        eff(ismember(Mm.thBase, Mm.constantNames)) = false;       % the constants of this model only
    end
    for q = 1:numel(ex)
        hit = strcmp(ex{q}, Mm.thBase);
        if ~any(hit) && m == 1 && ~any(cellfun(@(mm) any(strcmp(ex{q}, mm)), {C.model.thBase}))
            dd_err('spec:exclude', 'spec.exclude names ''%s'', which is not a parameter of any model. Parameters: %s.', ...
                ex{q}, strjoin(unique(Mm.thBase, 'stable'), ', '));
        end
        eff(hit) = false;
    end
    if ~any(eff)
        dd_err('spec:exclude', 'Model %d: all parameters are excluded from the criterion.', m);
    end
    C.model(m).eff = eff;
    C.model(m).exMode = exMode;
    C.model(m).Peff = nnz(eff);
end

% ---- criterion of every model; ratios of the willingness to pay --------------------
% A model can have a criterion of its own (model.criterion), so that the same
% model listed twice with two criteria gives a weighted sum of them. The cost
% coefficient and the ratios come from spec.wtp, or from model.wtp for one model.
if isfield(spec, 'wtp') && ~isempty(spec.wtp) && isstruct(spec.wtp) && ~isscalar(spec.wtp)
    dd_err('spec:wtp', 'spec.wtp must be the name of the cost coefficient, or one struct with the fields cost, parameters and weights.');
end
for m = 1:M
    cm = crit;
    if isfield(ms{m}, 'criterion') && ~isempty(ms{m}.criterion)
        cm = ms{m}.criterion;
        if ~(ischar(cm) || (isstring(cm) && isscalar(cm)))
            dd_err('spec:criterion', 'model %d: criterion must be text.', m);
        end
        cm = critName(char(cm), sprintf('model %d: criterion', m));
    end
    decl = getf(spec, 'wtp', []);
    where = 'spec.wtp';
    if isfield(ms{m}, 'wtp') && ~isempty(ms{m}.wtp)
        decl = ms{m}.wtp;
        where = sprintf('model %d: wtp', m);
    end
    Mm = C.model(m);
    W = dd_wtp(C, Mm, decl, where);
    C.model(m).crit = cm;
    C.model(m).wtp = W;
    if W.cost > 0 && ~isempty(W.num)
        C.notes = [C.notes W.notes];
    else
        if strcmp(cm, 'c')
            dd_err('spec:wtp', ['Model %s is to be optimised for the C-error (willingness to pay), but %s. Name the cost coefficient in spec.wtp, ' ...
                'for example spec.wtp.cost = ''b_cost''.'], Mm.name, W.why);
        end
        C.notes{end + 1} = sprintf(['Model %s: no C-error and no willingness to pay are reported, because %s. Name the cost coefficient in ' ...
            'spec.wtp to get them.'], Mm.name, W.why);
    end
    prior = [Mm.b0(:); reshape(Mm.s0(Mm.ridx), [], 1)];
    if strcmp(cm, 's') && ~any(Mm.eff(:) & prior ~= 0)
        dd_err('spec:criterion', ['Model %s is to be optimised for the S-error (sample size), but no parameter of the criterion has a non-zero prior: ' ...
            'the sample size for a t-ratio of 1.96 is defined only for a coefficient that is expected to differ from zero.'], Mm.name);
    end
    % Bayesian priors: what a draw near zero does to these two criteria. The variance of a ratio grows as 1 / b_cost^4 and
    % the sample size as 1 / b^2, so their means do not exist when the prior of a coefficient they divide by (the cost
    % coefficient; for the S-error any coefficient of the criterion) has a positive density at zero, as a normal one has.
    % The default statistic of a model with one of these criteria is therefore the median.
    if any(strcmp(cm, {'c', 's'})) && strcmp(Mm.stat, 'mean') && ~Mm.statGiven
        Mm.stat = 'median';
        C.model(m).stat = 'median';
        label = struct('c', 'C-error', 's', 'S-error');
        C.notes{end + 1} = sprintf(['Model %s: its criterion, the %s, is summarised by the median over the prior draws, because stat was not given. ' ...
            'The mean of this criterion does not exist when the prior of a coefficient that it divides by (the cost coefficient for the ' ...
            'C-error, every coefficient of the criterion for the S-error) has a positive density at zero, as a normal prior has; in a sample ' ...
            'of draws it then rests on the few nearest zero. stat = ''mean'' uses it all the same.'], Mm.name, label.(cm));
    end
    if strcmp(cm, 'c') && strcmp(Mm.stat, 'mean') && Mm.bdist(W.cost) > 0
        C.notes{end + 1} = sprintf(['Model %s is optimised for the C-error with a Bayesian prior on the cost coefficient %s. Every prior draw enters ' ...
            'with its own ratios, and their variances grow without bound as the cost coefficient of a draw approaches zero (%.1f%% of the prior ' ...
            'lies between a quarter of its mean and zero, or beyond zero). Nothing is truncated, so the mean over the draws rests on few of them: ' ...
            'stat = ''median'' is the robust summary for this model.'], Mm.name, W.costName, 100 * nearZero(Mm, W.cost));
    elseif strcmp(cm, 's') && strcmp(Mm.stat, 'mean')
        C.notes{end + 1} = sprintf(['Model %s is optimised for the S-error with Bayesian priors. The sample size that a prior draw asks for grows ' ...
            'without bound as one of its coefficients approaches zero, and nothing is truncated, so the mean over the draws can rest on few of them: ' ...
            'stat = ''median'' is the robust summary for this model.'], Mm.name);
    end
end

% ---- identification count -------------------------------------------------------
for m = 1:M
    Mm = C.model(m);
    est = true(Mm.Pt, 1);                % the parameters that are estimated
    if strcmp(exMode, 'known')
        est = Mm.eff;
    end
    if strcmp(Mm.type, 'rppanel')
        % The information of a panel model does not add up over tasks: the
        % sequence of a respondent's T choices has J^T - 1 free probabilities.
        T = S;
        if B > 1 && strcmpi(textOf(spec, 'panelUnit', 'block'), 'block')
            T = floor(S / B) + ((1:B) <= mod(S, B));
            if nargin > 2 && ~isempty(blockSizes)
                T = blockSizes(:)';
            end
        end
        if nnz(est) > sum(J .^ T - 1)
            dd_err('spec:rows', ['Model %d has %d parameters, but %d rows in %d block(s) with %d alternatives give at most %d independent ' ...
                'probabilities of choice sequences.'], m, nnz(est), S, B, J, sum(J .^ T - 1));
        end
        est = est(1:Mm.P) & Mm.rdist ~= 2;            % the tasks limit the means (unless the coefficient is a nonlinear function of its mean)
    end
    if S * (J - 1) < nnz(est)
        dd_err('spec:rows', 'Model %d has %d parameters but %d rows with %d alternatives give at most %d independent observations.', ...
            m, nnz(est), S, J, S * (J - 1));
    end
end

% ---- level frequency bounds ------------------------------------------------------
bal = lower(textOf(spec, 'balance', 'strict'));
if ~any(strcmp(bal, {'strict', 'none'}))
    dd_err('spec:balance', 'spec.balance must be ''strict'' (default) or ''none''. Use spec.frequency for bounds per attribute.');
end
C.balance = bal;
lo = cell(1, K);
hi = cell(1, K);
for k = 1:K
    if strcmp(bal, 'strict')
        lo{k} = floor(S / C.L(k)) * ones(C.L(k), 1);
        hi{k} = ceil(S / C.L(k)) * ones(C.L(k), 1);
    else
        lo{k} = zeros(C.L(k), 1);
        hi{k} = S * ones(C.L(k), 1);
    end
end
if isfield(spec, 'frequency') && ~isempty(spec.frequency)
    if ~isstruct(spec.frequency)
        dd_err('spec:frequency', 'spec.frequency must be a struct: attribute -> struct with exact, or min and max.');
    end
    fb = fieldnames(spec.frequency)';
    for q = 1:numel(fb)
        mustBeAttr(fb{q}, attrNames, 'spec.frequency');
        fq = spec.frequency.(fb{q});
        if ~isstruct(fq)
            dd_err('spec:frequency', 'spec.frequency.%s must be a struct with field exact, or fields min and max.', fb{q});
        end
        % exact, min and max hold for every alternative; a struct under the name
        % of an alternative holds for that one
        rule = {'exact', 'min', 'max'};
        cols = find(strcmp(fb{q}, colAttr));
        own = alts(colAlt(cols(colAlt(cols) > 0)));
        checkFields(fq, [rule, setdiff(own(:)', rule)], ['spec.frequency.' fb{q}]);
        for k = cols
            fk = fq;
            where = fb{q};
            if colAlt(k) > 0 && isfield(fq, alts{colAlt(k)}) && ~any(strcmp(alts{colAlt(k)}, rule))
                fk = fq.(alts{colAlt(k)});
                where = [fb{q} '.' alts{colAlt(k)}];
                if ~isstruct(fk)
                    dd_err('spec:frequency', 'spec.frequency.%s must be a struct with field exact, or fields min and max.', where);
                end
                checkFields(fk, rule, ['spec.frequency.' where]);
            end
            if ~any(isfield(fk, rule))
                continue                      % only another alternative has a rule: spec.balance holds
            end
            Lk = C.L(k);
            if isfield(fk, 'exact')
                e = expandFreq(fk.exact, Lk, where, 'exact');
                lo{k} = e;
                hi{k} = e;
            else
                if isfield(fk, 'min'), lo{k} = expandFreq(fk.min, Lk, where, 'min'); else, lo{k} = zeros(Lk, 1); end
                if isfield(fk, 'max'), hi{k} = expandFreq(fk.max, Lk, where, 'max'); else, hi{k} = S * ones(Lk, 1); end
            end
        end
    end
end
for k = 1:K
    if ~evaluating && (any(lo{k} > hi{k}) || sum(lo{k}) > S || sum(hi{k}) < S)
        dd_err('spec:frequency', 'Level frequencies of %s cannot be met with %d rows (min %s, max %s).', ...
            colName{k}, S, mat2str(lo{k}'), mat2str(hi{k}'));
    end
end
C.lo = lo;
C.hi = hi;

% ---- row constraints ---------------------------------------------------------------
C.rejectExpr = {};
C.rejectFun = {};
C.requireExpr = {};
C.requireFun = {};
if isfield(spec, 'reject') && ~isempty(spec.reject)
    C.rejectExpr = toCellstr(spec.reject, 'spec.reject');
    for q = 1:numel(C.rejectExpr)
        C.rejectFun{q} = compileExpr(C.rejectExpr{q}, ctx, sprintf('spec.reject{%d}', q));
    end
end
if isfield(spec, 'require') && ~isempty(spec.require)
    C.requireExpr = toCellstr(spec.require, 'spec.require');
    for q = 1:numel(C.requireExpr)
        C.requireFun{q} = compileExpr(C.requireExpr{q}, ctx, sprintf('spec.require{%d}', q));
    end
end

% ---- dominance ------------------------------------------------------------------------
[C.dom, note] = compileDominance(getf(spec, 'dominance', 'auto'), U(1, :), C, ctx);
C.dom = dd_domtab(C.dom, C);            % the comparisons of dd_rowok, worked out once per pair of levels
C.notes = [C.notes note];

mp = getf(spec, 'maxProb', []);
if ~isempty(mp) && (~isnumeric(mp) || ~isscalar(mp) || mp <= 1 / J || mp > 1)
    dd_err('spec:maxProb', 'spec.maxProb must be a number in (1/J, 1].');
end
C.maxProb = double(mp);
pu = lower(textOf(spec, 'panelUnit', 'block'));
if ~any(strcmp(pu, {'block', 'design'}))
    dd_err('spec:panelUnit', 'spec.panelUnit must be ''block'' (a respondent answers one block; default) or ''design'' (a respondent answers every row, as Ngene assumes).');
end
C.panelUnit = pu;
C.unique = flagOf(spec, 'unique');
C.mirror = flagOf(spec, 'mirror');
C.mirrorPairs = mirrorPairs(C);

% Key of a task: D * C.hashW. Where the columns fit into the key (keysExact; dd_rowkeys says when), two tasks have
% the same key only if they are the same task, so the search can tell a repeated task from its key alone.
[C.hashW, keysExact] = dd_rowkeys(C.L);
if ~keysExact
    C.notes{end + 1} = ['With these numbers of columns and levels a task is recognised by two hash values and not by an exact number. ' ...
        'Two different tasks share them with a probability of about 1e-15; the search then leaves out a move, and never admits a repeated task.'];
end
% key of the mirror image of a task: D * C.mirrorW(:, i) for the i-th pair of interchangeable alternatives
C.mirrorW = zeros(K, numel(C.mirrorPairs));
for i = 1:numel(C.mirrorPairs)
    pm = 1:K;
    pm([C.mirrorPairs(i).ka C.mirrorPairs(i).kb]) = [C.mirrorPairs(i).kb C.mirrorPairs(i).ka];
    C.mirrorW(:, i) = C.hashW(pm);
end

% ---- labels ------------------------------------------------------------------------------
C.labels = struct();
if isfield(spec, 'labels') && ~isempty(spec.labels)
    if ~isstruct(spec.labels) || ~isscalar(spec.labels)
        dd_err('spec:labels', 'spec.labels must be a struct: attribute -> list of labels, one per level.');
    end
    fb = fieldnames(spec.labels)';
    for q = 1:numel(fb)
        mustBeAttr(fb{q}, attrNames, 'spec.labels');
        lab = toCellstr(spec.labels.(fb{q}), ['spec.labels.' fb{q}]);
        if numel(lab) ~= numel(G.(fb{q}))
            dd_err('spec:labels', 'spec.labels.%s needs one label per level (%d).', fb{q}, numel(G.(fb{q})));
        end
        C.labels.(fb{q}) = lab;
    end
end
C.globalLevels = G;

% ---- notes ---------------------------------------------------------------------------------
for m = 1:M
    z = C.model(m).zeroPrior;
    if ~isempty(z)
        C.notes{end + 1} = sprintf('Model %d: zero priors for %s (the design is then optimised as if these attributes did not matter).', ...
            m, strjoin(z, ', '));
    end
    z = C.model(m).zeroPriorLn;
    if ~isempty(z)
        C.notes{end + 1} = sprintf(['Model %d: no prior for the lognormal coefficient(s) %s; the mean of the underlying normal is taken as 0, ' ...
            'so the median coefficient is 1 in absolute value.'], m, strjoin(z, ', '));
    end
    if ~isempty(C.model(m).pcovNote)
        C.notes{end + 1} = sprintf('Model %d: %s', m, C.model(m).pcovNote);
    end
end
C.spec = spec;
C.hash = dd_spechash(spec);
end

% =============================================================================
function Mm = compileModel(mdl, m, ty, U, ctx)
J = ctx.J;
where = sprintf('model %d', m);
reg = struct('name', {}, 'coding', {}, 'attr', {}, 'idx', {}, 'nb', {}, 'inline', {});
parNames = {};
parBase = {};
tAlt = [];
tPar = [];
tConst = [];
tNF = [];
tCol = zeros(0, 3);
tTab = cell(0, 3);
for j = 1:J
    for t = 1:numel(U{j})
        term = U{j}(t);
        ri = find(strcmp(term.par, {reg.name}));
        coded = ~strcmp(term.coding, 'linear');
        if coded && isempty(term.attrs)
            dd_err('spec:utility', '%s: parameter %s is %s coded but multiplies no attribute.', where, term.par, term.coding);
        end
        if isempty(ri)
            r = struct('name', term.par, 'coding', term.coding, 'attr', '', 'idx', [], 'nb', [], 'inline', term.prior);
            if coded
                a = term.attrs{1};
                gl = ctx.G.(a);
                if numel(gl) < 2
                    dd_err('spec:utility', '%s: attribute %s has one level and cannot be %s coded.', where, a, term.coding);
                end
                r.attr = a;
                r.nb = gl(gl ~= ctx.BASE.(a));
                nm = arrayfun(@(v) sprintf('%s[%s]', term.par, num2str(v)), r.nb, 'UniformOutput', false);
            else
                nm = {term.par};
            end
            r.idx = numel(parNames) + (1:numel(nm));
            parNames = [parNames nm]; %#ok<AGROW>
            parBase = [parBase repmat({term.par}, 1, numel(nm))]; %#ok<AGROW>
            reg(end + 1) = r; %#ok<AGROW>
            ri = numel(reg);
        else
            if ~strcmp(reg(ri).coding, term.coding)
                dd_err('spec:utility', '%s: parameter %s is used with two codings (%s and %s). Write the coding suffix wherever the parameter appears.', ...
                    where, term.par, reg(ri).coding, term.coding);
            end
            if coded && ~strcmp(reg(ri).attr, term.attrs{1})
                dd_err('spec:utility', '%s: %s coded parameter %s is used with two attributes (%s and %s).', ...
                    where, term.coding, term.par, reg(ri).attr, term.attrs{1});
            end
            if ~isempty(term.prior)
                if isempty(reg(ri).inline)
                    reg(ri).inline = term.prior;
                elseif ~strcmp(strrep(reg(ri).inline, ' ', ''), strrep(term.prior, ' ', ''))
                    dd_err('spec:priors', '%s: parameter %s has two different inline priors.', where, term.par);
                end
            end
        end
        for e = 1:numel(reg(ri).idx)
            const = 1;
            nf = 0;
            cols = [0 0 0];
            tabs = cell(1, 3);
            for f = 1:numel(term.attrs)
                a = term.attrs{f};
                ia = find(strcmp(a, ctx.attrNames));
                isCoded = coded && f == 1;
                if ctx.scenCol(ia) > 0 && any(strcmp(a, ctx.scen))
                    k = ctx.scenCol(ia);
                    src = ctx.levels{k}(:);
                elseif isfield(ctx.FX, ctx.alts{j}) && isfield(ctx.FX.(ctx.alts{j}), a)
                    k = 0;
                    src = ctx.FX.(ctx.alts{j}).(a);
                    if isCoded && ~any(ctx.G.(a) == src)
                        dd_err('spec:fixed', ['%s: attribute %s is %s coded, but its fixed value for alternative %s (%g) is not one of its levels (%s). ' ...
                            'Add the value to spec.attributes.%s and restrict the designed alternatives with spec.altLevels.'], ...
                            where, a, term.coding, ctx.alts{j}, src, num2str(ctx.G.(a)), a);
                    end
                else
                    k = ctx.colIndex(j, ia);
                    src = ctx.levels{k}(:);
                    if isCoded && ~all(ismember(src, ctx.G.(a)))
                        dd_err('spec:altLevels', ['%s: attribute %s is %s coded, but spec.altLevels gives alternative %s the level(s) %s, which are not among ' ...
                            'its levels (%s) and so have no coefficient. Add them to spec.attributes.%s.'], ...
                            where, a, term.coding, ctx.alts{j}, num2str(setdiff(src', ctx.G.(a))), num2str(ctx.G.(a)), a);
                    end
                end
                if isCoded
                    val = double(src == reg(ri).nb(e));
                    if strcmp(term.coding, 'effects')
                        val = val - double(src == ctx.BASE.(a));
                    end
                else
                    val = src;
                end
                if k == 0
                    const = const * val;
                else
                    nf = nf + 1;
                    if nf > 3
                        dd_err('spec:utility', '%s: a term of parameter %s has more than three varying factors.', where, term.par);
                    end
                    cols(nf) = k;
                    tabs{nf} = val;
                end
            end
            if const ~= 0
                tAlt(end + 1) = j; %#ok<AGROW>
                tPar(end + 1) = reg(ri).idx(e); %#ok<AGROW>
                tConst(end + 1) = const; %#ok<AGROW>
                tNF(end + 1) = nf; %#ok<AGROW>
                tCol(end + 1, :) = cols; %#ok<AGROW>
                tTab(end + 1, :) = tabs; %#ok<AGROW>
            end
        end
    end
end
P = numel(parNames);
if P == 0
    dd_err('spec:utility', '%s has no parameters.', where);
end
missing = setdiff(1:P, tPar);
if ~isempty(missing)
    dd_err('spec:utility', '%s: parameter(s) %s never enter a utility with a non-zero regressor (check fixed levels and base levels).', ...
        where, strjoin(parNames(missing), ', '));
end

% priors of the coefficients (means, for random coefficients)
pri = struct();
if isfield(mdl, 'priors') && ~isempty(mdl.priors)
    if ~isstruct(mdl.priors)
        dd_err('spec:priors', '%s: priors must be a struct: parameter -> value.', where);
    end
    pri = mdl.priors;
    fb = fieldnames(pri)';
    for q = 1:numel(fb)
        if ~any(strcmp(fb{q}, {reg.name}))
            dd_err('spec:priors', '%s: priors.%s does not match a parameter. Parameters: %s.', where, fb{q}, strjoin({reg.name}, ', '));
        end
    end
end
b0 = zeros(P, 1);
bdist = zeros(P, 1);
ba = zeros(P, 1);
bb = zeros(P, 1);
zeroPrior = {};
for ri = 1:numel(reg)
    n = numel(reg(ri).idx);
    hasInline = ~isempty(reg(ri).inline);
    hasField = isfield(pri, reg(ri).name);
    if hasInline && hasField
        dd_err('spec:priors', '%s: parameter %s has a prior both inline and in priors.', where, reg(ri).name);
    elseif hasInline
        q = dd_parseprior(reg(ri).inline, n, sprintf('%s, prior of %s', where, reg(ri).name));
    elseif hasField
        q = dd_parseprior(pri.(reg(ri).name), n, sprintf('%s, priors.%s', where, reg(ri).name));
    else
        q = dd_parseprior(zeros(1, n), n, '');
        zeroPrior{end + 1} = reg(ri).name; %#ok<AGROW>
    end
    b0(reg(ri).idx) = q.mean;
    bdist(reg(ri).idx) = q.dist;
    ba(reg(ri).idx) = q.a;
    bb(reg(ri).idx) = q.b;
end

% random coefficients
rdist = zeros(P, 1);
rsign = ones(P, 1);
s0 = zeros(P, 1);
sdist = zeros(P, 1);
sa = zeros(P, 1);
sb = zeros(P, 1);
hasRandom = isfield(mdl, 'random') && ~isempty(mdl.random);
if strcmp(ty, 'mnl')
    if hasRandom
        dd_err('spec:random', '%s is of type mnl but lists random parameters. Set type to ''rp'' or ''rppanel''.', where);
    end
else
    if ~hasRandom || ~isstruct(mdl.random)
        dd_err('spec:random', '%s is of type %s and needs random: a struct parameter -> distribution, e.g. ''normal(0.3)''.', where, ty);
    end
    fb = fieldnames(mdl.random)';
    for q = 1:numel(fb)
        ri = find(strcmp(fb{q}, {reg.name}));
        if isempty(ri)
            dd_err('spec:random', '%s: random.%s does not match a parameter. Parameters: %s.', where, fb{q}, strjoin({reg.name}, ', '));
        end
        n = numel(reg(ri).idx);
        r = dd_parseprior(mdl.random.(fb{q}), n, sprintf('%s, random.%s', where, fb{q}), true);
        rdist(reg(ri).idx) = r.rdist;
        rsign(reg(ri).idx) = r.rsign;
        s0(reg(ri).idx) = r.mean;
        sdist(reg(ri).idx) = r.dist;
        sa(reg(ri).idx) = r.a;
        sb(reg(ri).idx) = r.b;
    end
end
ridx = find(rdist > 0);

% correlated normal prior: its coefficients become Bayesian, with the standard
% deviations of the matrix as their own, and dd_draws ties their draws together
[pcov, pcovNote] = priorCovariance(mdl, where, parNames, parBase, ridx, bdist, sdist);
if ~isempty(pcov)
    k = pcov.par(~pcov.spread);
    bdist(k) = 1;
    ba(k) = b0(k);
    bb(k) = pcov.sd(~pcov.spread);
    k = pcov.par(pcov.spread);
    sdist(k) = 1;
    sa(k) = s0(k);
    sb(k) = pcov.sd(pcov.spread);
end

Mm = struct();
Mm.name = char(getf(mdl, 'name', sprintf('M%d', m)));
Mm.type = ty;
Mm.J = J;
Mm.P = P;
Mm.parNames = parNames;
Mm.parBase = parBase;
Mm.T = numel(tAlt);
Mm.tAlt = tAlt;
Mm.tPar = tPar;
Mm.tConst = tConst;
Mm.tNF = tNF;
Mm.tCol = tCol;
Mm.tTab = tTab;
Mm.colTerms = cell(1, ctx.K);
for k = 1:ctx.K
    Mm.colTerms{k} = find(any(tCol == k, 2))';
end
Mm.xplan = dd_xplan(Mm);                % the terms that dd_X can fill in at once
Mm.b0 = b0;
Mm.bdist = bdist;
Mm.ba = ba;
Mm.bb = bb;
Mm.rdist = rdist;
Mm.rsign = rsign;
Mm.s0 = s0;
Mm.sdist = sdist;
Mm.sa = sa;
Mm.sb = sb;
Mm.ridx = ridx(:)';
Mm.Pr = numel(ridx);
Mm.Pt = P + numel(ridx);
sdNames = cellfun(@(s) ['sd(' s ')'], parNames(ridx), 'UniformOutput', false);
Mm.thNames = [parNames sdNames];
Mm.thBase = [parBase parBase(ridx)];
Mm.isBayes = any(bdist > 0) || any(sdist(ridx) > 0);
st = lower(char(getf(mdl, 'stat', 'mean')));
if ~any(strcmp(st, {'mean', 'median', 'fixed'}))
    dd_err('spec:stat', '%s: stat must be ''mean'', ''median'' or ''fixed'' (how Bayesian prior draws are summarised).', where);
end
if ~Mm.isBayes
    st = 'fixed';
end
Mm.stat = st;
Mm.statGiven = isfield(mdl, 'stat') && ~isempty(mdl.stat);      % the default depends on the criterion of the model (dd_compile)
Mm.reg = reg;
% a lognormal coefficient without a prior is not zero: the mean of the underlying normal is
isLn = cellfun(@(nm) any(rdist(reg(strcmp(nm, {reg.name})).idx) == 2), zeroPrior);
Mm.zeroPrior = zeroPrior(~isLn);
Mm.zeroPriorLn = zeroPrior(isLn);
Mm.eff = true(Mm.Pt, 1);
Mm.exMode = 'nuisance';
Mm.Peff = Mm.Pt;
Mm.lap = [];          % filled by dd_searchmodel for the Laplace surrogate of a panel model
Mm.crit = 'd';        % criterion and willingness-to-pay ratios: set by dd_compile once the criterion parameters are known
Mm.wtp = [];
Mm.pcov = pcov;       % correlated normal prior (priorCovariance); [] without one
Mm.pcovNote = pcovNote;
% Size of the regressor behind every parameter: its largest absolute value
% over the levels (for a lognormal coefficient times the mean of the
% coefficient, through which its parameters move the utility). With it
% dd_logdet tells a parameter without information from one whose attribute is
% only measured in large units.
xs = zeros(P, 1);
for t = 1:numel(tAlt)
    v = abs(tConst(t));
    for f = 1:tNF(t)
        v = v * max(abs(tTab{t, f}));
    end
    xs(tPar(t)) = max(xs(tPar(t)), v);
end
ln = rdist == 2;
xs(ln) = xs(ln) .* exp(b0(ln) + s0(ln).^2 / 2);
xs(~(xs > 0) | ~isfinite(xs)) = 1;
Mm.xs = [xs; xs(ridx)];
end

% =============================================================================
function [pc, note] = priorCovariance(mdl, where, parNames, parBase, ridx, bdist, sdist)
% Multivariate normal prior of some parameters of a model: priorCovariance with
% the fields names and matrix. Its means are the entries of priors (for a
% spread, of random), which must be plain numbers there.
%   pc.names   the parameters, in the order of the parameter vector
%   pc.par     the coefficient of each; pc.spread: true for its spread, sd(name)
%   pc.V, pc.sd  covariance matrix and standard deviations in that order
%   pc.L       lower triangular factor, V = L*L'
% Parameters with variance zero are left out: they stay fixed.
pc = [];
note = '';
if ~isfield(mdl, 'priorCovariance') || isempty(mdl.priorCovariance)
    return
end
in = mdl.priorCovariance;
field = [where ', priorCovariance'];
if ~isstruct(in) || ~isscalar(in) || ~all(isfield(in, {'names', 'matrix'}))
    dd_err('spec:priorCovariance', ['%s must be a struct with the fields names (parameters of the model) and matrix (their covariance matrix, ' ...
        'rows and columns in the order of names).'], field);
end
checkFields(in, {'names', 'matrix'}, field);
if ~(ischar(in.names) || isstring(in.names) || iscell(in.names))
    dd_err('spec:priorCovariance', '%s: names must be a list of parameter names.', field);
end
names = toCellstr(in.names, [field ': names']);
n = numel(names);
V = in.matrix;
if ~isnumeric(V) || ~isreal(V) || ~ismatrix(V) || size(V, 1) ~= n || size(V, 2) ~= n || any(~isfinite(V(:)))
    dd_err('spec:priorCovariance', '%s: matrix must be a %d-by-%d matrix of finite numbers, one row and one column for each of the %d names.', field, n, n, n);
end
V = double(V);
if numel(unique(names)) < n
    dd_err('spec:priorCovariance', '%s: a name is listed twice.', field);
end
P = numel(parNames);
thNames = [parNames, cellfun(@(s) ['sd(' s ')'], parNames(ridx), 'UniformOutput', false)];
t = zeros(1, n);
for i = 1:n
    hit = find(strcmp(names{i}, thNames), 1);
    if isempty(hit)
        hint = '';
        if any(strcmp(names{i}, parBase))
            hint = sprintf(' %s has one coefficient for each level: %s.', names{i}, strjoin(parNames(strcmp(names{i}, parBase)), ', '));
        elseif strncmp(names{i}, 'sd(', 3)
            hint = ' A spread is written sd(coefficient) and exists only for the random coefficients of the model.';
        end
        dd_err('spec:priorCovariance', '%s: ''%s'' is not a parameter of this model.%s Parameters: %s.', field, names{i}, hint, strjoin(thNames, ', '));
    end
    t(i) = hit;
end
[t, ord] = sort(t);
names = names(ord);
V = V(ord, ord);
spread = t > P;
par = t;
par(spread) = ridx(t(spread) - P);
own = false(1, n);
own(~spread) = reshape(bdist(par(~spread)) > 0, 1, []);
own(spread) = reshape(sdist(par(spread)) > 0, 1, []);
if any(own)
    dd_err('spec:priorCovariance', ['%s: %s also has a prior distribution of its own, N(...) or U(...), in priors or random. A parameter has one prior ' ...
        'distribution: write its mean as a plain number there and leave the variance to the matrix, or take it out of names.'], field, strjoin(names(own), ', '));
end
v = diag(V)';
if any(v < 0)
    dd_err('spec:priorCovariance', '%s: the variance of %s is negative.', field, strjoin(names(v < 0), ', '));
end
s = sqrt(v);
ss = s' * s;
asym = abs(V - V');
if any(asym(:) > 1e-8 * ss(:))
    [~, ix] = max(asym(:) - 1e-8 * ss(:));
    [i1, i2] = ind2sub([n n], ix);
    dd_err('spec:priorCovariance', '%s: matrix is not symmetric (the covariance of %s and %s is %.8g in one place and %.8g in the other).', ...
        field, names{i1}, names{i2}, V(i1, i2), V(i2, i1));
end
V = (V + V') / 2;
pos = v > 0;
% A parameter without variance is taken out of the matrix below, so the covariances in its row are looked at here:
% with a variance of zero they must all be zero, otherwise the matrix as it was given is not a covariance matrix.
k = find(~pos & any(V ~= 0, 1), 1);
if ~isempty(k)
    [~, j] = max(abs(V(k, :)));
    dd_err('spec:priorCovariance', ['%s: matrix is not a covariance matrix: %s has the variance 0 and the covariance %.6g with %s. A parameter ' ...
        'without variance has a row and a column of zeros. Check that all of the matrix was copied, in the order of names.'], ...
        field, names{k}, V(k, j), names{j});
end
if ~any(pos)
    return
end
% positive semidefinite? Judged on the correlations, so that the units of the attributes do not matter.
Rm = V(pos, pos) ./ ss(pos, pos);
Rm = (Rm + Rm') / 2;
lowest = min(eig(Rm));
if lowest < -1e-6
    off = abs(Rm) - eye(nnz(pos));
    [worst, ix] = max(off(:));
    pn = names(pos);
    [i1, i2] = ind2sub(size(Rm), ix);
    hint = '';
    if worst > 1
        hint = sprintf(' The covariance of %s and %s is larger than the product of their standard deviations.', pn{i1}, pn{i2});
    end
    dd_err('spec:priorCovariance', ['%s: matrix is not a covariance matrix: it is not positive semidefinite (smallest eigenvalue of the correlation ' ...
        'matrix %.3g).%s Check that all of it was copied, in the order of names, and with enough digits.'], field, lowest, hint);
elseif lowest < -1e-12
    % indefinite by rounding (a matrix copied with few digits): the negative eigenvalues of the correlation matrix are set
    % to zero and the diagonal is scaled back to one, which keeps the variances. A valid matrix close to the one given,
    % not the nearest one in any norm; at this size of the defect (below 1e-6) the difference is of that order.
    [Q, E] = eig(Rm);
    Rm = Q * max(E, 0) * Q';
    Rm = (Rm + Rm') / 2;
    d = sqrt(diag(Rm));
    Rm = Rm ./ (d * d');
    V(pos, pos) = Rm .* ss(pos, pos);
    note = sprintf(['priorCovariance was not positive semidefinite, by a rounding error (smallest eigenvalue of its correlation matrix %.2g); ' ...
        'negative eigenvalues were set to zero and the variances kept.'], lowest);
end
if ~all(pos)
    % a parameter without variance is fixed; the matrix has no information on it
    names = names(pos);
    par = par(pos);
    spread = spread(pos);
    V = V(pos, pos);
    s = s(pos);
end
m = numel(s);
L = zeros(m);
for j = 1:m
    % Cholesky without pivoting; a direction without variance (singular matrix) gets a zero column
    d = V(j, j) - sum(L(j, 1:j - 1).^2);
    if d > 1e-12 * V(j, j)
        L(j, j) = sqrt(d);
        for i = j + 1:m
            L(i, j) = (V(i, j) - L(i, 1:j - 1) * L(j, 1:j - 1)') / L(j, j);
        end
    end
end
pc = struct('names', {names}, 'par', par, 'spread', spread, 'V', V, 'sd', s, 'L', L);
end

% =============================================================================
function terms = parseUtility(str, where)
terms = struct('par', {}, 'coding', {}, 'prior', {}, 'attrs', {});
str = strtrim(char(str));
if isempty(str) || strcmp(str, '0')
    return
end
parts = splitTop(str, '+');
for i = 1:numel(parts)
    part = strtrim(parts{i});
    if isempty(part)
        dd_err('spec:utility', '%s: empty term in ''%s''.', where, str);
    end
    fac = strtrim(splitTop(part, '*'));
    head = fac{1};
    t = struct('par', '', 'coding', 'linear', 'prior', '', 'attrs', {{}});
    ib = find(head == '[', 1);
    okHead = true;
    if ~isempty(ib)
        okHead = head(end) == ']';
        if okHead
            t.prior = strtrim(head(ib + 1:end - 1));
            head = strtrim(head(1:ib - 1));
        end
    end
    tk = regexp(head, '^([A-Za-z]\w*)\.(dummy|effects|linear|d|e)$', 'tokens', 'once');
    if ~isempty(tk)
        t.par = tk{1};
        switch tk{2}
            case {'dummy', 'd'}, t.coding = 'dummy';
            case {'effects', 'e'}, t.coding = 'effects';
        end
    elseif isvarname(head)
        t.par = head;
    else
        okHead = false;
    end
    if ~okHead
        dd_err('spec:utility', ['%s: cannot read ''%s''. A term is parameter[.dummy|.effects][[prior]] * attribute * ..., ' ...
            'terms are joined by +, and negative effects are written as negative priors.'], where, part);
    end
    for f = 2:numel(fac)
        if isempty(regexp(fac{f}, '^[A-Za-z]\w*$', 'once'))
            dd_err('spec:utility', '%s: ''%s'' in term ''%s'' is not an attribute name.', where, fac{f}, part);
        end
        t.attrs{end + 1} = fac{f};
    end
    terms(end + 1) = t; %#ok<AGROW>
end
end

function parts = splitTop(str, delim)
depth = 0;
parts = {};
st = 1;
for i = 1:numel(str)
    ch = str(i);
    if ch == '[' || ch == '('
        depth = depth + 1;
    elseif ch == ']' || ch == ')'
        depth = depth - 1;
    elseif ch == delim && depth == 0
        parts{end + 1} = str(st:i - 1); %#ok<AGROW>
        st = i + 1;
    end
end
parts{end + 1} = str(st:end);
end

% =============================================================================
function f = compileExpr(expr, ctx, where)
expr = char(expr);
funcs = {'abs', 'min', 'max', 'mod', 'floor', 'ceil', 'round', 'and', 'or', 'not', 'xor', 'true', 'false'};
[tok, st, en] = regexp(expr, '(\d+\.?\d*([eE][-+]?\d+)?)|(\.\d+([eE][-+]?\d+)?)|([A-Za-z_]\w*(\.[A-Za-z_]\w*)?)', 'match', 'start', 'end');
out = expr;
nCol = 0;
for i = numel(tok):-1:1
    name = tok{i};
    if ~isempty(regexp(name(1), '[\d\.]', 'once'))
        x = str2double(name);           % a number that was itself taken from a range (0.30000000000000004): the same decimal as the level
        if asDecimal(x, []) ~= x
            out = [out(1:st(i) - 1) sprintf('%.17g', asDecimal(x, [])) out(en(i) + 1:end)];
        end
        continue
    end
    dot = find(name == '.', 1);
    rep = '';
    if ~isempty(dot)
        aN = name(1:dot - 1);
        tN = name(dot + 1:end);
        ja = find(strcmp(aN, ctx.alts));
        ia = find(strcmp(tN, ctx.attrNames));
        if isempty(ja) || isempty(ia)
            dd_err('spec:constraint', '%s: ''%s'' is not alternative.attribute. Alternatives: %s. Attributes: %s.', ...
                where, name, strjoin(ctx.alts, ', '), strjoin(ctx.attrNames, ', '));
        end
        if isfield(ctx.FX, aN) && isfield(ctx.FX.(aN), tN)
            rep = sprintf('(%.17g)', ctx.FX.(aN).(tN));
        elseif ctx.scenCol(ia) > 0 && any(strcmp(tN, ctx.scen))
            rep = sprintf('LV{%d}(D(:,%d))', ctx.scenCol(ia), ctx.scenCol(ia));
            nCol = nCol + 1;
        elseif ctx.colIndex(ja, ia) > 0
            rep = sprintf('LV{%d}(D(:,%d))', ctx.colIndex(ja, ia), ctx.colIndex(ja, ia));
            nCol = nCol + 1;
        else
            dd_err('spec:constraint', '%s: alternative %s has no attribute %s in the design.', where, aN, tN);
        end
    elseif any(strcmp(name, ctx.scen)) && ctx.scenCol(strcmp(name, ctx.attrNames)) > 0
        k = ctx.scenCol(strcmp(name, ctx.attrNames));
        rep = sprintf('LV{%d}(D(:,%d))', k, k);
        nCol = nCol + 1;
    elseif any(strcmp(name, funcs))
        continue
    else
        dd_err('spec:constraint', '%s: unknown name ''%s''. Refer to attributes as alternative.attribute (scenario variables by name).', where, name);
    end
    out = [out(1:st(i) - 1) rep out(en(i) + 1:end)];
end
rest = regexprep(expr, '(\d+\.?\d*([eE][-+]?\d+)?)|(\.\d+([eE][-+]?\d+)?)|([A-Za-z_]\w*(\.[A-Za-z_]\w*)?)', '');
if ~isempty(regexp(strrep(strrep(rest, '.*', '*'), './', '/'), '[^\s\(\)&\|~=<>\+\-\*/,]', 'once'))
    dd_err('spec:constraint', '%s: unsupported characters in ''%s''. Use MATLAB operators: & | ~ == ~= < <= > >= + - * /.', where, expr);
end
if nCol == 0
    dd_err('spec:constraint', '%s: ''%s'' does not refer to any design attribute.', where, expr);
end
% 20 <= a.cost <= 40 is legal in MATLAB, but compares the result (0 or 1) of the first comparison with 40
rest = regexprep(expr, '[<>~=]=|[<>]', '?');
while true
    [st, en] = regexp(rest, '\([^()]*\)', 'start', 'end', 'once');      % innermost parentheses first, then what is left
    if isempty(st), part = rest; else, part = rest(st:en); end
    if any(cellfun(@(p) nnz(p == '?') > 1, strsplit(part, {'&', '|', ','})))
        dd_err('spec:constraint', ['%s: ''%s'' has two comparisons in a row, which MATLAB does not read as one range. ' ...
            'Write both, as in 20 <= a.cost & a.cost <= 40, or use parentheses.'], where, expr);
    end
    if isempty(st), break; end
    rest(st:en) = [];
end
out = regexprep(out, '(?<!\.)([*/])', '.$1');      % one value per task: products and ratios element by element
try
    f = str2func(['@(D,LV) ' out]);
    r = f(ones(2, ctx.K), cellfun(@(v) v(:), ctx.levels, 'UniformOutput', false));
catch err
    dd_err('spec:constraint', '%s: cannot evaluate ''%s'' (%s).', where, expr, err.message);
end
if ~isequal(size(r), [2 1])
    dd_err('spec:constraint', '%s: ''%s'' must give one true/false value per choice task.', where, expr);
end
end

% =============================================================================
function [dom, notes] = compileDominance(opt, U1, C, ctx)
dom = struct('a', {}, 'b', {}, 'ka', {}, 'kb', {}, 'va', {}, 'vb', {}, 'ua', {}, 'ub', {}, 'comp', {});
notes = {};
J = ctx.J;
explicit = {};
if islogical(opt) || isnumeric(opt)
    if ~isscalar(opt)
        dd_err('spec:dominance', 'spec.dominance must be ''auto'', true, false or a list of names of alternatives.');
    end
    if opt, mode = 'on'; else, mode = 'off'; end
elseif ischar(opt) || (isstring(opt) && isscalar(opt))
    mode = lower(char(opt));
    if ~any(strcmp(mode, {'auto', 'on', 'off'}))
        dd_err('spec:dominance', 'spec.dominance must be ''auto'', true, false or a list of alternatives.');
    end
else
    explicit = toCellstr(opt, 'spec.dominance');
    for i = 1:numel(explicit)
        mustBeAlt(explicit{i}, ctx.alts, 'spec.dominance');
    end
    mode = 'list';
end
if strcmp(mode, 'off')
    return
end
% structural signature of each alternative in model 1
sig = cell(1, J);
hasCol = any(ctx.colIndex > 0, 2)';
for j = 1:J
    s = cell(1, numel(U1{j}));
    for t = 1:numel(U1{j})
        s{t} = sprintf('%s.%s*%s', U1{j}(t).par, U1{j}(t).coding, strjoin(U1{j}(t).attrs, '*'));
    end
    sig{j} = strjoin(sort(s), '+');
end
pairs = zeros(0, 2);
for a = 1:J - 1
    for b = a + 1:J
        if strcmp(mode, 'list')
            % named alternatives: also one whose levels are all fixed (a status quo) against a designed one
            take = any(strcmp(ctx.alts{a}, explicit)) && any(strcmp(ctx.alts{b}, explicit)) && (hasCol(a) || hasCol(b));
        else
            take = hasCol(a) && hasCol(b) && strcmp(sig{a}, sig{b}) && isequal(ctx.colIndex(a, :) > 0, ctx.colIndex(b, :) > 0);
        end
        if take
            pairs(end + 1, :) = [a b]; %#ok<AGROW>
        end
    end
end
if isempty(pairs)
    if strcmp(mode, 'on')
        dd_err('spec:dominance', 'Dominance checks were requested, but no two designed alternatives share the same attributes.');
    elseif strcmp(mode, 'list')
        notes{end + 1} = sprintf('Dominance: not checked; among %s no two alternatives have attributes that vary in the design.', strjoin(explicit, ', '));
    else
        notes{end + 1} = 'Dominance: not checked (no two designed alternatives have the same utility structure).';
    end
    return
end
Mm = C.model(1);
Mm.b0 = dd_beta0(Mm);           % a lognormal coefficient is ranked by its own value, not by the mean of the underlying normal
interact = false;
unknown = {};
for i = 1:size(pairs, 1)
    a = pairs(i, 1);
    b = pairs(i, 2);
    % every attribute counts, also one that is fixed in one of the two or in
    % both (at the same level in both it makes no difference), and one that
    % only one of them has: it adds nothing to the utility of the other
    va = fixedLevels(ctx, a, U1{b});
    vb = fixedLevels(ctx, b, U1{a});
    ia = find((ctx.has(a, :) | ctx.has(b, :)) & ~(va == vb));
    own = ia(ctx.has(a, ia) ~= ctx.has(b, ia));
    shown = own(arrayfun(@(i) hasFixed(ctx, pick(ctx.has(a, i), b, a), i), own));      % the alternative whose utility lacks it has a fixed level of it
    own = setdiff(own, shown, 'stable');
    if ~isempty(shown)
        notes{end + 1} = sprintf(['Dominance: %s and %s are compared on %s, although the utility of one of them does not use it: its fixed level ' ...
            'is valued with the coefficients of the other.'], ctx.alts{a}, ctx.alts{b}, strjoin(ctx.attrNames(shown), ', ')); %#ok<AGROW>
    end
    if ~isempty(own)
        notes{end + 1} = sprintf(['Dominance: only one of %s and %s has %s; in the comparison such an attribute adds nothing to the utility ' ...
            'of the other alternative.'], ctx.alts{a}, ctx.alts{b}, strjoin(ctx.attrNames(own), ', ')); %#ok<AGROW>
    end
    d = struct('a', a, 'b', b, 'ka', ctx.colIndex(a, ia), 'kb', ctx.colIndex(b, ia), 'va', va(ia), 'vb', vb(ia), ...
        'ua', {{}}, 'ub', {{}}, 'comp', []);
    for q = 1:numel(ia)
        if d.ka(q) > 0
            [d.ua{q}, c1, i1] = partialUtility(Mm, a, d.ka(q), C.L(d.ka(q)));
        else
            % an attribute that a's utility does not use is valued with the coefficients of b
            [d.ua{q}, c1, i1] = fixedUtility(Mm, U1{pick(ctx.has(a, ia(q)), a, b)}, ctx.attrNames{ia(q)}, d.va(q), ctx.BASE);
        end
        if d.kb(q) > 0
            [d.ub{q}, c2, i2] = partialUtility(Mm, b, d.kb(q), C.L(d.kb(q)));
        else
            [d.ub{q}, c2, i2] = fixedUtility(Mm, U1{pick(ctx.has(b, ia(q)), b, a)}, ctx.attrNames{ia(q)}, d.vb(q), ctx.BASE);
        end
        d.comp(q) = c1 || c2;
        interact = interact || i1 || i2;
        if ~d.comp(q)
            unknown{end + 1} = ctx.attrNames{ia(q)}; %#ok<AGROW>
        end
    end
    d.comp = logical(d.comp);
    dom(end + 1) = d; %#ok<AGROW>
end
pn = arrayfun(@(d) sprintf('%s-%s', ctx.alts{d.a}, ctx.alts{d.b}), dom, 'UniformOutput', false);
notes{end + 1} = sprintf('Dominance: a task with a dominated or identical alternative breaks the constraints, for %s (ranking from the prior means of model 1).', strjoin(pn, ', '));
if ~isempty(unknown)
    notes{end + 1} = sprintf('Dominance: zero priors give no ranking for %s; tasks that differ on these attributes are never treated as dominated.', strjoin(unique(unknown, 'stable'), ', '));
end
if interact
    notes{end + 1} = 'Dominance: interaction terms are ignored in the ranking (main effects only).';
end
end

function [u, comp, interact] = partialUtility(Mm, j, k, L)
u = zeros(L, 1);
comp = false;
interact = false;
for t = find(Mm.tAlt == j & any(Mm.tCol == k, 2)')
    if Mm.tNF(t) == 1
        u = u + Mm.b0(Mm.tPar(t)) * Mm.tConst(t) * Mm.tTab{t, 1};
        comp = comp || Mm.b0(Mm.tPar(t)) ~= 0;
    else
        interact = true;
    end
end
end

function v = fixedLevels(ctx, j, other)
% Level of every attribute that is fixed in alternative j; NaN for those that
% vary. An attribute that j does not have counts as the level at which it adds
% nothing to the utility of the other alternative (its terms in model 1): 0, or
% the base level with dummy coding. NaN if there is no such level.
v = nan(1, numel(ctx.attrNames));
for i = find(ctx.colIndex(j, :) == 0)
    a = ctx.attrNames{i};
    if ctx.has(j, i) || (isfield(ctx.FX, ctx.alts{j}) && isfield(ctx.FX.(ctx.alts{j}), a))
        v(i) = ctx.FX.(ctx.alts{j}).(a);      % also a level that the card shows although the utility of j does not use it (a status quo with a constant only)
        continue
    end
    z = [];
    for t = 1:numel(other)
        f = find(strcmp(a, other(t).attrs), 1);
        if isempty(f), continue; end
        z(end + 1) = 0; %#ok<AGROW>
        if f == 1 && strcmp(other(t).coding, 'dummy'), z(end) = ctx.BASE.(a); end
        if f == 1 && strcmp(other(t).coding, 'effects'), z(end) = NaN; end
    end
    if ~isempty(z) && all(z == z(1))
        v(i) = z(1);
    end
end
end

function tf = hasFixed(ctx, j, i)
% Alternative j has a fixed level of attribute i in the specification.
tf = isfield(ctx.FX, ctx.alts{j}) && isfield(ctx.FX.(ctx.alts{j}), ctx.attrNames{i});
end

function v = pick(c, a, b)
if c, v = a; else, v = b; end
end

function [u, comp, interact] = fixedUtility(Mm, terms, attr, v, base)
% The same as partialUtility for an attribute that is fixed at level v.
u = 0;
comp = false;
interact = false;
for t = 1:numel(terms)
    if ~any(strcmp(attr, terms(t).attrs)), continue; end
    if numel(terms(t).attrs) > 1
        interact = true;
        continue
    end
    r = Mm.reg(strcmp(terms(t).par, {Mm.reg.name}));
    switch r.coding
        case 'linear',  x = v;
        case 'dummy',   x = double(v == r.nb);
        case 'effects', x = double(v == r.nb) - double(v == base.(attr));
    end
    u = u + x(:)' * Mm.b0(r.idx);
    comp = comp || any(Mm.b0(r.idx) ~= 0);
end
end

function mp = mirrorPairs(C)
% Pairs of alternatives whose columns can be exchanged to detect mirror-image
% duplicate tasks (same attributes with the same level sets, and no attribute
% that is fixed at different levels in the two).
mp = struct('ka', {}, 'kb', {});
for a = 1:C.J - 1
    for b = a + 1:C.J
        ia = find(C.colIndex(a, :) > 0 | C.colIndex(b, :) > 0);
        if isempty(ia) || ~isequal(C.colIndex(a, ia) > 0, C.colIndex(b, ia) > 0), continue; end
        ka = C.colIndex(a, ia);
        kb = C.colIndex(b, ia);
        same = all(arrayfun(@(q) isequal(C.levels{ka(q)}, C.levels{kb(q)}), 1:numel(ka)));
        if same && any(arrayfun(@(d) d.a == a && d.b == b && all([d.ka d.kb] > 0), C.dom))
            mp(end + 1) = struct('ka', ka, 'kb', kb); %#ok<AGROW>
        end
    end
end
end

% =============================================================================
function checkFields(s, known, where)
f = fieldnames(s);
for i = 1:numel(f)
    if ~any(strcmp(f{i}, known))
        dd_err('spec:unknownField', '%s has an unknown field ''%s''. Known fields: %s.', where, f{i}, strjoin(known, ', '));
    end
end
end

function v = getf(s, name, default)
if isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function c = toCellstr(v, where)
if ischar(v)
    c = {v};
elseif isstring(v)
    c = cellstr(v(:))';
elseif iscellstr(v) %#ok<ISCLSTR>
    c = v(:)';
elseif iscell(v) && all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), v(:)))
    c = cellfun(@char, v(:)', 'UniformOutput', false);
else
    dd_err('spec:type', '%s must be text or a list of text values.', where);
end
c = strtrim(c);
end

function n = reqInt(spec, name, minVal)
if ~isfield(spec, name) || isempty(spec.(name))
    dd_err(['spec:' name], 'spec.%s is required.', name);
end
if ~isnumeric(spec.(name))
    dd_err(['spec:' name], 'spec.%s must be a number (an integer >= %d), not text.', name, minVal);
end
n = double(spec.(name));
if ~isscalar(n) || ~isfinite(n) || n ~= round(n) || n < minVal
    dd_err(['spec:' name], 'spec.%s must be an integer >= %d.', name, minVal);
end
end

function v = levelVector(x, where, minN)
if ~isnumeric(x) && ~islogical(x)
    dd_err('spec:levels', '%s must be a numeric vector of levels (use spec.labels for text labels).', where);
end
v = double(x(:)');
if numel(v) < minN || any(~isfinite(v))
    dd_err('spec:levels', '%s needs at least %d finite levels.', where, minN);
end
v = asDecimal(v, []);
if numel(unique(v)) < numel(v)
    dd_err('spec:levels', '%s has repeated levels.', where);
end
end

function v = asDecimal(v, others)
% 0.1:0.1:0.5 holds 0.30000000000000004, and -0.3:0.1:0.5 holds 5.6e-17. Such
% a level is taken as the decimal it stands for, so that rules, base and fixed
% levels that say 0.3 or 0 meet it. Levels that are no short decimals (1/3)
% and numbers typed as decimals stay as they are, bit for bit. others: levels
% of the same attribute; the largest one gives the size of rounding errors.
scale = max(abs([v(:); others(:)]));
dec = 11 - floor(log10(scale));          % decimals that give the largest level 12 digits
if dec >= 0 && dec <= 22                 % (10^22 is the last power of ten that is exact)
    s = round(v * 10^dec) / 10^dec;
    near = abs(v - s) <= 8 * eps(scale);
    v(near) = s(near);
end
end

function mustBeAlt(name, alts, where)
if ~any(strcmp(name, alts))
    dd_err('spec:alternatives', '%s refers to ''%s'', which is not an alternative (%s).', where, name, strjoin(alts, ', '));
end
end

function mustBeAttr(name, attrNames, where)
if ~any(strcmp(name, attrNames))
    dd_err('spec:attributes', '%s refers to ''%s'', which is not an attribute (%s).', where, name, strjoin(attrNames, ', '));
end
end

function e = expandFreq(x, L, attr, what)
if ~isnumeric(x)
    dd_err('spec:frequency', 'spec.frequency.%s.%s must be one non-negative integer, or one per level (%d), not text.', attr, what, L);
end
e = double(x(:));
if isscalar(e)
    e = e * ones(L, 1);
end
if numel(e) ~= L || any(e < 0) || any(e ~= round(e))
    dd_err('spec:frequency', 'spec.frequency.%s.%s must be one non-negative integer, or one per level (%d).', attr, what, L);
end
end

function t = textOf(spec, name, default)
% Text value of a field of the specification.
t = default;
if isfield(spec, name) && ~isempty(spec.(name))
    t = spec.(name);
    if ~(ischar(t) || (isstring(t) && isscalar(t)))
        dd_err(['spec:' name], 'spec.%s must be text.', name);
    end
    t = char(t);
end
end

function c = critName(txt, where)
% Letter of a criterion from its name in the specification.
c = lower(strtrim(char(txt)));
switch c
    case {'d', 'd-error', 'derror'}, c = 'd';
    case {'a', 'a-error', 'aerror'}, c = 'a';
    case {'c', 'c-error', 'cerror', 'wtp'}, c = 'c';
    case {'s', 's-error', 'serror'}, c = 's';
    otherwise
        dd_err('spec:criterion', ['%s must be ''d'' (D-error), ''a'' (A-error), ''c'' (C-error: variances of the willingness to pay) ' ...
            'or ''s'' (S-error: sample size).'], where);
end
end

function p = nearZero(Mm, ic)
% Share of the prior of a negative coefficient that lies above a quarter of its
% mean (for a lognormal coefficient: of the prior of the mean of its logarithm
% that gives less than a quarter of the median).
a = Mm.ba(ic);
b = Mm.bb(ic);
if Mm.rdist(ic) == 2
    lim = Mm.b0(ic) - log(4);
    if Mm.bdist(ic) == 1
        p = 0.5 * erfc((a - lim) / b / sqrt(2));
    else
        p = min(1, max(0, (lim - a) / (b - a)));
    end
    return
end
lim = Mm.b0(ic) / 4;
if Mm.bdist(ic) == 1            % normal with mean a and standard deviation b
    p = 0.5 * erfc((lim - a) / b / sqrt(2));
else                            % uniform between a and b
    p = min(1, max(0, (b - lim) / (b - a)));
end
end

function v = flagOf(spec, name)
% true/false value of a field of the specification (default true).
v = true;
if isfield(spec, name) && ~isempty(spec.(name))
    v = spec.(name);
    if ~((islogical(v) || isnumeric(v)) && isscalar(v) && isreal(v) && (v == 0 || v == 1))
        dd_err(['spec:' name], 'spec.%s must be true or false.', name);
    end
    v = logical(v);
end
end
