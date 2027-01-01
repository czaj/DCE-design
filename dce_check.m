function info = dce_check(spec, varargin)
%DCE_CHECK Validate a specification and show how the toolbox reads it.
%
%   DCE_CHECK(spec) checks a specification (struct, .json file or Ngene .ngs /
%   .ngd file) without searching, and prints:
%     - the design columns with their levels and allowed level frequencies,
%     - every coefficient of every model with the level it belongs to (dummy
%       and effects coding), its base level, its prior and, for random
%       coefficients, its distribution; for a correlated prior
%       (model.priorCovariance) the prior shows its standard deviation, and
%       info.models{m}.priorCorrelation holds the correlations; the criterion
%       of the model and the willingness to pay that the priors imply (when a
%       cost coefficient is declared in wtp or found by its name),
%     - the constraints, and the share of random choice tasks they allow,
%     - notes about what the toolbox assumed,
%     - advice: the size of the problem, rows and blocks against level balance,
%       priors, constraints (see dce_advise).
%   Any problem raises an error (identifier dce:spec:*) that names the field;
%   a sequential orthogonal design (spec.type) that cannot be built because
%   the alternatives differ in their numbers of levels raises dce:orthogonal:type.
%   info = DCE_CHECK(spec) returns the same as a struct and prints nothing;
%   DCE_CHECK(spec, 'Verbose', true) does both.
%
%   Run it before dce_design: it takes a moment and shows whether priors are
%   attached to the intended levels.
%
%   See also dce_design, dce_evaluate, dce_ngene.

verbose = nargout == 0;
if mod(numel(varargin), 2) ~= 0
    error('dce:options:type', 'Options must be name-value pairs.');
end
for i = 1:2:numel(varargin)
    if strcmpi(char(varargin{i}), 'Verbose')
        verbose = varargin{i + 1};
        if ~(islogical(verbose) || isnumeric(verbose)) || ~isscalar(verbose)
            error('dce:options:value', 'Option Verbose must be true or false.');
        end
        verbose = logical(verbose);
    else
        error('dce:options:unknown', 'Unknown option ''%s''.', char(varargin{i}));
    end
end
spec = dd_readspec(spec);
% full factorial and orthogonal designs set their own number of rows
ownRows = isfield(spec, 'type') && ~isempty(spec.type) && ~strcmpi(char(spec.type), 'efficient');
if ownRows
    if ~any(strcmpi(spec.type, {'full','orthogonal','orthogonal-simultaneous','orthogonal-sequential'}))
        dd_err('spec:type', 'Unknown design type. Use efficient, full, orthogonal or orthogonal-sequential.');
    end
    specC = spec;
    rowsGiven = isfield(spec, 'rows') && ~isempty(spec.rows);
    validRows = rowsGiven && isnumeric(spec.rows) && isscalar(spec.rows) && spec.rows >= 2 && spec.rows == round(spec.rows);
    if ~rowsGiven || (validRows && ~strcmpi(char(spec.type), 'full'))
        specC.rows = 1e6;               % spec.rows is only a lower bound for orthogonal designs
    end
    specC.balance = 'none';
    for f = {'frequency', 'blocks'}
        if isfield(specC, f{1}), specC = rmfield(specC, f{1}); end
    end
    C = dd_compile(specC);
    if strcmpi(char(spec.type), 'orthogonal-sequential')
        dd_orthcols(C, 'sequential');   % the same numbers of levels in every alternative, or dce:orthogonal:type as from dce_orthogonal
    end
    if rowsGiven
        specC.rows = spec.rows;
        C.S = spec.rows;
        C.hash = dd_spechash(specC);
    end
    C.notes{end + 1} = sprintf(['Design type ''%s'': the number of rows and the level frequencies are set by the construction ' ...
        '(see dce_full, dce_orthogonal); the counts below are not binding.'], char(spec.type));
else
    C = dd_compile(spec);
end
dd_options(C.spec);

info = struct();
info.name = C.name;
info.rows = C.S;
info.blocks = C.B;
info.alternatives = C.altNames;
info.columns = table(C.colName(:), cellfun(@(v) mat2str(v), C.levels(:), 'UniformOutput', false), ...
    cellfun(@(v) mat2str(v'), C.lo(:), 'UniformOutput', false), cellfun(@(v) mat2str(min(v, C.S)'), C.hi(:), 'UniformOutput', false), ...
    'VariableNames', {'Column', 'Levels', 'MinCount', 'MaxCount'});
fx = {};
fa = fieldnames(C.fixed);
for i = 1:numel(fa)
    fb = fieldnames(C.fixed.(fa{i}));
    for q = 1:numel(fb)
        fx{end + 1} = sprintf('%s.%s = %g', fa{i}, fb{q}, C.fixed.(fa{i}).(fb{q})); %#ok<AGROW>
    end
end
info.fixed = fx(:);
info.models = cell(1, C.M);
distName = {'fixed', 'normal', 'lognormal', 'uniform', 'triangular'};
for m = 1:C.M
    Mm = C.model(m);
    n = Mm.P;
    par = Mm.parNames(:);
    coding = repmat({'linear'}, n, 1);
    attr = repmat({''}, n, 1);
    level = nan(n, 1);
    base = nan(n, 1);
    for ri = 1:numel(Mm.reg)
        r = Mm.reg(ri);
        coding(r.idx) = {r.coding};
        if ~strcmp(r.coding, 'linear')
            attr(r.idx) = {r.attr};
            level(r.idx) = r.nb;
            base(r.idx) = C.base.(r.attr);
        end
    end
    prior = cell(n, 1);
    random = cell(n, 1);
    for p = 1:n
        switch Mm.bdist(p)
            case 0, prior{p} = sprintf('%g', Mm.b0(p));
            case 1, prior{p} = sprintf('N(%g, %g)', Mm.ba(p), Mm.bb(p));
            case 2, prior{p} = sprintf('U(%g, %g)', Mm.ba(p), Mm.bb(p));
        end
        if Mm.rdist(p) == 0
            random{p} = '';
        else
            sg = '';
            if Mm.rsign(p) < 0, sg = '-'; end
            switch Mm.sdist(p)
                case 0, sp = sprintf('%g', Mm.s0(p));
                case 1, sp = sprintf('N(%g, %g)', Mm.sa(p), Mm.sb(p));
                case 2, sp = sprintf('U(%g, %g)', Mm.sa(p), Mm.sb(p));
            end
            random{p} = sprintf('%s%s(%s)', sg, distName{Mm.rdist(p) + 1}, sp);
        end
    end
    inCrit = Mm.eff(1:n);
    info.models{m} = struct('name', Mm.name, 'type', Mm.type, 'stat', Mm.stat, 'weight', C.w(m), ...
        'coefficients', table(par, coding, attr, level, base, prior, random, inCrit, ...
        'VariableNames', {'Coefficient', 'Coding', 'Attribute', 'Level', 'BaseLevel', 'Prior', 'Random', 'InCriterion'}), ...
        'reading', {readCoefficients(C, Mm, prior, random)}, 'criterion', Mm.crit, 'costCoefficient', Mm.wtp.costName, 'wtp', {readWtp(Mm)});
    if ~isempty(Mm.pcov)
        % correlated normal prior: the table shows its standard deviations, this field its correlations
        info.models{m}.priorCorrelation = struct('names', {Mm.pcov.names(:)}, 'matrix', Mm.pcov.V ./ (Mm.pcov.sd' * Mm.pcov.sd));
    end
end
info.reject = C.rejectExpr(:);
info.require = C.requireExpr(:);
info.dominancePairs = arrayfun(@(d) sprintf('%s-%s', C.altNames{d.a}, C.altNames{d.b}), C.dom, 'UniformOutput', false);
rs = RandStream('mt19937ar', 'Seed', 4711);
Dr = zeros(4000, C.K);
for k = 1:C.K
    Dr(:, k) = randi(rs, C.L(k), 4000, 1);
end
info.feasibleShare = mean(dd_rowok(C, Dr));
info.notes = C.notes(:);
if ownRows
    info.advice = struct('topic', {}, 'level', {}, 'text', {});
else
    info.advice = dd_advice(C);
end
info.specHash = C.hash;
if ownRows
    info.specHash = dd_spechash(spec);
    if ~rowsGiven, info.rows = NaN; end
    info.blocks = 1;
    if isfield(spec, 'blocks') && ~isempty(spec.blocks)
        v = spec.blocks;
        if ~(isnumeric(v) && isreal(v) && isscalar(v) && isfinite(v) && v >= 1 && v == floor(v))
            dd_err('spec:blocks', 'The block count must be a positive integer.');
        end
        info.blocks = v;
    end
    info.notes{end + 1} = 'Rows and blocks are requests. Missing row counts and final sizes are determined at construction.';
end

if verbose
    if ownRows
        fprintf('\nSpecification "%s": rows determined at construction, %d requested block(s), alternatives %s\n', C.name, info.blocks, strjoin(C.altNames, ', '));
    else
        fprintf('\nSpecification "%s": %d rows, %d block(s), alternatives %s\n', C.name, C.S, C.B, strjoin(C.altNames, ', '));
    end
    fprintf('\nDesign columns (%d):\n', C.K);
    disp(info.columns);
    if ~isempty(fx)
        fprintf('Fixed levels: %s\n\n', strjoin(fx, '; '));
    end
    for m = 1:C.M
        mm = info.models{m};
        fprintf('Model %s (%s, weight %g, prior draws summarised by: %s):\n', mm.name, mm.type, mm.weight, mm.stat);
        disp(mm.coefficients);
        if isfield(mm, 'priorCorrelation')
            pc = mm.priorCorrelation;
            off = pc.matrix(~eye(numel(pc.names)));
            fprintf('Correlated normal prior (priorCovariance) of %s: the standard deviations are those in the table, the correlations lie between %.2f and %.2f.\n\n', ...
                strjoin(pc.names, ', '), min([off; 0]), max([off; 0]));
        end
        fprintf('How model %s reads the priors (show this to the researcher):\n', mm.name);
        fprintf('  %s\n', mm.reading{:});
        critNames = struct('d', 'D-error', 'a', 'A-error', 'c', 'C-error (variances of the willingness to pay)', 's', 'S-error (sample size)');
        fprintf('Criterion of model %s: %s.\n', mm.name, critNames.(mm.criterion));
        if ~isempty(mm.wtp)
            fprintf('Willingness to pay that the priors of model %s imply:\n', mm.name);
            fprintf('  %s\n', mm.wtp{:});
        end
        fprintf('\n');
    end
    if ~isempty(info.reject), fprintf('Rejected when true:\n'); fprintf('  %s\n', info.reject{:}); end
    if ~isempty(info.require), fprintf('Required:\n'); fprintf('  %s\n', info.require{:}); end
    fprintf('Random choice tasks that satisfy all constraints: %s\n', dd_pct(info.feasibleShare, 1));
    for i = 1:numel(info.notes)
        fprintf('Note: %s\n', info.notes{i});
    end
    for i = 1:numel(info.advice)
        fprintf('Advice (%s, %s): %s\n', info.advice(i).topic, info.advice(i).level, info.advice(i).text);
    end
    fprintf('\n');
end
if nargout == 0
    clear info
end
end

% =============================================================================
function txt = readWtp(Mm)
% One sentence per ratio of the willingness to pay, at the middle of the priors.
txt = {};
W = Mm.wtp;
if W.cost == 0
    return
end
b = dd_beta0(Mm);
txt = cell(numel(W.num), 1);
for k = 1:numel(W.num)
    p = W.num(k);
    txt{k} = sprintf('%s: -(%.5g) / (%.5g) = %.5g in units of the cost attribute, per unit of its regressor.', Mm.parNames{p}, b(p), b(W.cost), -b(p) / b(W.cost));
    if W.weighted
        txt{k} = sprintf('%s Weight in the C-error: %.5g%s.', txt{k}, W.w(k), ternaryText(W.relative, ' (1 / value^2)', ''));
    end
end
end

function t = ternaryText(c, a, b)
if c, t = a; else, t = b; end
end

function txt = readCoefficients(C, Mm, prior, random)
% One sentence per coefficient: what it multiplies, against which base level,
% its prior and what the prior does over the range of the attribute.
[lo, hi] = dd_regrange(C, Mm);
b = dd_beta0(Mm);
txt = cell(Mm.P, 1);
for p = 1:Mm.P
    r = Mm.reg(cellfun(@(ix) any(ix == p), {Mm.reg.idx}));
    tt = find(Mm.tPar == p);
    alts = unique(C.altNames(Mm.tAlt(tt)), 'stable');
    cols = Mm.tCol(tt, :);
    cols = unique(cols(cols > 0));
    attrs = unique(C.colAttr(cols), 'stable');
    nm = Mm.parNames{p};
    if strcmp(r.coding, 'dummy')
        lvl = r.nb(p - r.idx(1) + 1);
        s = sprintf('%s: %s = %g compared with %s = %g (the base level)', nm, r.attr, lvl, r.attr, C.base.(r.attr));
        extra = setdiff(attrs, {r.attr}, 'stable');
        if ~isempty(extra), s = sprintf('%s, multiplied by %s', s, strjoin(extra, ' x ')); end
    elseif strcmp(r.coding, 'effects')
        lvl = r.nb(p - r.idx(1) + 1);
        s = sprintf(['%s: %s = %g compared with the average over the levels of %s (effects coding; the base level %g has minus the sum of the ' ...
            'other coefficients)'], nm, r.attr, lvl, r.attr, C.base.(r.attr));
    elseif isempty(attrs) && any(strcmp(r.name, Mm.constantNames))
        s = sprintf('%s: constant of %s (relative to the other alternatives)', nm, strjoin(alts, ', '));
    elseif isempty(attrs)
        s = sprintf('%s: enters only through fixed levels of %s', nm, strjoin(alts, ', '));
    else
        s = sprintf('%s: utility per unit of %s (values %g to %g)', nm, strjoin(attrs, ' x '), lo(p), hi(p));
    end
    if Mm.rdist(p) == 2
        signText = '';
        if Mm.rsign(p) < 0, signText = '-'; end
        s = sprintf('%s; lognormal: the coefficient is %sexp(m + s*z), prior m = %s gives a median coefficient of %.4g', s, ...
            signText, prior{p}, b(p));
    else
        s = sprintf('%s; prior %s', s, prior{p});
    end
    if ~isempty(Mm.pcov) && any(Mm.pcov.par == p & ~Mm.pcov.spread) && numel(Mm.pcov.par) > 1
        s = sprintf('%s, correlated with the priors of other parameters (priorCovariance)', s);
    end
    if hi(p) > lo(p) && b(p) ~= 0 && strcmp(r.coding, 'linear') && ~isempty(attrs)
        s = sprintf('%s; from the lowest to the highest value utility changes by %+.3g', s, b(p) * (hi(p) - lo(p)));
    end
    if ~isempty(random{p})
        s = sprintf('%s; varies between respondents: %s', s, random{p});
    end
    if ~Mm.eff(p)
        s = [s '; not in the criterion']; %#ok<AGROW>
    end
    txt{p} = [s '.'];
end
end
