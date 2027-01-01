function W = dd_wtp(C, Mm, decl, where)
%DD_WTP Willingness-to-pay ratios of one model. Internal.
%   W = DD_WTP(C, Mm, decl, where) reads the declaration decl (spec.wtp or
%   model.wtp: the name of the cost coefficient, or a struct with fields cost,
%   parameters and weights; [] when there is none) for the compiled model Mm
%   (its eff and exMode set). where names the field in error messages.
%   weights is one number for each entry of parameters, or 'relative': every
%   ratio is then weighted by 1 / value^2, with its value at the prior means, so
%   that the C-error is the sum of the squared relative standard errors there.
%   These weights are the same for every prior draw: the criterion stays one
%   weighted sum of variances.
%
%   W.cost      index (1 to P) of the cost coefficient; 0 when none is known
%   W.costName  its name
%   W.num       1-by-K indices of the coefficients in the numerators
%   W.w         K-by-1 weights of the ratios in the C-error
%   W.weighted  the specification gave weights (numbers or 'relative')
%   W.relative  the weights are 1 / value^2 at the prior means
%   W.declared  the specification named the cost coefficient
%   W.why       W.cost = 0 or K = 0: the reason, as the end of a sentence
%   W.notes     remarks on how the ratios are to be read
%
%   The k-th ratio is -b(W.num(k)) / b(W.cost), b being the coefficients at the
%   middle of their distributions (dd_beta0: means; medians of lognormal
%   coefficients).
%
%   A declared cost coefficient must be the linear coefficient of one attribute,
%   outside interactions, with a negative prior (the rule of dce_simulate for
%   'Cost'); anything else is an error dce:spec:wtp. Without a declaration the
%   cost coefficient is the only coefficient that meets this rule and carries a
%   cost-like word (dd_costnames) in its name or in the name of its attribute.

W = struct('cost', 0, 'costName', '', 'num', zeros(1, 0), 'w', zeros(0, 1), 'weighted', false, 'relative', false, 'declared', false, 'why', '', 'notes', {{}});
P = Mm.P;
b = dd_beta0(Mm);
isConst = cellfun(@(nm) any(strcmp(nm, Mm.constantNames)), Mm.parBase(:));
attrOf = cell(P, 1);            % the attribute of a coefficient that multiplies one attribute only, linearly
fits = false(P, 1);
for p = 1:P
    [fits(p), attrOf{p}] = isPlain(C, Mm, p);
end

names = {};
weights = [];
if isempty(decl)
    % ---- no declaration: a single coefficient that looks like a cost
    costly = dd_costnames();
    [~, ~, regNames] = dd_regrange(C, Mm);
    like = false(P, 1);
    for p = 1:P
        like(p) = fits(p) && ~isConst(p) && ~isempty(intersect(regexp(lower(regNames{p}), '[a-z]+', 'match'), costly));
    end
    hit = find(like & b < 0);
    if isscalar(hit)
        W.cost = hit;
    elseif isempty(hit) && any(like)
        W.why = sprintf('the prior of %s is not negative', strjoin(Mm.parNames(like), ', '));
        return
    elseif isempty(hit)
        W.why = 'no linear coefficient of a single attribute has a cost-like name (cost, price, fee, tax, ...)';
        return
    else
        W.why = sprintf('more than one coefficient looks like a cost coefficient (%s)', strjoin(Mm.parNames(hit), ', '));
        return
    end
else
    % ---- the declaration
    W.declared = true;
    if ischar(decl) || (isstring(decl) && isscalar(decl))
        costName = char(decl);
    elseif isstruct(decl) && isscalar(decl)
        f = fieldnames(decl);
        bad = setdiff(f, {'cost', 'parameters', 'weights'});
        if ~isempty(bad)
            dd_err('spec:unknownField', '%s has an unknown field ''%s''. Known fields: cost, parameters, weights.', where, bad{1});
        end
        if ~isfield(decl, 'cost') || ~(ischar(decl.cost) || (isstring(decl.cost) && isscalar(decl.cost))) || isempty(char(decl.cost))
            dd_err('spec:wtp', '%s.cost is required: the name of the cost coefficient, e.g. ''b_cost''.', where);
        end
        costName = char(decl.cost);
        if isfield(decl, 'parameters') && ~isempty(decl.parameters)
            names = decl.parameters;
            if ischar(names) || (isstring(names) && isscalar(names))
                names = {char(names)};
            elseif isstring(names)
                names = cellstr(names(:))';
            end
            if ~iscell(names) || ~all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), names(:)))
                dd_err('spec:wtp', '%s.parameters must be a list of names of coefficients.', where);
            end
            names = strtrim(cellfun(@char, names(:)', 'UniformOutput', false));
        end
        if isfield(decl, 'weights') && ~isempty(decl.weights) && (ischar(decl.weights) || (isstring(decl.weights) && isscalar(decl.weights)))
            if ~strcmpi(strtrim(char(decl.weights)), 'relative')
                dd_err('spec:wtp', ['%s.weights must hold one number for each entry of %s.parameters, or be ''relative'' (every ratio weighted by ' ...
                    '1 / value^2, with its value at the prior means).'], where, where);
            end
            W.weighted = true;
            W.relative = true;
        elseif isfield(decl, 'weights') && ~isempty(decl.weights)
            weights = decl.weights;
            W.weighted = true;
            if isempty(names)
                dd_err('spec:wtp', '%s.weights needs %s.parameters: one weight for each name listed there.', where, where);
            end
            if ~isnumeric(weights) || numel(weights) ~= numel(names) || any(~isfinite(weights(:))) || any(weights(:) < 0) || ~any(weights(:) > 0)
                dd_err('spec:wtp', '%s.weights must hold one non-negative number for each entry of %s.parameters (%d), not all zero.', where, where, numel(names));
            end
            weights = double(weights(:));
        end
    else
        dd_err('spec:wtp', ['%s must be the name of the cost coefficient, or a struct with the fields cost, parameters (optional) ' ...
            'and weights (optional).'], where);
    end
    ic = find(strcmp(costName, Mm.parNames));
    if isempty(ic)
        ic = find(strcmp(costName, Mm.parBase));
    end
    if isempty(ic)
        dd_err('spec:wtp', '%s.cost names ''%s'', which is not a coefficient of model %s. Coefficients: %s.', where, costName, Mm.name, ...
            strjoin(unique(Mm.parBase, 'stable'), ', '));
    end
    if ~isscalar(ic) || ~fits(ic) || isConst(ic)
        dd_err('spec:wtp', ['%s.cost must name the linear coefficient of one cost attribute that is not part of an interaction; %s is not ' ...
            '(it is dummy or effects coded, a constant, or it multiplies a product of attributes). A willingness to pay from another ' ...
            'specification of the cost needs its own contrast after estimation.'], where, costName);
    end
    if ~(b(ic) < 0)
        dd_err('spec:wtp', ['The prior of the cost coefficient %s is %g. The willingness to pay is -b / %s and needs a negative cost coefficient: ' ...
            'check the sign of the prior (a zero prior gives no ratio at all).'], Mm.parNames{ic}, b(ic), Mm.parNames{ic});
    end
    W.cost = ic;
end
ic = W.cost;
W.costName = Mm.parNames{ic};

% ---- numerators
onCost = false(P, 1);           % coefficients of terms that hold the cost attribute (interactions with the cost)
for p = 1:P
    cols = Mm.tCol(Mm.tPar == p, :);
    cols = cols(cols > 0);
    onCost(p) = p ~= ic && any(strcmp(attrOf{ic}, C.colAttr(cols)));
end
if isempty(names)
    num = find(reshape(Mm.eff(1:P), [], 1) & ~isConst & ~onCost & (1:P)' ~= ic)';
    w = ones(numel(num), 1);
    if any(onCost & reshape(Mm.eff(1:P), [], 1))
        W.notes{end + 1} = sprintf(['Willingness to pay, model %s: %s also multiplies the cost attribute (%s), so its ratio to %s is not a willingness ' ...
            'to pay and is left out. The other ratios hold where %s is the whole marginal utility of the cost (the interacting variable is zero).'], ...
            Mm.name, strjoin(Mm.parNames(onCost), ', '), attrOf{ic}, W.costName, W.costName);
    end
else
    num = zeros(1, 0);
    w = zeros(0, 1);
    for i = 1:numel(names)
        hit = find(strcmp(names{i}, Mm.parNames));
        if isempty(hit)
            hit = find(strcmp(names{i}, Mm.parBase));
        end
        if isempty(hit)
            dd_err('spec:wtp', '%s.parameters names ''%s'', which is not a coefficient of model %s. Coefficients: %s.', where, names{i}, Mm.name, ...
                strjoin(unique(Mm.parBase, 'stable'), ', '));
        end
        if any(hit == ic)
            dd_err('spec:wtp', '%s.parameters lists the cost coefficient %s itself.', where, W.costName);
        end
        if any(ismember(hit, num))
            dd_err('spec:wtp', '%s.parameters lists %s more than once.', where, names{i});
        end
        num = [num hit(:)']; %#ok<AGROW>
        wi = 1;
        if ~isempty(weights)
            wi = weights(i);
        end
        w = [w; repmat(wi, numel(hit), 1)]; %#ok<AGROW>
    end
end
W.num = num;
W.w = w;
if isempty(num)
    W.why = sprintf('no coefficient is left to divide by the cost coefficient %s', W.costName);
    return
end
if W.relative
    val = -b(num(:)) / b(ic);
    if any(val == 0)
        dd_err('spec:wtp', ['%s.weights = ''relative'' divides by the ratios at the prior means, and the prior of %s is zero. Give it a prior, ' ...
            'leave it out of %s.parameters, or give numbers as weights.'], where, strjoin(Mm.parNames(num(val == 0)), ', '), where);
    end
    W.w = 1 ./ val.^2;
    W.notes{end + 1} = sprintf(['Willingness to pay, model %s: every ratio is weighted by 1 / value^2 with its value at the prior means ' ...
        '(wtp.weights = ''relative''), so the C-error is the sum of the squared relative standard errors of the ratios there. The weights ' ...
        'are the same for every prior draw.'], Mm.name);
end
if Mm.rdist(ic) > 0 || any(Mm.rdist(num) > 0)
    W.notes{end + 1} = sprintf(['Willingness to pay, model %s: for random coefficients the ratios are those of the middle of the distributions ' ...
        '(means; the median of a lognormal coefficient), not the distribution of the willingness to pay between respondents.'], Mm.name);
end
coded = arrayfun(@(p) Mm.reg(cellfun(@(ix) any(ix == p), {Mm.reg.idx})).coding, num, 'UniformOutput', false);
if any(strcmp(coded, 'effects'))
    W.notes{end + 1} = sprintf(['Willingness to pay, model %s: the ratio of an effects coded level is relative to the mean of the levels of its attribute ' ...
        '(of a dummy coded level: to the base level).'], Mm.name);
end
end

% =============================================================================
function [tf, attr] = isPlain(C, Mm, p)
% p is the linear coefficient of one attribute and multiplies nothing else.
attr = '';
r = Mm.reg(cellfun(@(ix) any(ix == p), {Mm.reg.idx}));
tt = find(Mm.tPar == p);
tv = tt(Mm.tNF(tt) == 1);
tf = strcmp(r.coding, 'linear') && ~isempty(tv) && all(Mm.tNF(tt) <= 1) && all(Mm.tConst(tv) == 1);
if tf
    a = unique(C.colAttr(Mm.tCol(tv, 1)));
    tf = isscalar(a);
    if tf
        attr = a{1};
    end
end
end
