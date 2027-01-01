function [msg, stop] = dd_identify(C, D)
%DD_IDENTIFY Coefficients that no design can tell apart. Internal.
%   [msg, stop] = DD_IDENTIFY(C) looks at the feasible choice tasks of the
%   compiled specification C (all of them when they can be listed, otherwise a
%   random sample) and, for every model with a positive weight, at the
%   coefficients that are estimated and enter utility additively (not the
%   coefficients that are taken as known, not lognormal ones). A combination of
%   their regressors that is the same in every alternative of every task means
%   that no design can tell these coefficients apart. Examples: a constant of
%   the status quo next to a dummy coded attribute whose base level only the
%   status quo has; the main effect of a scenario variable.
%   msg   one message per model, for the advice (warnings).
%   stop  the subset that is certain: all feasible tasks were listed and the
%         dependency holds exactly in whole numbers (the weights of the
%         coefficients, or a multiple of them up to 24 times, are whole, and
%         the sum is exactly zero in integer arithmetic). Only these stop a
%         search. A dependency found in a sample, or only numerically, is a
%         warning: the information matrix of the design decides.
%   When all feasible tasks are listed and they give fewer independent choice
%   observations than the model has coefficients, msg says so (no stop: the
%   search reports the number of tasks first).
%   [msg, stop] = DD_IDENTIFY(C, D) uses the tasks D (level indices) instead;
%   nothing is certain then.
%
%   Only the coefficients are checked (for random coefficients: their means),
%   not the spreads. Empty outputs do not prove identification by a given
%   design.
msg = {};
stop = {};
complete = nargin < 2 && prod(C.L) <= 2e4;
if nargin < 2
    K = C.K;
    if prod(C.L) <= 2e4
        g = cell(1, K);
        for k = 1:K
            g{k} = 1:C.L(k);
        end
        [g{:}] = ndgrid(g{:});
        D = cell2mat(cellfun(@(v) v(:), g, 'UniformOutput', false));
    else
        rs = RandStream('mt19937ar', 'Seed', 4711);
        D = zeros(4000, K);
        for k = 1:K
            D(:, k) = randi(rs, C.L(k), 4000, 1);
        end
    end
    D = D(dd_rowok(C, D), :);
end
for m = 1:C.M
    Mm = C.model(m);
    if C.w(m) == 0, continue, end
    keep = Mm.rdist(:) ~= 2;
    if strcmp(Mm.exMode, 'known')
        keep = keep & reshape(Mm.eff(1:Mm.P), [], 1);
    end
    P = nnz(keep);
    if P == 0, continue, end
    if size(D, 1) * (Mm.J - 1) < P
        % too few tasks to look for dependencies; when these are all the feasible tasks, no design has more
        if complete && size(D, 1) > 0
            msg{end + 1} = sprintf(['Model %s cannot be identified by any design: its %d coefficients need at least %d independent choice observations, ' ...
                'but the %d feasible choice task(s) give at most %d (%d alternatives, one difference less in each task). Relax the constraints, add levels ' ...
                'or attributes, or drop coefficients.'], Mm.name, P, P, size(D, 1), size(D, 1) * (Mm.J - 1), Mm.J); %#ok<AGROW>
        end
        continue
    end
    labels = Mm.parNames(keep);
    X = dd_X(Mm, D);
    X = X(:, keep, :);
    Xd = reshape(permute(X(2:end, :, :) - X(1, :, :), [1 3 2]), [], P);
    sc = max(abs(Xd), [], 1);
    sc(sc == 0) = 1;
    Xs = Xd ./ sc;
    [~, S, V] = svd(Xs, 0);
    s = diag(S);
    N = V(:, s <= 1e-9 * max(s(1), realmin));
    if isempty(N)
        continue
    end
    B = rref((N ./ sc')');             % one dependency per row, in the units of the regressors
    part = cell(1, size(B, 1));
    soft = cell(1, size(B, 1));
    certified = false(1, size(B, 1));
    used = true(1, size(B, 1));
    for i = 1:size(B, 1)
        if ~any(B(i, :))
            used(i) = false;                   % rref emptied the row (regressors of very different size next to another dependency)
            continue
        end
        c = B(i, :) / max(abs(B(i, :)));
        % which coefficients are part of the dependency is decided where every regressor has size one:
        % in the units of the regressors a weight can be tiny only because its regressor is large
        cs = abs(B(i, :)) .* sc;
        in = cs > 1e-7 * max(cs);
        idx = find(in);
        zz = c(:) / min(abs(c(idx)));          % the smallest coefficient of the dependency becomes 1
        zz(~in) = 0;
        % whole numbers: these weights, or a small multiple of them (3 and -2 are 1.5 and -1 here, and whole when doubled)
        z = [];
        for q = 1:24
            if max(abs(q * zz - round(q * zz))) < 1e-6
                z = round(q * zz);
                break
            end
        end
        certified(i) = complete && ~isempty(z) && all(Xd(:) == fix(Xd(:))) && ...
            max(abs(Xd(:))) * sum(abs(z)) < flintmax / 2 && all(Xd * z == 0);
        if isscalar(idx)
            part{i} = sprintf(['%s has no variation between the alternatives of any feasible choice task (its regressor is the same in all ' ...
                'of them), so no design can estimate it'], labels{idx});
            soft{i} = sprintf('%s has no variation between the alternatives', labels{idx});
        else
            c = c / c(idx(1));
            terms = arrayfun(@(q) term(c(q), labels{q}, q == idx(1)), idx, 'UniformOutput', false);
            part{i} = sprintf(['%s cannot be told apart: the regressors of %s add up to the same value in every alternative of every ' ...
                'feasible choice task'], strjoin(labels(idx), ', '), strtrim(strjoin(terms, ' ')));
            soft{i} = sprintf('the regressors of %s add up to (nearly) the same value in every alternative', strtrim(strjoin(terms, ' ')));
        end
    end
    part = part(used);
    soft = soft(used);
    certified = certified(used);
    if any(certified)
        stop{end + 1} = sprintf(['Model %s is not identified by any design: %s. Drop one of these coefficients or change the levels. The usual cause ' ...
            'is a constant next to a dummy coded attribute whose base level only that alternative takes, or an effect of a scenario variable that ' ...
            'is not interacted with an attribute.'], Mm.name, strjoin(part(certified), '; ')); %#ok<AGROW>
        msg{end + 1} = stop{end}; %#ok<AGROW>
    end
    if any(~certified)
        msg{end + 1} = sprintf(['Model %s may not be identified: in the %d feasible choice tasks that were checked (%s) %s. If that holds for ' ...
            'every task, no design can tell these coefficients apart. Check the coding; the information matrix of the design decides.'], ...
            Mm.name, size(D, 1), ternary(complete, 'all of them', 'a sample'), strjoin(soft(~certified), '; ')); %#ok<AGROW>
    end
end
end

function t = term(c, name, first)
sgn = '+';
if c < 0, sgn = '-'; end
if first && c > 0, sgn = ''; end
a = abs(c);
if abs(a - 1) < 1e-9
    t = strtrim(sprintf('%s %s', sgn, name));
else
    t = strtrim(sprintf('%s %.4g x %s', sgn, a, name));
end
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
