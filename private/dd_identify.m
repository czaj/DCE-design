function msg = dd_identify(C, D)
%DD_IDENTIFY Coefficients that no design can tell apart. Internal.
%   msg = DD_IDENTIFY(C) looks at the feasible choice tasks of the compiled
%   specification C (all of them when they can be listed, otherwise a random
%   sample) and returns one message for every model whose coefficients are
%   linearly dependent there: a combination of their regressors that is the
%   same in every alternative of every task. Such coefficients are not
%   identified by any design, whatever the search does. Examples: a constant
%   of the status quo next to a dummy coded attribute whose base level only
%   the status quo has; the main effect of a scenario variable.
%   msg = DD_IDENTIFY(C, D) uses the tasks D (level indices) instead.
%
%   Only the coefficients are checked (for random coefficients: their means),
%   not the spreads. An empty msg does not prove identification by a given
%   design: that is what the information matrix of the design says.

msg = {};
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
    P = Mm.P;
    if size(D, 1) * (Mm.J - 1) < 3 * P
        continue                       % too few feasible tasks in the sample to say anything
    end
    X = dd_X(Mm, D);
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
    for i = 1:size(B, 1)
        c = B(i, :) / max(abs(B(i, :)));
        idx = find(abs(c) > 1e-7);
        if isscalar(idx)
            part{i} = sprintf(['%s has no variation between the alternatives of any feasible choice task (its regressor is the same in all ' ...
                'of them), so no design can estimate it'], Mm.parNames{idx});
        else
            c = c / c(idx(1));
            terms = arrayfun(@(q) term(c(q), Mm.parNames{q}, q == idx(1)), idx, 'UniformOutput', false);
            part{i} = sprintf(['%s cannot be told apart: the regressors of %s add up to the same value in every alternative of every ' ...
                'feasible choice task'], strjoin(Mm.parNames(idx), ', '), strtrim(strjoin(terms, ' ')));
        end
    end
    msg{end + 1} = sprintf(['Model %s is not identified by any design: %s. Drop one of these coefficients or change the levels. The usual cause ' ...
        'is a constant next to a dummy coded attribute whose base level only that alternative takes, or an effect of a scenario variable that ' ...
        'is not interacted with an attribute.'], Mm.name, strjoin(part, '; ')); %#ok<AGROW>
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
