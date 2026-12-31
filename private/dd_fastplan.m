function C = dd_fastplan(C, DR, withTable, small)
%DD_FASTPLAN Prepare the quick paths of the search. Internal.
%   C = DD_FASTPLAN(C, DR) adds C.fast, which dd_localsearch, dd_rowexchange and
%   dd_kick use to do the same arithmetic with fewer statements. Nothing in it
%   changes a result: every quick path computes what the general functions
%   compute, element by element in the same order, and a model or criterion
%   that a quick path does not cover goes through the general function.
%
%   C.fast.P1, P2    the pairs of rows (first and second row of each pair)
%   C.fast.crit{m}   constants of the D-error of model m for dd_dfast and
%                    dd_dgrad; empty when the general dd_crit and dd_critgrad
%                    must be used (the criterion of the model, C.model(m).crit,
%                    is not 'd', or the model is the Laplace surrogate of a
%                    panel model)
%   C.fast.tab       with DD_FASTPLAN(C, DR, true) and a small number of
%                    possible choice tasks: all of them, evaluated once for
%                    the draws DR (at most 100,000 tasks and 64 MB; 16 MB
%                    with DD_FASTPLAN(C, DR, true, true))
%       .stride      task number = 1 + (levels - 1) * stride'
%       .ok          the task satisfies the constraints (dd_rowok)
%       .I{m}        its information (dd_rowinfo), Pt-by-Pt-by-tasks-by-R
%                    empty for larger problems; the search then evaluates the
%                    tasks as it meets them
%
%   The table is used for sets of two or more tasks only. dd_rowinfo returns
%   the same numbers for a task whatever the other tasks of the call are, but
%   a single task with several prior draws goes through other code of
%   pagemtimes and can differ in the last bit.

M = C.M;
F = struct('crit', {cell(1, M)}, 'tab', [], 'P1', [], 'P2', []);
[F.P1, F.P2] = find(triu(true(C.S), 1));         % pairs of rows
act = find(C.w > 0)';
for m = act
    Mm = C.model(m);
    if ~strcmp(Mm.crit, 'd') || ~isempty(Mm.lap)
        continue
    end
    P = Mm.Pt;
    eff = logical(Mm.eff(:));
    K = struct('P', P, 'Pe', Mm.Peff, 'keep', [], 'keepRows', [], 'main', [], 'nuis', [], 'nuisRows', [], ...
        'stat', find(strcmp(Mm.stat, {'median', 'midmean'})), 'grad', false, 'R1', 1);
    if isempty(K.stat)
        K.stat = 0;                      % mean over prior draws
    end
    xs = Mm.xs(:);
    in = (1:P)';
    if ~all(eff) && strcmp(Mm.exMode, 'known')
        % known parameters: their rows and columns are dropped
        in = find(eff);
        K.keep = in;
        K.keepRows = reshape(in + (in' - 1) * P, [], 1);
        xs = xs(in);
        eff = true(numel(in), 1);
    end
    K.main = elimination(numel(in), xs);
    if ~all(eff)
        % nuisance parameters: the determinant of their block is divided out
        nu = find(~eff);
        K.nuisRows = reshape(nu + (nu' - 1) * numel(in), [], 1);
        K.nuis = elimination(numel(nu), xs(nu));
    end
    % the gradient: mean over prior draws, all parameters in the criterion or the others known
    K.grad = K.stat == 0 && isempty(K.nuis);
    F.crit{m} = K;
end
if nargin > 2 && withTable && C.S >= 2
    nFull = prod(C.L);
    bytes = 0;
    for m = act
        bytes = bytes + 8 * nFull * C.model(m).Pt^2 * DR(m).R;
    end
    limit = 6.4e7;
    if nargin > 3 && small
        limit = 1.6e7;
    end
    if nFull <= 1e5 && bytes <= limit
        g = cell(1, C.K);
        for k = 1:C.K
            g{k} = 1:C.L(k);
        end
        [g{:}] = ndgrid(g{:});
        D = zeros(nFull, C.K);
        for k = 1:C.K
            D(:, k) = g{k}(:);
        end
        T = struct('stride', [1 cumprod(C.L(1:end - 1))]', 'ok', dd_rowok(C, D), 'I', {cell(1, M)});
        for m = act
            T.I{m} = dd_rowinfo(C.model(m), dd_X(C.model(m), D), DR(m));
        end
        F.tab = T;
    end
end
C.fast = F;
end

function E = elimination(p, xs)
% Positions, in a matrix stored as a column of p*p elements, that the LDL'
% elimination of dd_logdet reads and writes when only the lower triangle is
% kept: pivot j is element dj(j); it changes the elements t{j} (i, k), i >= k > j,
% by the product of the elements a{j} (i, j) and b{j} (k, j) over the pivot.
E = struct('p', p, 'dj', ((1:p)' - 1) * p + (1:p)', 't', {cell(1, p - 1)}, 'a', {cell(1, p - 1)}, 'b', {cell(1, p - 1)}, 's2', []);
if ~isempty(xs)
    E.s2 = reshape(xs, p, 1).^2;
end
for j = 1:p - 1
    [i, k] = find(tril(true(p - j)));
    i = i + j;
    k = k + j;
    E.t{j} = i + (k - 1) * p;
    E.a{j} = i + (j - 1) * p;
    E.b{j} = k + (j - 1) * p;
end
end
