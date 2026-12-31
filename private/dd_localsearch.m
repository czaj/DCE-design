function [D, obj, st, cache] = dd_localsearch(C, D, DR, o, rs, cache, quick)
%DD_LOCALSEARCH Improve a design by swaps within columns and level changes. Internal.
%   Moves: exchange the levels of two tasks in one column (keeps the level
%   frequencies), or change one level where the frequency bounds leave room.
%   Columns are visited in random order. In a column the best move is applied
%   if it lowers the objective; the remaining moves that touch other rows are
%   then compared again, and applied while they keep improving. Passes repeat
%   until one finds no improving move, which makes the design a local optimum
%   with respect to all such moves.
%
%   The models are additive over tasks (mnl, rp, and the surrogates of
%   rppanel), so the information matrix is updated from the rows that change.
%   obj = sum_m w_m * criterion_m.
%
%   Few moves are evaluated in full. The gradient of the objective with
%   respect to the information matrix (dd_critgrad) gives the first-order
%   change of the objective for all moves of a column at the cost of one matrix
%   product. The o.ScreenTop*4 most promising moves are evaluated on all prior
%   draws. When a pass finds no improvement, the next one looks at all moves
%   that could improve the design: the first-order value is a lower bound on
%   the objective after the move, so the moves whose bound is not below the
%   present objective cannot. With a median over prior draws or a Laplace
%   surrogate it is not a bound, and that pass evaluates four times as many
%   moves as the others (all of them with o.FullCheck). With many prior
%   draws it is limited to 16 times as many (again, all with o.FullCheck).
%   With quick (true or false, the default) that last look is left out.
%
%   cache keeps, per column, the information of every row with every level of
%   that column, so that only rows that have changed are computed again. Pass
%   it on from call to call with the same model and draws.
%
%   Speed. Most of the time of a search is spent here, on small matrices, so
%   the number of statements counts more than the arithmetic. What can be
%   worked out once is in C.fast (dd_fastplan; made here if the caller has
%   not): the constants of the D-error (dd_dfast and dd_dgrad do what dd_crit
%   and dd_critgrad do), the pairs of rows and, for problems with few possible
%   tasks, the feasibility and the information of every task. Where the bound
%   is exact and no level can change, a move is tested against the constraints
%   only once its bound says that it could improve the design. None of this
%   changes which moves are made: every number that decides a move comes from
%   the same operations in the same order as before, and the general functions
%   remain in use for the criteria and models that the quick paths do not cover
%   (every model has its own criterion: the A-error, the C-error, the S-error
%   and the Laplace surrogate of a panel model go through dd_crit and
%   dd_critgrad, with the draws of the model).

S = C.S;
K = C.K;
M = C.M;
w = C.w;
crit = {C.model.crit};         % every model has its own criterion
act = find(w > 0)';
if ~isfield(C, 'fast')
    C = dd_fastplan(C, DR);
end
F = C.fast.crit;                         % per model: constants of the quick D-error, or empty
tab = C.fast.tab;                        % all tasks evaluated once, or empty
useTab = ~isempty(tab);
for m = act
    useTab = useTab && size(tab.I{m}, 4) == DR(m).R;      % the table belongs to the draws it was made with
end
if useTab
    id = (D - 1) * tab.stride + 1;       % number of the task in every row
else
    tab = [];
end
Is = cell(1, M);
It = cell(1, M);
fm = zeros(M, 1);
fr = cell(1, M);                         % D-error of every prior draw (quick path), for the gradient
G = cell(1, M);
gO = cell(1, M);                         % first-order change of the objective when a row is taken away
exact = true;
Rmax = 1;
nCells = 0;
nGather = 0;
hasCol = false(M, K);                    % model m has terms with column k
reuse = false(1, M);                     % one prior draw: the D-error after a move is the one computed when the move was compared
fv = cell(1, M);                         % D-error of the moves of a batch, per model (quick path)
for m = act
    Mm = C.model(m);
    if useTab
        Is{m} = tab.I{m}(:, :, id, :);
    else
        Is{m} = dd_rowinfo(Mm, dd_X(Mm, D), DR(m));
    end
    It{m} = sum(Is{m}, 3);
    if isempty(F{m})
        fm(m) = dd_crit(It{m}, Mm, crit{m}, DR(m));
    else
        [fm(m), fr{m}] = dd_dfast(It{m}, F{m});
    end
    Rmax = max(Rmax, DR(m).R);
    exact = exact && isempty(Mm.lap) && ~any(strcmp(Mm.stat, {'median', 'midmean'}));
    nCells = nCells + size(Is{m}, 1)^2 * S * sum(C.L) * DR(m).R;
    nGather = nGather + size(Is{m}, 1)^2 * S * max(C.L) * DR(m).R;
    hasCol(m, :) = ~cellfun('isempty', Mm.colTerms);
    reuse(m) = ~isempty(F{m}) && DR(m).R == 1;
end
keepCache = nCells <= 6e7;                % at most about 0.5 GB
% With the table of all tasks and little to copy, a column is read from the
% table at every visit; otherwise the cache keeps it and only the rows that
% have changed are computed (or read) again.
direct = useTab && nGather <= 1e4;
if nargin < 6 || isempty(cache)
    cache = cell(1, K);
end
quick = nargin > 6 && quick;
nTop = 4 * o.ScreenTop;
obj = sum(w(act) .* fm(act));
cnt = cell(1, K);
for k = 1:K
    cnt{k} = accumarray(D(:, k), 1, [C.L(k) 1]);
end
hw = C.hashW;
h = D * hw;
mw = zeros(K, 0);                        % hash weights of the mirror images of a task
if C.unique && C.mirror
    mw = C.mirrorW;
end
nMir = size(mw, 2);
hm = D * mw;                             % hash values of the mirror images of the rows (S-by-pairs)
st = struct('passes', 0, 'evaluations', 0, 'moves', 0, 'timedOut', false);
P1 = C.fast.P1;                          % pairs of rows
P2 = C.fast.P2;
batch = max(8, floor(4000 / Rmax));      % most moves evaluated at a time
nScreen = min(Rmax, o.ScreenDraws);
wide = false;
thr = obj * (1 - o.Tol);                 % a move must bring the objective below this
timed = o.deadline < Inf;
QI = cell(1, M);                         % information of every row with every level of the column (page s + (l-1)*S)

for pass = 1:o.MaxPasses
    improved = false;
    for k = randperm(rs, K)
        Lk = C.L(k);
        if Lk < 2
            continue
        end
        col = D(:, k);
        h0 = h;                          % the rows as they are when the column is entered
        hm0 = hm;
        Qh = [];                         % hash values of every row with every level, and of their mirror images:
        Qhm = [];                        % worked out when needed (columnHashes)
        if direct
            idm = id + ((1:Lk) - col) * tab.stride(k);
            for m = act
                if hasCol(m, k)
                    QI{m} = tab.I{m}(:, :, idm, :);
                else
                    QI{m} = [];
                end
            end
            Qok = tab.ok(idm);
        else
            [Q, cache] = columnInfo(C, D, DR, act, k, cache, keepCache, tab, hasCol);
            QI = Q.I;
            Qok = Q.ok;
        end
        % ---- swap moves
        v = col(P1) ~= col(P2);
        sa = P1(v);
        sb = P2(v);
        pa = sa + (col(sb) - 1) * S;
        pb = sb + (col(sa) - 1) * S;
        levelMoves = any(cnt{k} > C.lo{k}) && any(cnt{k} < C.hi{k});
        % lazy: the moves are tested against the constraints only when their bound is below the objective
        lazy = exact && ~levelMoves;
        if lazy
            rowA = sa; rowB = sb; posA = pa; posB = pb;
            nS = numel(sa);
        else
            ok1 = variantsOK();
            v = ok1(pa) & ok1(pb);
            if nMir > 0 && ~isempty(pa)
                v = v & all(Qhm(pa, :) ~= Qh(pb) & Qhm(pb, :) ~= Qh(pa), 2);      % nor may the two new rows mirror each other
            end
            sa = sa(v); sb = sb(v); pa = pa(v); pb = pb(v);
            nS = numel(sa);
            % ---- level changes allowed by the frequency bounds
            if levelMoves
                canLeave = cnt{k}(col) - 1 >= C.lo{k}(col);
                canEnter = (cnt{k} + 1 <= C.hi{k})';
                [ca, cl] = find(canLeave & canEnter & (1:Lk) ~= col & ok1);
                ca = ca(:);
                cl = cl(:);
            else                         % no level can give up a row, or none can take one
                ca = zeros(0, 1);
                cl = zeros(0, 1);
            end
            rowA = [sa; ca];
            rowB = [sb; zeros(numel(ca), 1)];
            posA = [pa; ca + (cl - 1) * S];
            posB = [pb; ones(numel(ca), 1)];
        end
        nCand = numel(rowA);
        if nCand == 0
            continue
        end
        allSwap = nS == nCand;
        isSwap = (1:nCand)' <= nS;
        alive = true(nCand, 1);
        nAlive = nCand;
        hA = [];                         % hash values of the rows that every move would make (filled at the first move)
        gN = cell(1, M);                 % first-order change of the objective when a row of QI is added
        while nAlive > 0
            % ---- the bound (or first-order value) of every move
            lb = [];
            if isfinite(obj)
                lb = obj;
                for m = act
                    if isempty(QI{m})
                        continue
                    end
                    if isempty(G{m})
                        if isempty(F{m}) || ~F{m}.grad
                            G{m} = dd_critgrad(It{m}, C.model(m), crit{m}, DR(m));
                        else
                            G{m} = dd_dgrad(It{m}, F{m}, fr{m});
                        end
                        if isempty(G{m})
                            lb = [];
                            break
                        end
                        gO{m} = inner(G{m}, Is{m});
                        gN{m} = [];
                    end
                    if isempty(gN{m})
                        gN{m} = inner(G{m}, QI{m});
                    end
                    if allSwap
                        d = gN{m}(posA) - gO{m}(rowA) + gN{m}(posB) - gO{m}(rowB);
                    else
                        d = gN{m}(posA) - gO{m}(rowA);
                        d(isSwap) = d(isSwap) + gN{m}(posB(isSwap)) - gO{m}(rowB(isSwap));
                    end
                    lb = lb + w(m) * d;
                end
                if isscalar(lb) && nCand > 1
                    lb = repmat(lb, nCand, 1);      % no model has terms with this column
                end
            end
            if isempty(lb)
                idx = find(alive);
                if lazy && ~isempty(idx)
                    good = movesOK(idx);
                    alive(idx(~good)) = false;
                    nAlive = nAlive - nnz(~good);
                    idx = idx(good);
                end
            elseif exact
                % only moves whose bound is below the objective can improve it;
                % they are taken in the order of their bounds (ties in their own order)
                if nAlive == nCand
                    idx = find(lb < thr);
                else
                    idx = find(alive & lb < thr);
                end
                if isempty(idx)
                    break
                end
                if lazy
                    good = movesOK(idx);
                    if ~all(good)
                        alive(idx(~good)) = false;      % these moves break a constraint, whatever else changes
                        nAlive = nAlive - nnz(~good);
                        idx = idx(good);
                        if isempty(idx)
                            break
                        end
                    end
                end
                [lb, ord] = sort(lb(idx));
                idx = idx(ord);
                n = numel(idx);
                if ~wide
                    n = min(n, nTop);
                elseif Rmax > 1 && ~o.FullCheck
                    n = min(n, 16 * nTop);
                end
                if n < numel(idx)
                    idx = idx(1:n);
                    lb = lb(1:n);
                end
            else
                idx = find(alive);
                [lb, ord] = sort(lb(idx));
                idx = idx(ord);
                if wide && o.FullCheck
                    n = numel(idx);
                else
                    n = min(numel(idx), nTop * (1 + 3 * wide));
                end
                if n < numel(idx)
                    idx = idx(1:n);
                    lb = lb(1:n);
                end
            end
            if ~isempty(lb) && numel(idx) > batch && nScreen < Rmax
                % many moves could still improve: rank them on a few prior draws
                fs = moveValues(idx, 1:nScreen);
                [~, ord] = sort(fs);
                idx = idx(ord);
                lb = [];
            end
            % ---- the objective of the moves on all prior draws
            fb = Inf;
            c1 = 0;
            nb = min(16, batch);
            while c1 < numel(idx)
                c0 = c1 + 1;
                c1 = min(numel(idx), c1 + nb);
                nb = min(4 * nb, batch);
                if isfinite(fb) && (isempty(lb) || lb(c0) >= fb)
                    break                % the remaining moves cannot be better, or one that improves was found
                end
                if c0 == 1 && c1 == numel(idx)
                    ii = idx;
                else
                    ii = idx(c0:c1);
                end
                f = moveValues(ii, []);
                [fc, ic] = min(f);
                if fc < fb && (fc < thr || (~isfinite(obj) && isfinite(fc)))
                    fb = fc;
                    ib = ii(ic);
                    fvBest = fv;
                    icBest = ic;
                end
            end
            if ~isfinite(fb)
                break
            end
            % ---- apply the best move
            s1 = rowA(ib);
            s2 = rowB(ib);
            p1 = posA(ib);
            if s2 > 0
                p2 = posB(ib);
                changed = [s1; s2];
                D([s1 s2], k) = D([s2 s1], k);
            else
                changed = s1;
                newLevel = floor((p1 - 1) / S) + 1;
                cnt{k}(D(s1, k)) = cnt{k}(D(s1, k)) - 1;
                cnt{k}(newLevel) = cnt{k}(newLevel) + 1;
                D(s1, k) = newLevel;
            end
            for m = act
                if isempty(QI{m})
                    continue
                end
                It{m} = It{m} + QI{m}(:, :, p1, :) - Is{m}(:, :, s1, :);
                Is{m}(:, :, s1, :) = QI{m}(:, :, p1, :);
                if s2 > 0
                    It{m} = It{m} + QI{m}(:, :, p2, :) - Is{m}(:, :, s2, :);
                    Is{m}(:, :, s2, :) = QI{m}(:, :, p2, :);
                end
                if isempty(F{m})
                    fm(m) = dd_crit(It{m}, C.model(m), crit{m}, DR(m));
                elseif reuse(m)
                    % the same matrix, from the same sums, as in moveValues
                    fm(m) = fvBest{m}(icBest);
                    fr{m} = fm(m);
                else
                    [fm(m), fr{m}] = dd_dfast(It{m}, F{m});
                end
                G{m} = [];
            end
            obj = sum(w(act) .* fm(act));
            thr = obj * (1 - o.Tol);
            hc = D(changed, :) * hw;
            h(changed) = hc;
            if nMir > 0
                hm(changed, :) = D(changed, :) * mw;
            end
            if useTab
                id(changed) = (D(changed, :) - 1) * tab.stride + 1;
            end
            improved = true;
            st.moves = st.moves + 1;
            % moves that touch a changed row are no longer valid
            if s2 > 0
                alive = alive & rowA ~= s1 & rowA ~= s2 & rowB ~= s1 & rowB ~= s2;
            else
                alive = alive & rowA ~= s1 & rowB ~= s1;
                alive(nS + 1:end) = false;
            end
            if C.unique
                % nor are moves that would now repeat one of the changed rows (or its mirror image)
                if isempty(hA)
                    if isempty(Qh)
                        columnHashes();
                    end
                    hA = [Qh(posA), Qhm(posA, :)];
                    hB = [Qh(posB), Qhm(posB, :)];
                end
                if s2 > 0
                    dupNow = any(hA == hc(1) | hA == hc(2), 2) | (isSwap & any(hB == hc(1) | hB == hc(2), 2));
                else
                    dupNow = any(hA == hc, 2) | (isSwap & any(hB == hc, 2));
                end
                alive = alive & ~dupNow;
            end
            nAlive = nnz(alive);
        end
    end
    st.passes = pass;
    if ~improved
        % nothing has changed since the totals were last added up from the rows
        if wide || quick
            break
        end
        wide = true;
        continue
    end
    % remove accumulated rounding from the running totals
    for m = act
        It{m} = sum(Is{m}, 3);
        if isempty(F{m})
            fm(m) = dd_crit(It{m}, C.model(m), crit{m}, DR(m));
        else
            [fm(m), fr{m}] = dd_dfast(It{m}, F{m});
        end
        G{m} = [];
    end
    obj = sum(w(act) .* fm(act));
    thr = obj * (1 - o.Tol);
    wide = false;
    if timed && posixtime(datetime('now')) > o.deadline
        st.timedOut = true;
        break
    end
end

    function columnHashes()
        % Hash values of every row with every level of the column (Qh, S-by-L) and of
        % their mirror images (Qhm, S*L-by-pairs), for the design as it was when the
        % column was entered: the value of the row, with the level exchanged.
        Qh = (h0 - col * hw(k)) + (1:Lk) * hw(k);
        Qhm = reshape(reshape(hm0 - col * mw(k, :), S, 1, nMir) + reshape((1:Lk)' * mw(k, :), 1, Lk, nMir), S * Lk, nMir);
    end

    function good = movesOK(c)
        % Which of the swaps c keep the constraints: both new rows are allowed, they
        % repeat no row of the design as it was when the column was entered, nor
        % the mirror image of one, and they are not mirror images of each other.
        % Most moves fail the first test, so the hash values are worked out for
        % the others only.
        good = Qok(posA(c)) & Qok(posB(c));
        if C.unique && any(good)
            ra = rowA(c);
            rb = rowB(c);
            if ~all(good)
                ra = ra(good);
                rb = rb(good);
            end
            dl = col(rb) - col(ra);              % the two rows exchange their levels
            ha = h0(ra) + dl * hw(k);
            hb = h0(rb) - dl * hw(k);
            if nMir == 0
                u = ~any([ha, hb] == reshape(h0, 1, 1, S), [2 3]);
            else
                ma = hm0(ra, :) + dl * mw(k, :);
                mb = hm0(rb, :) - dl * mw(k, :);
                u = ~any([ha, hb, ma, mb] == reshape(h0, 1, 1, S), [2 3]) & all(ma ~= hb & mb ~= ha, 2);
            end
            good(good) = u;
        end
    end

    function okv = variantsOK()
        % Which rows may take which level of the column (S-by-L): the task is
        % allowed, and it repeats no row of the design as it was when the column
        % was entered, nor the mirror image of one.
        if isempty(Qh)
            columnHashes();
        end
        okv = Qok;
        if C.unique
            okv = okv & ~isin(Qh, h0);
            if nMir > 0
                okv = okv & ~any(reshape(isin(Qhm, h0), S, Lk, nMir), 3);
            end
        end
    end

    function f = moveValues(ii, rsub)
        % objective after each of the moves ii (on the prior draws rsub; [] = all)
        f = zeros(numel(ii), 1);
        if allSwap
            nsw = numel(ii);
        else
            sw = isSwap(ii);
            nsw = nnz(sw);
        end
        for mm = act
            if isempty(QI{mm})
                f = f + w(mm) * fm(mm);
                continue
            end
            if isempty(rsub)
                In = It{mm} + QI{mm}(:, :, posA(ii), :) - Is{mm}(:, :, rowA(ii), :);
                if nsw == numel(ii)
                    In = In + QI{mm}(:, :, posB(ii), :) - Is{mm}(:, :, rowB(ii), :);
                elseif nsw > 0
                    In(:, :, sw, :) = In(:, :, sw, :) + QI{mm}(:, :, posB(ii(sw)), :) - Is{mm}(:, :, rowB(ii(sw)), :);
                end
            else
                rr = rsub(rsub <= DR(mm).R);
                In = It{mm}(:, :, 1, rr) + QI{mm}(:, :, posA(ii), rr) - Is{mm}(:, :, rowA(ii), rr);
                if nsw == numel(ii)
                    In = In + QI{mm}(:, :, posB(ii), rr) - Is{mm}(:, :, rowB(ii), rr);
                elseif nsw > 0
                    In(:, :, sw, :) = In(:, :, sw, :) + QI{mm}(:, :, posB(ii(sw)), rr) - Is{mm}(:, :, rowB(ii(sw)), rr);
                end
            end
            if isempty(F{mm})
                if isempty(rsub)
                    rr = 1:DR(mm).R;     % the general function is told which draws the matrices belong to
                end
                f = f + w(mm) * dd_crit(In, C.model(mm), crit{mm}, DR(mm), rr);
            else
                fv{mm} = dd_dfast(In, F{mm});
                f = f + w(mm) * fv{mm};
            end
        end
        st.evaluations = st.evaluations + numel(ii);
    end
end

% =============================================================================
function g = inner(G, I)
% sum of G .* I(:, :, i, :) for every i
[p, ~, n, R] = size(I);
if R == 1
    g = reshape(I, p * p, n)' * G(:);
else
    g = reshape(sum(pagemtimes(reshape(G, 1, p * p, R), reshape(I, p * p, n, R)), 3), n, 1);
end
end

function tf = isin(a, b)
% ismember(a, b) for numeric arrays, without its overhead where both are small
if numel(a) * numel(b) <= 2e5
    tf = reshape(any(a(:) == b(:).', 2), size(a));
else
    tf = ismember(a, b);
end
end

function [Q, cache] = columnInfo(C, D, DR, act, k, cache, keepCache, tab, hasCol)
% Every row with every level of column k: whether the task is allowed (ok, S-by-L)
% and its information (I{m}, P-by-P-by-S*L-by-R; row s with level l is page
% s + (l-1)*S). Only rows that differ from the cached ones are computed, or read
% from the table of all tasks (tab).
S = size(D, 1);
Lk = C.L(k);
Q = cache{k};
cache{k} = [];
if isempty(Q)
    Q = struct('D', nan(size(D)), 'ok', false(S, Lk), 'I', {cell(1, C.M)});
end
differs = Q.D ~= D;
differs(:, k) = false;
s = find(any(differs, 2));
if ~isempty(s)
    n = numel(s);
    if n == S
        Ds = repmat(D, Lk, 1);
        page = (1:S * Lk)';
    else
        Ds = repmat(D(s, :), Lk, 1);
        page = reshape(s + ((1:Lk) - 1) * S, [], 1);
    end
    Ds(:, k) = repelem((1:Lk)', n);
    if isempty(tab)
        Q.ok(page) = dd_rowok(C, Ds);
    else
        ids = (Ds - 1) * tab.stride + 1;
        Q.ok(page) = tab.ok(ids);
    end
    for m = act
        if ~hasCol(m, k)
            continue
        end
        if isempty(tab)
            Inew = dd_rowinfo(C.model(m), dd_X(C.model(m), Ds), DR(m));
        else
            Inew = tab.I{m}(:, :, ids, :);
        end
        if n == S
            Q.I{m} = Inew;
        else
            Q.I{m}(:, :, page, :) = Inew;
        end
    end
    Q.D(s, :) = D(s, :);
end
if keepCache
    cache{k} = Q;
end
end
