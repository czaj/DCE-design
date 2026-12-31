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

S = C.S;
K = C.K;
M = C.M;
w = C.w;
crit = {C.model.crit};         % every model has its own criterion
act = find(w > 0)';
Is = cell(1, M);
It = cell(1, M);
fm = zeros(M, 1);
G = cell(1, M);
exact = true;
Rmax = 1;
nCells = 0;
for m = act
    Is{m} = dd_rowinfo(C.model(m), dd_X(C.model(m), D), DR(m));
    It{m} = sum(Is{m}, 3);
    fm(m) = dd_crit(It{m}, C.model(m), crit{m}, DR(m));
    Rmax = max(Rmax, DR(m).R);
    exact = exact && isempty(C.model(m).lap) && ~any(strcmp(C.model(m).stat, {'median', 'midmean'}));
    nCells = nCells + size(Is{m}, 1)^2 * S * sum(C.L) * DR(m).R;
end
keepCache = nCells <= 6e7;                % at most about 0.5 GB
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
mw = {};
if C.unique && C.mirror
    for i = 1:numel(C.mirrorPairs)
        pm = 1:K;
        pm([C.mirrorPairs(i).ka C.mirrorPairs(i).kb]) = [C.mirrorPairs(i).kb C.mirrorPairs(i).ka];
        mw{i} = hw(pm); %#ok<AGROW>
    end
end
st = struct('passes', 0, 'evaluations', 0, 'moves', 0, 'timedOut', false);
[P1, P2] = find(triu(true(S), 1));       % pairs of rows
batch = max(8, floor(4000 / Rmax));      % most moves evaluated at a time
nScreen = min(Rmax, o.ScreenDraws);
wide = false;

for pass = 1:o.MaxPasses
    improved = false;
    for k = randperm(rs, K)
        Lk = C.L(k);
        if Lk < 2
            continue
        end
        [Q, cache] = columnInfo(C, D, DR, act, k, cache, mw, keepCache);
        col = D(:, k);
        ok1 = Q.ok;
        if C.unique
            ok1 = ok1 & ~reshape(ismember(Q.h(:), h), S, Lk);
            for i = 1:numel(mw)
                ok1 = ok1 & ~reshape(ismember(Q.hm{i}(:), h), S, Lk);
            end
        end
        % ---- swap moves
        v = col(P1) ~= col(P2);
        sa = P1(v);
        sb = P2(v);
        pa = sa + (col(sb) - 1) * S;
        pb = sb + (col(sa) - 1) * S;
        v = ok1(pa) & ok1(pb);
        for i = 1:numel(mw)
            v = v & Q.hm{i}(pa) ~= Q.h(pb) & Q.hm{i}(pb) ~= Q.h(pa);
        end
        sa = sa(v); sb = sb(v); pa = pa(v); pb = pb(v);
        nS = numel(sa);
        % ---- level changes allowed by the frequency bounds
        canLeave = cnt{k}(col) - 1 >= C.lo{k}(col);
        canEnter = (cnt{k} + 1 <= C.hi{k})';
        [ca, cl] = find(canLeave & canEnter & (1:Lk) ~= col & ok1);
        ca = ca(:);
        cl = cl(:);
        rowA = [sa; ca];
        rowB = [sb; zeros(numel(ca), 1)];
        posA = [pa; ca + (cl - 1) * S];
        posB = [pb; ones(numel(ca), 1)];
        nCand = numel(rowA);
        if nCand == 0
            continue
        end
        isSwap = (1:nCand)' <= nS;
        alive = true(nCand, 1);
        while true
            % ---- the bound (or first-order value) of every move
            idx = find(alive);
            if isempty(idx)
                break
            end
            lb = [];
            if isfinite(obj)
                lb = repmat(obj, numel(idx), 1);
                iS = isSwap(idx);
                for m = act
                    if isempty(Q.I{m})
                        continue
                    end
                    if isempty(G{m})
                        G{m} = dd_critgrad(It{m}, C.model(m), crit{m}, DR(m));
                    end
                    if isempty(G{m})
                        lb = [];
                        break
                    end
                    gN = inner(G{m}, Q.I{m});
                    gO = inner(G{m}, Is{m});
                    d = gN(posA(idx)) - gO(rowA(idx));
                    d(iS) = d(iS) + gN(posB(idx(iS))) - gO(rowB(idx(iS)));
                    lb = lb + w(m) * d;
                end
            end
            if ~isempty(lb)
                [lb, ord] = sort(lb);
                idx = idx(ord);
                if exact
                    n = find(lb < obj * (1 - o.Tol), 1, 'last');
                    if ~wide
                        n = min(n, nTop);
                    elseif Rmax > 1 && ~o.FullCheck
                        n = min(n, 16 * nTop);
                    end
                elseif wide && o.FullCheck
                    n = numel(idx);
                else
                    n = min(numel(idx), nTop * (1 + 3 * wide));
                end
                if isempty(n)
                    break
                end
                idx = idx(1:n);
                lb = lb(1:n);
                if numel(idx) > batch && nScreen < Rmax
                    % many moves could still improve: rank them on a few prior draws
                    fs = moveValues(idx, 1:nScreen);
                    [~, ord] = sort(fs);
                    idx = idx(ord);
                    lb = [];
                end
            end
            % ---- the objective of the moves on all prior draws
            fb = Inf;
            c1 = 0;
            nb = min(16, batch);
            while c1 < numel(idx)
                c0 = c1 + 1;
                c1 = min(numel(idx), c1 + nb);
                nb = min(4 * nb, batch);
                ii = idx(c0:c1);
                if isfinite(fb) && (isempty(lb) || lb(c0) >= fb)
                    break                % the remaining moves cannot be better, or one that improves was found
                end
                f = moveValues(ii, []);
                [fc, ic] = min(f);
                if fc < fb && (fc < obj * (1 - o.Tol) || (~isfinite(obj) && isfinite(fc)))
                    fb = fc;
                    ib = ii(ic);
                end
            end
            if ~isfinite(fb)
                break
            end
            % ---- apply the best move
            s1 = rowA(ib);
            s2 = rowB(ib);
            changed = s1;
            newLevel = floor((posA(ib) - 1) / S) + 1;
            if s2 > 0
                changed = [s1; s2];
                D([s1 s2], k) = D([s2 s1], k);
            else
                cnt{k}(D(s1, k)) = cnt{k}(D(s1, k)) - 1;
                cnt{k}(newLevel) = cnt{k}(newLevel) + 1;
                D(s1, k) = newLevel;
            end
            for m = act
                if isempty(Q.I{m})
                    continue
                end
                It{m} = It{m} + Q.I{m}(:, :, posA(ib), :) - Is{m}(:, :, s1, :);
                Is{m}(:, :, s1, :) = Q.I{m}(:, :, posA(ib), :);
                if s2 > 0
                    It{m} = It{m} + Q.I{m}(:, :, posB(ib), :) - Is{m}(:, :, s2, :);
                    Is{m}(:, :, s2, :) = Q.I{m}(:, :, posB(ib), :);
                end
                fm(m) = dd_crit(It{m}, C.model(m), crit{m}, DR(m));
                G{m} = [];
            end
            obj = sum(w(act) .* fm(act));
            h(changed) = D(changed, :) * hw;
            improved = true;
            st.moves = st.moves + 1;
            % moves that touch a changed row are no longer valid
            alive = alive & rowA ~= s1 & rowA ~= s2 & rowB ~= s1 & (rowB ~= s2 | s2 == 0);
            if s2 == 0
                alive(nS + 1:end) = false;
            end
            if C.unique
                hc = h(changed);
                dupNow = ismember(Q.h(posA), hc) | (isSwap & ismember(Q.h(posB), hc));
                for i = 1:numel(mw)
                    dupNow = dupNow | ismember(Q.hm{i}(posA), hc) | (isSwap & ismember(Q.hm{i}(posB), hc));
                end
                alive = alive & ~dupNow;
            end
        end
    end
    st.passes = pass;
    % remove accumulated rounding from the running totals
    for m = act
        It{m} = sum(Is{m}, 3);
        fm(m) = dd_crit(It{m}, C.model(m), crit{m}, DR(m));
        G{m} = [];
    end
    obj = sum(w(act) .* fm(act));
    if ~improved
        if wide || quick
            break
        end
        wide = true;
        continue
    end
    wide = false;
    if posixtime(datetime('now')) > o.deadline
        st.timedOut = true;
        break
    end
end

    function f = moveValues(ii, rsub)
        % objective after each of the moves ii (on the prior draws rsub; [] = all)
        f = zeros(numel(ii), 1);
        sw = isSwap(ii);
        for mm = act
            Mm = C.model(mm);
            if isempty(Q.I{mm})
                f = f + w(mm) * fm(mm);
                continue
            end
            if isempty(rsub)
                rr = 1:DR(mm).R;
            else
                rr = rsub(rsub <= DR(mm).R);
            end
            In = It{mm}(:, :, 1, rr) + Q.I{mm}(:, :, posA(ii), rr) - Is{mm}(:, :, rowA(ii), rr);
            if any(sw)
                In(:, :, sw, :) = In(:, :, sw, :) + Q.I{mm}(:, :, posB(ii(sw)), rr) - Is{mm}(:, :, rowB(ii(sw)), rr);
            end
            f = f + w(mm) * dd_crit(In, Mm, crit{mm}, DR(mm), rr);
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

function [Q, cache] = columnInfo(C, D, DR, act, k, cache, mw, keepCache)
% Every row with every level of column k: whether the task is allowed (ok, S-by-L),
% its hash values (h, hm) and information (I{m}, P-by-P-by-S*L-by-R; row s with
% level l is page s + (l-1)*S). Only rows that differ from the cached ones are computed.
S = size(D, 1);
Lk = C.L(k);
Q = cache{k};
cache{k} = [];
if isempty(Q)
    Q = struct('D', nan(size(D)), 'ok', false(S, Lk), 'h', zeros(S, Lk), 'hm', {cell(1, numel(mw))}, 'I', {cell(1, C.M)});
    for i = 1:numel(mw)
        Q.hm{i} = zeros(S, Lk);
    end
end
other = [1:k - 1, k + 1:C.K];
s = find(any(Q.D(:, other) ~= D(:, other), 2));
if ~isempty(s)
    n = numel(s);
    Ds = repmat(D(s, :), Lk, 1);
    Ds(:, k) = repelem((1:Lk)', n);
    Q.ok(s, :) = reshape(dd_rowok(C, Ds), n, Lk);
    Q.h(s, :) = reshape(Ds * C.hashW, n, Lk);
    for i = 1:numel(mw)
        Q.hm{i}(s, :) = reshape(Ds * mw{i}, n, Lk);
    end
    page = reshape(s + ((1:Lk) - 1) * S, [], 1);
    for m = act
        Mm = C.model(m);
        if isempty(Mm.colTerms{k})
            continue
        end
        Inew = dd_rowinfo(Mm, dd_X(Mm, Ds), DR(m));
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
