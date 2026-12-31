function [D, obj, st] = dd_rowexchange(C, D, DR, o, rs, cand)
%DD_ROWEXCHANGE Improve a design by replacing whole choice tasks. Internal.
%   For every row in random order, each candidate task (dd_candidates) that
%   keeps the level frequencies within their bounds and does not repeat
%   another row is tried in its place; the best replacement is made if it
%   lowers the objective. This is a modified Fedorov exchange. Unlike a swap
%   within a column it changes several attributes of a task at once, which
%   matters when constraints tie attributes together, and it changes the
%   level frequencies, so it only has room to work where they are not fixed.
%   Passes repeat until one makes no replacement (at most o.MaxPasses).
%
%   As in dd_localsearch, the gradient of the objective bounds what every
%   candidate can achieve, and only candidates that could improve the design
%   are evaluated (for a median over prior draws and the Laplace surrogate the
%   gradient ranks them, and the best 16*o.ScreenTop are evaluated). With many
%   prior draws those are first ranked on the draws stored in cand, and the
%   best are evaluated on all draws.
%
%   The D-error and its gradient are computed by dd_dfast and dd_dgrad where
%   C.fast (dd_fastplan) has their constants: the same numbers as dd_crit and
%   dd_critgrad, which are used for everything else.

S = C.S;
K = C.K;
M = C.M;
w = C.w;
crit = {C.model.crit};         % every model has its own criterion
act = find(w > 0)';
if ~isfield(C, 'fast')
    C = dd_fastplan(C, DR);
end
F = C.fast.crit;                         % per model: constants of the quick D-error (dd_dfast, dd_dgrad), or empty
X = cell(1, M);
Is = cell(1, M);
It = cell(1, M);
fm = zeros(M, 1);
for m = act
    X{m} = dd_X(C.model(m), D);
    Is{m} = dd_rowinfo(C.model(m), X{m}, DR(m));
    It{m} = sum(Is{m}, 3);
    fm(m) = critOf(It{m}, m);
end
obj = sum(w(act) .* fm(act));
cnt = cell(1, K);
for k = 1:K
    cnt{k} = accumarray(D(:, k), 1, [C.L(k) 1]);
end
hw = C.hashW;
h = D * hw;
nMir = 0;                               % hash values of the mirror images of the candidates
if C.unique && C.mirror
    nMir = size(C.mirrorW, 2);
end
candM = cell(1, nMir);
for i = 1:nMir
    candM{i} = cand.D * C.mirrorW(:, i);
end
st = struct('passes', 0, 'evaluations', 0, 'moves', 0, 'timedOut', false);
nCand = size(cand.D, 1);
screen = ~all(cand.full(act));
nTop = 2 * o.ScreenTop;
exact = true;
for m = act
    exact = exact && isempty(C.model(m).lap) && ~any(strcmp(C.model(m).stat, {'median', 'midmean'}));
end
gC = [];                 % first-order change of the objective: adding each candidate,
gO = zeros(S, 1);        % and taking away each row

for pass = 1:o.MaxPasses
    improved = false;
    for s = randperm(rs, S)
        % candidates that keep every column within its frequency bounds
        ok = true(nCand, 1);
        for k = 1:K
            cur = D(s, k);
            ck = cand.D(:, k);
            ok = ok & (ck == cur | (cnt{k}(ck) + 1 <= C.hi{k}(ck) & cnt{k}(cur) - 1 >= C.lo{k}(cur)));
        end
        ok = ok & cand.hash ~= h(s);
        if C.unique
            hOther = h;
            hOther(s) = NaN;
            ok = ok & ~dd_iskey(cand.hash, hOther);
            for i = 1:nMir
                ok = ok & ~dd_iskey(candM{i}, hOther);
            end
        end
        if isempty(gC) && isfinite(obj)
            [gC, gO] = gradients();
        end
        if ~isempty(gC)
            d = gC - gO(s);
            if exact && ~screen
                ok = ok & d < -obj * o.Tol;
            elseif nnz(ok) > 16 * o.ScreenTop
                d(~ok) = Inf;
                [~, od] = mink(d, 16 * o.ScreenTop);
                ok = false(nCand, 1);
                ok(od) = true;
            end
        end
        idx = find(ok);
        if isempty(idx)
            continue
        end
        if screen && numel(idx) > nTop
            fs = zeros(numel(idx), 1);
            for m = act
                rsub = cand.rsub{m};
                fs = fs + w(m) * critOf(It{m}(:, :, 1, rsub) - Is{m}(:, :, s, rsub) + cand.I{m}(:, :, idx, :), m, rsub);
            end
            st.evaluations = st.evaluations + numel(idx);
            [~, os] = sort(fs);
            idx = idx(os(1:nTop));
        end
        % the replacements on all prior draws; where the bound is exact, the most
        % promising first, until none of the others can be better
        lb = [];
        if ~isempty(gC) && exact && ~screen
            [lb, od] = sort(obj + gC(idx) - gO(s));
            idx = idx(od);
        end
        fb = Inf;
        c1 = 0;
        nb = 16;
        while c1 < numel(idx)
            c0 = c1 + 1;
            if ~isempty(lb)
                if lb(c0) >= fb
                    break
                end
                c1 = min(numel(idx), c1 + nb);
                nb = 4 * nb;
            else
                c1 = numel(idx);
            end
            ii = idx(c0:c1);
            f = zeros(numel(ii), 1);
            Ii = cell(1, M);
            for m = act
                if cand.full(m)
                    Ii{m} = cand.I{m}(:, :, ii, :);
                else
                    Ii{m} = dd_rowinfo(C.model(m), cand.X{m}(:, :, ii), DR(m));
                end
                f = f + w(m) * critOf(It{m} - Is{m}(:, :, s, :) + Ii{m}, m);
            end
            st.evaluations = st.evaluations + numel(ii);
            [fi, ii1] = min(f);
            if fi < fb
                fb = fi;
                ib = ii1;
                c = ii(ii1);
                In = Ii;
            end
        end
        if fb < obj * (1 - o.Tol) || (~isfinite(obj) && isfinite(fb))
            for k = 1:K
                cnt{k}(D(s, k)) = cnt{k}(D(s, k)) - 1;
                cnt{k}(cand.D(c, k)) = cnt{k}(cand.D(c, k)) + 1;
            end
            D(s, :) = cand.D(c, :);
            h(s) = cand.hash(c);
            for m = act
                It{m} = It{m} - Is{m}(:, :, s, :) + In{m}(:, :, ib, :);
                Is{m}(:, :, s, :) = In{m}(:, :, ib, :);
                X{m}(:, :, s) = cand.X{m}(:, :, c);
                fm(m) = critOf(It{m}, m);
            end
            obj = sum(w(act) .* fm(act));
            improved = true;
            st.moves = st.moves + 1;
            gC = [];
        end
    end
    st.passes = pass;
    for m = act
        It{m} = sum(Is{m}, 3);
        fm(m) = critOf(It{m}, m);
    end
    gC = [];
    obj = sum(w(act) .* fm(act));
    if ~improved
        break
    end
    if o.deadline < Inf && posixtime(datetime('now')) > o.deadline
        st.timedOut = true;
        break
    end
end

    function [a, b] = gradients()
        a = zeros(nCand, 1);
        b = zeros(S, 1);
        for mm = act
            if isempty(F{mm}) || ~F{mm}.grad
                Gm = dd_critgrad(It{mm}, C.model(mm), crit{mm}, DR(mm));
            else
                Gm = dd_dgrad(It{mm}, F{mm});
            end
            if isempty(Gm)
                a = [];
                return
            end
            p = size(Gm, 1);
            R = size(Gm, 3);
            b = b + w(mm) * reshape(sum(pagemtimes(reshape(Gm, 1, p * p, R), reshape(Is{mm}, p * p, S, R)), 3), S, 1);
            rr = cand.rsub{mm};
            Rc = numel(rr);
            a = a + w(mm) * R / Rc * reshape(sum(pagemtimes(reshape(Gm(:, :, rr), 1, p * p, Rc), reshape(cand.I{mm}, p * p, nCand, Rc)), 3), nCand, 1);
        end
    end

    function f = critOf(A, mm, rsub)
        % criterion of model mm for the information matrices A (on the prior draws rsub; all without rsub)
        if isempty(F{mm})
            if nargin < 3
                f = dd_crit(A, C.model(mm), crit{mm}, DR(mm));
            else
                f = dd_crit(A, C.model(mm), crit{mm}, DR(mm), rsub);
            end
        else
            f = dd_dfast(A, F{mm});
        end
    end
end
