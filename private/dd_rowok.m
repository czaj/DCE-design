function [ok, why] = dd_rowok(C, Dr)
%DD_ROWOK Row-level feasibility of choice tasks. Internal.
%   Dr is n-by-K (level indices). ok is n-by-1. why (optional) is n-by-1 with
%   the first violated rule: 0 none, 1 reject expression, 2 require expression,
%   3 dominated alternative, 4 identical alternatives, 5 maxProb.
%   The comparisons of the dominance rules are read from tables with one entry
%   per pair of levels (dd_domtab, made by dd_compile), or made for every task
%   where an attribute has too many levels for a table.

n = size(Dr, 1);
ok = true(n, 1);
wantWhy = nargout > 1;
if wantWhy
    why = zeros(n, 1);
end
for q = 1:numel(C.rejectFun)
    r = logical(C.rejectFun{q}(Dr, C.LV));
    if wantWhy, why(ok & r) = 1; end
    ok = ok & ~r;
end
for q = 1:numel(C.requireFun)
    r = logical(C.requireFun{q}(Dr, C.LV));
    if wantWhy, why(ok & ~r) = 2; end
    ok = ok & r;
end
if ~isempty(C.dom)
    Dr1 = [Dr ones(n, 1)];              % the last column stands for a fixed level
end
for i = 1:numel(C.dom)
    % The comparisons of every pair of levels are in the tables of dd_domtab:
    % partial utilities ua - ub against the tolerance 1e-12, and va == vb.
    d = C.dom(i);
    if d.direct
        % no tables for this pair of alternatives (too many pairs of levels, see dd_domtab):
        % the same differences and the same tolerance, worked out for the tasks at hand
        nq = numel(d.ka);
        eq = false(n, nq);
        dl = zeros(n, nq);
        for q = 1:nq
            ua = d.ua{q}(:);
            ub = d.ub{q}(:);
            va = d.va(q);
            vb = d.vb(q);
            if d.ka(q) > 0
                ua = ua(Dr(:, d.ka(q)));
                va = C.LV{d.ka(q)}(Dr(:, d.ka(q)));
            end
            if d.kb(q) > 0
                ub = ub(Dr(:, d.kb(q)));
                vb = C.LV{d.kb(q)}(Dr(:, d.kb(q)));
            end
            dl(:, q) = ua - ub;
            eq(:, q) = va(:) == vb(:);
        end
        dc = dl(:, d.comp);
        ident = all(eq, 2);
        unknown = any(~eq(:, ~d.comp), 2);
        aDom = all(dc >= -1e-12, 2) & any(dc > 1e-12, 2) & ~unknown;
        bDom = all(dc <= 1e-12, 2) & any(dc < -1e-12, 2) & ~unknown;
    else
        idx = Dr1(:, d.ca) + (Dr1(:, d.cb) - 1) .* d.La + d.off;
        eq = reshape(d.tEQ(idx), n, d.nq);
        ident = all(eq, 2);
        ic = idx(:, d.comp);
        aDom = all(reshape(d.tGE(ic), n, d.nc), 2) & any(reshape(d.tGT(ic), n, d.nc), 2);
        bDom = all(reshape(d.tLE(ic), n, d.nc), 2) & any(reshape(d.tLT(ic), n, d.nc), 2);
        if d.nc < d.nq
            unknown = any(~eq(:, ~d.comp), 2);
            aDom = aDom & ~unknown;
            bDom = bDom & ~unknown;
        end
    end
    if wantWhy
        why(ok & (aDom | bDom)) = 3;
        why(ok & ident & ~(aDom | bDom)) = 4;
    end
    ok = ok & ~(aDom | bDom | ident);
end
if ~isempty(C.maxProb) && any(ok)
    Mm = C.model(1);
    X = dd_X(Mm, Dr(ok, :));
    V = pagemtimes(X, dd_beta0(Mm));
    V = V - max(V, [], 1);
    p = exp(V);
    p = p ./ sum(p, 1);
    big = reshape(max(p, [], 1), [], 1) > C.maxProb;
    idx = find(ok);
    if wantWhy, why(idx(big)) = 5; end
    ok(idx(big)) = false;
end
end
