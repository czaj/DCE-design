function dom = dd_domtab(dom, C)
%DD_DOMTAB Lookup tables for the dominance rules. Internal.
%   dom is C.dom from compileDominance (dd_compile). For every pair of
%   alternatives and every attribute q that they are compared on, the
%   difference of the partial utilities and the equality of the levels are
%   worked out once for every combination of the two levels. dd_rowok then
%   reads them instead of computing them for every task:
%
%     ca, cb   column of the level of each attribute in [Dr ones]: the design
%              column, or the last one (all ones) where the level is fixed
%     La, off  position of a combination in the tables:
%              off(q) + levelA + (levelB - 1) * La(q)
%     tEQ      the two levels are the same value
%     tGE, tGT, tLE, tLT   utility of the first against the second, with the
%              tolerance of dd_rowok
%     nq, nc   number of attributes, and of those with a ranking (comp)
%     direct   true: no tables for this pair of alternatives; dd_rowok
%              compares the levels of every task itself
%
%   The tables have one entry for every pair of levels of an attribute (five
%   logical values, and 8 bytes while they are made), so two alternatives with
%   10,000 levels of one attribute would need more than a gigabyte. All tables
%   together are therefore kept to two million pairs of levels (10 MB); a pair
%   of alternatives that does not fit any more is marked direct. The answers
%   of dd_rowok are the same either way (the same differences against the
%   same tolerance), only slower for the pairs without tables.

tol = 1e-12;
remaining = 2e6;                        % pairs of levels that the tables may still take
for i = 1:numel(dom)
    d = dom(i);
    nq = numel(d.ka);
    pairs = sum(cellfun(@numel, d.ua) .* cellfun(@numel, d.ub));
    dom(i).direct = pairs > remaining;
    if dom(i).direct
        continue
    end
    remaining = remaining - pairs;
    ca = d.ka;
    cb = d.kb;
    La = ones(1, nq);
    off = zeros(1, nq);
    tEQ = false(1, 0);
    tGE = false(1, 0);
    tGT = false(1, 0);
    tLE = false(1, 0);
    tLT = false(1, 0);
    for q = 1:nq
        if d.ka(q) > 0
            ua = d.ua{q}(:);
            va = C.LV{d.ka(q)}(:);
        else
            ua = d.ua{q};
            va = d.va(q);
            ca(q) = C.K + 1;
        end
        if d.kb(q) > 0
            ub = d.ub{q}(:);
            vb = C.LV{d.kb(q)}(:);
        else
            ub = d.ub{q};
            vb = d.vb(q);
            cb(q) = C.K + 1;
        end
        dl = ua - ub';
        La(q) = numel(ua);
        off(q) = numel(tEQ);
        tEQ = [tEQ, reshape(va == vb', 1, [])]; %#ok<AGROW>
        tGE = [tGE, reshape(dl >= -tol, 1, [])]; %#ok<AGROW>
        tGT = [tGT, reshape(dl > tol, 1, [])]; %#ok<AGROW>
        tLE = [tLE, reshape(dl <= tol, 1, [])]; %#ok<AGROW>
        tLT = [tLT, reshape(dl < -tol, 1, [])]; %#ok<AGROW>
    end
    dom(i).ca = ca;
    dom(i).cb = cb;
    dom(i).La = La;
    dom(i).off = off;
    dom(i).tEQ = tEQ;
    dom(i).tGE = tGE;
    dom(i).tGT = tGT;
    dom(i).tLE = tLE;
    dom(i).tLT = tLT;
    dom(i).nq = nq;
    dom(i).nc = nnz(d.comp);
end
end
