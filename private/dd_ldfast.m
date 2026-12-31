function ld = dd_ldfast(A, E)
%DD_LDFAST Log-determinants of symmetric matrices stored as columns. Internal.
%   A is p*p-by-N (every column one matrix), E the positions from dd_fastplan.
%   ld is 1-by-N and equals dd_logdet(reshape(A, p, p, N), xs)' bit for bit:
%   the same LDL' elimination with the same test of the pivots, but only the
%   lower triangle is updated (dd_logdet never reads the upper one) and the
%   positions are computed once for a search, not at every call.

p = E.p;
dg = A(E.dj, :);
tol = 1e-12 * max(max(abs(dg), [], 1), 0);
if ~isempty(E.s2)
    s2 = E.s2;
    tol = max(min(tol, 1e-12 * max(max(abs(dg) ./ s2, [], 1), 0) .* s2), 1e-25 * s2);
    d = dg(1, :);
    bad = ~(d > tol(1, :));
    d(bad) = 1;
    ld = log(d);
    for j = 1:p - 1
        t = E.t{j};
        A(t, :) = A(t, :) - (A(E.a{j}, :) .* A(E.b{j}, :)) ./ d;
        d = A(E.dj(j + 1), :);
        bad = bad | ~(d > tol(j + 1, :));
        d(bad) = 1;
        ld = ld + log(d);
    end
else
    d = dg(1, :);
    bad = ~(d > tol);
    d(bad) = 1;
    ld = log(d);
    for j = 1:p - 1
        t = E.t{j};
        A(t, :) = A(t, :) - (A(E.a{j}, :) .* A(E.b{j}, :)) ./ d;
        d = A(E.dj(j + 1), :);
        bad = bad | ~(d > tol);
        d(bad) = 1;
        ld = ld + log(d);
    end
end
ld(bad) = -Inf;
end
