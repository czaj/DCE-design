function X = dd_X(Mm, Dr, tl)
%DD_X Coded utility regressors of design rows. Internal.
%   X = DD_X(Mm, Dr) returns J-by-P-by-n: for each of the n rows of Dr (level
%   indices, n-by-K), the regressor of every coefficient in every alternative.
%   X = DD_X(Mm, Dr, tl) sums only the terms listed in tl.
%
%   The terms that are alone in their place and have one attribute (or none)
%   are read for all rows at once from the values that dd_xplan prepared; the
%   others are added one by one. Both give the same numbers.

n = size(Dr, 1);
if nargin < 3
    if isfield(Mm, 'xplan') && ~isempty(Mm.xplan)
        pl = Mm.xplan;
        X = zeros(Mm.J * Mm.P, n);
        if pl.n1 > 0
            X(pl.cell1, :) = reshape(pl.tab((1:pl.n1) + (Dr(:, pl.col1) - 1) * pl.n1), n, pl.n1).';
        end
        if ~isempty(pl.cellC)
            X(pl.cellC, :) = repmat(pl.valC, 1, n);
        end
        X = reshape(X, Mm.J, Mm.P, n);
        tl = pl.rest;
    else
        X = zeros(Mm.J, Mm.P, n);
        tl = 1:Mm.T;
    end
else
    X = zeros(Mm.J, Mm.P, n);
end
for t = tl
    v = Mm.tConst(t);
    for f = 1:Mm.tNF(t)
        tab = Mm.tTab{t, f};
        v = v .* tab(Dr(:, Mm.tCol(t, f)));
    end
    j = Mm.tAlt(t);
    p = Mm.tPar(t);
    X(j, p, :) = X(j, p, :) + reshape(v, 1, 1, []);
end
end
