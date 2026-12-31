function pl = dd_xplan(Mm)
%DD_XPLAN Terms of a model that dd_X can fill in at once. Internal.
%   Most regressors are one coefficient times one attribute, and the only term
%   of their place in the J-by-P matrix of a task. For these the values at
%   every level are worked out here once, and dd_X reads them for all tasks in
%   one statement. Terms with two or three attributes, and terms that share a
%   place with another term, are added one by one as before (pl.rest).
%
%     n1, cell1, col1, tab   terms with one attribute: place in the matrix,
%                            design column, value at every level (one row each)
%     cellC, valC            constants: place and value
%     rest                   the other terms

J = Mm.J;
place = Mm.tAlt(:) + (Mm.tPar(:) - 1) * J;
nf = Mm.tNF(:);
alone = accumarray(place, 1, [J * Mm.P, 1]);
alone = alone(place) == 1;
one = find(alone & nf == 1);
con = find(alone & nf == 0);
nLev = zeros(numel(one), 1);
for q = 1:numel(one)
    nLev(q) = numel(Mm.tTab{one(q), 1});
end
tab = zeros(numel(one), max([nLev; 1]));
for q = 1:numel(one)
    % 0 + value, as dd_X adds every term to a matrix of zeros
    tab(q, 1:nLev(q)) = 0 + Mm.tConst(one(q)) .* reshape(Mm.tTab{one(q), 1}, 1, []);
end
pl = struct('n1', numel(one), 'cell1', place(one), 'col1', reshape(Mm.tCol(one, 1), 1, []), 'tab', tab, ...
    'cellC', place(con), 'valC', 0 + reshape(Mm.tConst(con), [], 1), 'rest', reshape(find(~alone | nf > 1), 1, []));
end
