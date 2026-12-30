function [lo, hi, names] = dd_regrange(C, Mm)
%DD_REGRANGE Range of the regressor of every coefficient. Internal.
%   Lowest and highest value of the regressor of every coefficient over all
%   alternatives and levels (0 in an alternative without the coefficient), and
%   the name of the coefficient together with the attributes it multiplies.
lo = zeros(Mm.P, 1);
hi = zeros(Mm.P, 1);
names = Mm.parBase(:)';
for p = 1:Mm.P
    vals = [];
    for j = 1:Mm.J
        tt = find(Mm.tPar == p & Mm.tAlt == j);
        if isempty(tt)
            vals(end + 1, 1) = 0; %#ok<AGROW>
        end
        for t = tt
            v = Mm.tConst(t);
            for f = 1:Mm.tNF(t)
                v = v(:) * reshape(Mm.tTab{t, f}, 1, []);
                names{p} = [names{p} ' ' C.colAttr{Mm.tCol(t, f)}];
            end
            vals = [vals; v(:)]; %#ok<AGROW>
        end
    end
    lo(p) = min(vals);
    hi(p) = max(vals);
end
end
