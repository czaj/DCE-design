function lin = dd_lincols(C)
%DD_LINCOLS Design columns that enter model 1 linearly and have at least three levels. Internal.
%   Blocking asks for the lowest and highest level of these columns (cost,
%   time) in every block.

Mm = C.model(1);
lin = false(1, C.K);
for t = 1:Mm.T
    for f = 1:Mm.tNF(t)
        k = Mm.tCol(t, f);
        if isequal(Mm.tTab{t, f}, C.LV{k}) && C.L(k) >= 3
            lin(k) = true;
        end
    end
end
end
