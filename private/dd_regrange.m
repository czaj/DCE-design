function [lo, hi, names] = dd_regrange(C, Mm, own)
%DD_REGRANGE Range of the regressor of every coefficient. Internal.
%   Outer bounds of the regressor of every coefficient over all
%   alternatives and levels (0 in an alternative without the coefficient), and
%   the name of the coefficient together with the attributes it multiplies.
%   With own = true an alternative without the coefficient does not count,
%   unless it has fixed levels of all the attributes that the coefficient
%   multiplies (a status quo, whose regressor is 0).
if nargin < 3
    own = false;
end
lo = zeros(Mm.P, 1);
hi = zeros(Mm.P, 1);
names = Mm.parBase(:)';
for p = 1:Mm.P
    vals = [];
    attrs = C.colAttr(nonzeros(unique(Mm.tCol(Mm.tPar == p, :))));
    for j = 1:Mm.J
        tt = find(Mm.tPar == p & Mm.tAlt == j);
        if own && isempty(tt)
            a = C.altNames{j};
            if isempty(attrs) || ~isfield(C.fixed, a) || ~all(isfield(C.fixed.(a), attrs))
                continue
            end
        end
        bounds = [0; 0];
        for t = tt
            v = repmat(Mm.tConst(t), 2, 1);
            for f = 1:Mm.tNF(t)
                z = Mm.tTab{t, f};
                corners = v * [min(z(:)) max(z(:))];
                v = [min(corners(:)); max(corners(:))];
                names{p} = [names{p} ' ' C.colAttr{Mm.tCol(t, f)}];
            end
            bounds = bounds + v;  % outer bounds if terms share a factor
        end
        vals = [vals; bounds]; %#ok<AGROW>
    end
    lo(p) = min(vals);
    hi(p) = max(vals);
end
end
