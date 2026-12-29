function I = dd_lapdesign(Mm, X, d, groups)
%DD_LAPDESIGN Laplace approximation of the information of a blocked design. Internal.
%   Mm and d are a panel model prepared by dd_searchmodel (option
%   PanelSurrogate 'laplace') and its draws; X is J-by-P-by-S, the coded
%   design; groups is a cell array with the rows that one respondent answers
%   (one cell per block). I is Pt-by-Pt-by-1-by-(prior draws), the sum over
%   groups of the approximate information of dd_lapinfo.
%
%   The search approximates every block by the average block (Mm.lap.units).
%   Here each block enters with its own tasks.

Mm.lap.units = 1;
Is = dd_rowinfo(Mm, X, d);
I = 0;
for g = 1:numel(groups)
    I = I + dd_lapinfo(sum(Is(:, :, groups{g}, :), 3), Mm);
end
end
