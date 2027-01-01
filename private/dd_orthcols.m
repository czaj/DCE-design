function [groups, arrayCols] = dd_orthcols(C, type)
%DD_ORTHCOLS Design columns that form the orthogonal array. Internal.
%   [groups, arrayCols] = DD_ORTHCOLS(C, type) for the compiled specification
%   C and type 'simultaneous' or 'sequential'.
%   simultaneous: one group with all columns; all of them are in the array.
%   sequential:   one group per alternative with attributes, the first one with
%                 the scenario variables in front; the array holds the first
%                 group, and the other alternatives take its columns in another
%                 row order. That needs the same numbers of levels in every
%                 alternative: otherwise dce:orthogonal:type is raised.
%   Used by dce_orthogonal, and by dce_check so that the check refuses what the
%   construction would refuse.

if strcmp(type, 'simultaneous')
    groups = {1:C.K};
    arrayCols = 1:C.K;
    return
end
% alternatives with attributes; the first one carries the scenario variables
altsWith = unique(C.colAlt(C.colAlt > 0), 'stable');
if isempty(altsWith)
    dd_err('orthogonal:type', 'A sequential orthogonal design needs alternatives with attributes.');
end
groups = cell(1, numel(altsWith));
for a = 1:numel(altsWith)
    groups{a} = find(C.colAlt == altsWith(a));
end
groups{1} = [find(C.colAlt == 0) groups{1}];
arrayCols = groups{1};
for a = 2:numel(groups)
    if ~isequal(C.L(groups{a}), C.L(groups{1}(C.colAlt(groups{1}) > 0)))
        dd_err('orthogonal:type', ['A sequential orthogonal design needs the same numbers of levels in every alternative ' ...
            '(alternative %s differs). Use ''Type'', ''simultaneous''.'], C.altNames{altsWith(a)});
    end
end
end
