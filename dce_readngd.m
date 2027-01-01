function [design, script, all] = dce_readngd(file, which)
%DCE_READNGD Read a design saved by Ngene (.ngd file).
%
%   [design, script] = DCE_READNGD(file) returns the design as a table (one
%   row per choice situation; variables named as in Ngene, 'alt.attribute',
%   plus 'Block' when present) and the Ngene script stored in the same file.
%   An .ngd file can hold several designs; DCE_READNGD(file, n) returns the
%   n-th (default 1; a file without the variable 'Design' holds one). Another
%   n is the error dce:ngd:design, which says how many designs the file holds.
%   The third output is the table of all designs with the variable 'Design'.
%   Line ends can be CR LF (as Ngene writes them), LF or CR, and a byte order
%   mark at the start of the file is left out. A table that cannot be read
%   (rows of another length than the header, a column name twice) is the error
%   dce:ngd:format.
%
%   Typical use:
%     [d, s] = dce_readngd('my design.ngd');
%     r = dce_evaluate(dce_ngene(s), d);      % evaluate Ngene's design
%
%   See also dce_ngene, dce_evaluate.

if nargin < 2
    which = 1;
end
if ~isfile(file)
    error('dce:ngd:file', 'File not found: %s', file);
end
txt = fileread(file);
txt = strrep(txt, char(65279), '');             % a byte order mark is no part of the first column name
txt = regexprep(txt, '\r\n?', '\n');            % CR LF, and CR alone, end a line as LF does
lines = strsplit(txt, newline);
sep = find(~cellfun(@isempty, regexp(lines, '^\|+\s*$', 'once')), 1);
if isempty(sep)
    tabLines = lines;
    script = '';
else
    tabLines = lines(1:sep - 1);
    script = strtrim(strjoin(lines(sep + 1:end), newline));
end
tabLines = tabLines(~cellfun(@(s) isempty(strtrim(s)), tabLines));
if numel(tabLines) < 2
    if isempty(script)
        error('dce:ngd:format', '%s contains neither a design table nor a script.', file);
    end
    mustBeDesign(which, file, []);
    design = table();
    all = table();
    return
end
head = strtrim(strsplit(strtrim(tabLines{1}), sprintf('\t')));
head = head(~cellfun(@isempty, head));
n = numel(tabLines) - 1;
A = nan(n, numel(head));
for i = 1:n
    v = sscanf(strrep(tabLines{i + 1}, ',', '.'), '%f')';
    if numel(v) ~= numel(head)
        error('dce:ngd:format', '%s: row %d of the design has %d values, the header has %d columns.', file, i, numel(v), numel(head));
    end
    A(i, :) = v;
end
[~, first] = unique(head, 'stable');
twice = setdiff(1:numel(head), first);
if ~isempty(twice)
    error('dce:ngd:format', '%s: the header names the column ''%s'' more than once.', file, head{twice(1)});
end
try
    all = array2table(A, 'VariableNames', head);
catch err
    % a name that a table cannot have (Properties, Row, Variables, a name of more than 2048 characters)
    error('dce:ngd:format', '%s: the header of the design cannot be used for the columns of a table (%s)', file, err.message);
end
iDes = find(strcmpi(head, 'Design'), 1);
iSit = find(strcmpi(head, 'Choice situation'), 1);
rows = true(n, 1);
ids = 1;                                        % without the column Design the file holds one design
if ~isempty(iDes)
    ids = unique(A(:, iDes), 'stable');
end
mustBeDesign(which, file, ids, ~isempty(iDes));
if ~isempty(iDes)
    rows = A(:, iDes) == ids(which);
end
keep = true(1, numel(head));
keep([iDes iSit]) = false;
design = all(rows, keep);
end

function mustBeDesign(which, file, ids, hasColumn)
% which is the position of a design among those of the file: a whole number
% from 1 to their number. ids are the values of the column Design ([] when the
% file has a script only: then only the form of which is checked).
whole = (isnumeric(which) || islogical(which)) && isscalar(which) && isreal(which) && isfinite(double(which)) && which >= 1 && which == round(which);
if whole && (isempty(ids) || which <= numel(ids))
    return
end
if isnumeric(which) && isscalar(which)
    asked = sprintf('%g', double(which));
elseif islogical(which) && isscalar(which)
    asked = mat2str(which);
elseif ischar(which) && size(which, 1) <= 1
    asked = ['the text ''' which ''''];
else
    asked = sprintf('a value of class %s and size %s', class(which), mat2str(size(which)));
end
if isempty(ids)
    error('dce:ngd:design', '%s holds a script and no design. The design to read (the second argument) must be a whole number of at least 1; %s was requested.', file, asked);
end
if hasColumn
    list = strjoin(arrayfun(@(v) sprintf('%g', v), ids(1:min(end, 12))', 'UniformOutput', false), ', ');
    if numel(ids) > 12
        list = [list ', ...'];
    end
    held = sprintf('%d design(s), numbered %s in its column Design', numel(ids), list);
else
    held = 'one design (it has no column Design)';
end
error('dce:ngd:design', ['%s holds %s. The design to read (the second argument) is its position among them, a whole number from 1 to %d; ' ...
    '%s was requested.'], file, held, numel(ids), asked);
end
