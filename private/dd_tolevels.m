function D = dd_tolevels(C, V, where)
%DD_TOLEVELS Convert a design in level values to level indices. Internal.
%   V is a numeric S-by-K matrix in the column order of C.colName, or a table
%   whose variables are named like the columns ('alt.attr', 'alt_attr', or the
%   attribute name for scenario variables; a scenario variable can also be given
%   as 'alt.attr' in every alternative, as in a design saved by Ngene). Extra
%   table variables are ignored.

if nargin < 3
    where = 'the design';
end
if istable(V)
    vn = V.Properties.VariableNames;
    % names of the columns in a design table of the toolbox (see dd_result)
    own = matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(strrep(C.colName, '.', '_')), {'Task', 'Block'});
    exact = ismember(vn, [own C.colName]);      % a variable that has the name of a column is that column and no other
    M = zeros(height(V), C.K);
    for k = 1:C.K
        % exact names first: two columns can differ in upper and lower case only
        hit = find(strcmp(vn, own{k}), 1);
        if isempty(hit)
            hit = find(strcmp(vn, C.colName{k}), 1);
        end
        if isempty(hit)
            hit = find(ismember(lower(vn), lower({own{k}, C.colName{k}})) & ~exact, 1);
        end
        if isempty(hit) && C.colAlt(k) == 0
            every = find(ismember(lower(vn), lower(strcat(C.altNames, '.', C.colName{k}))));
            if ~isempty(every) && any(V{:, every} ~= V{:, every(1)}, 'all')
                dd_err('design:columns', '%s: scenario variable %s differs between the alternatives.', where, C.colName{k});
            end
            hit = every(1:min(1, end));
        end
        if isempty(hit)
            dd_err('design:columns', '%s has no column ''%s''. Columns expected: %s.', where, C.colName{k}, strjoin(C.colName, ', '));
        end
        M(:, k) = double(V{:, hit});
    end
    V = M;
end
if ~isnumeric(V) || size(V, 2) ~= C.K
    dd_err('design:columns', '%s must have %d columns: %s.', where, C.K, strjoin(C.colName, ', '));
end
D = zeros(size(V));
for k = 1:C.K
    [tf, loc] = ismember(V(:, k), C.levels{k});
    if ~all(tf)
        % a value that went through a text file can differ from its level in
        % the last digits (a csv holds 1/3 as 0.333333333333333)
        lv = reshape(C.levels{k}, 1, []);
        rest = find(~tf);
        [dist, near] = min(abs(V(rest, k) - lv), [], 2);
        ok = dist <= 1e-9 * max(abs(lv));
        loc(rest(ok)) = near(ok);
        tf(rest(ok)) = true;
    end
    if ~all(tf)
        bad = unique(V(~tf, k))';
        dd_err('design:levels', '%s: column %s contains %s, not among its levels (%s).', where, C.colName{k}, mat2str(bad), mat2str(C.levels{k}));
    end
    D(:, k) = loc;
end
end
