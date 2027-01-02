function files = dce_export(result, folder, varargin)
%DCE_EXPORT Write a design and its evaluation to files.
%
%   files = DCE_EXPORT(result, folder) writes, into folder (created if needed):
%     <name>_design.csv   one row per choice task: Task, Block, and one column
%                         per attribute of each alternative, in level values
%     <name>_long.csv     one row per task and alternative: Task, Block,
%                         Alternative, one column per attribute (fixed levels
%                         of status-quo alternatives filled in; NaN, in the
%                         workbook an empty cell, where an alternative does
%                         not have the attribute)
%     <name>.xlsx         sheets Design, Long, Labels (when spec.labels is
%                         given), Models (an infinite D-error is an empty cell,
%                         explained in Notes, and so is any other infinite
%                         number on any sheet; with Bayesian priors Serror and
%                         Cerror are medians over the prior draws unless one
%                         of them is the criterion), WTP (the willingness-to-pay
%                         ratios, when a cost coefficient is known),
%                         MixedLogitCheck (result.mxlCheck, when it was made),
%                         Probabilities, LevelCounts, Notes
%     <name>.json         everything in machine-readable form, including the
%                         specification, so that the design can be reproduced
%     <name>.mat          the result struct
%     <name>_report.txt   the text of dce_report
%   <name> is result.name with characters other than letters, digits, - and _
%   replaced.
%
%   files is a struct with the full paths of the files written (fields design,
%   long, report, mat, json, xlsx, as far as the formats were asked for). A
%   folder given relative to the current folder is completed with it, so the
%   paths stay valid when the current folder changes. Unless 'Verbose' is
%   false, one line is printed for each file, the last one for the workbook:
%       Design saved to: C:\...\<name>_design.csv
%       Design in long format saved to: C:\...\<name>_long.csv
%       Report saved to: C:\...\<name>_report.txt
%       Result struct saved to: C:\...\<name>.mat
%       Result in JSON saved to: C:\...\<name>.json
%       Results saved to: C:\...\<name>.xlsx
%   (in the MATLAB desktop on Windows the paths are links that open the files).
%
%   Options:
%     'Formats'    cell array out of {'csv','xlsx','json','mat','txt'} (default all)
%     'Name'       file name stem (default from result.name)
%     'Overwrite'  false (default): an existing file raises an error
%     'Verbose'    true (default): print where each file was saved
%
%   See also dce_design, dce_evaluate, dce_report.

p = inputParser;
p.FunctionName = 'dce_export';
addParameter(p, 'Formats', {'csv', 'xlsx', 'json', 'mat', 'txt'});
addParameter(p, 'Name', '');
addParameter(p, 'Overwrite', false);
addParameter(p, 'Verbose', true);
parse(p, varargin{:});
if ~((islogical(p.Results.Overwrite) || isnumeric(p.Results.Overwrite)) && isscalar(p.Results.Overwrite))
    error('dce:options:value', 'Option Overwrite must be true or false.');
end
fmt = lower(cellstr(p.Results.Formats));
unknownFmt = setdiff(fmt, {'csv', 'xlsx', 'json', 'mat', 'txt'});
if ~isempty(unknownFmt)
    error('dce:export:format', 'Unknown format ''%s''. Formats are csv, xlsx, json, mat and txt.', strjoin(unknownFmt, ''', '''));
end
stem = char(p.Results.Name);
if isempty(stem)
    stem = regexprep(result.name, '[^A-Za-z0-9_\-]', '_');
end
folder = dd_fullpath(folder);
if ~isfolder(folder)
    mkdir(folder);
end
if ~p.Results.Overwrite
    dd_checkfree(folder, stem, fmt);
end
C = dd_compile(evalSpec(result), true, accumarray(result.blocks(:), 1));
S = result.rows;
J = numel(result.alternatives);

% ---- long format -----------------------------------------------------------------
att = C.attrNames;
L = nan(S * J, numel(att));
for j = 1:J
    rows = (0:S - 1)' * J + j;
    for a = 1:numel(att)
        if C.scenCol(a) > 0
            L(rows, a) = C.LV{C.scenCol(a)}(result.levels(:, C.scenCol(a)));
        elseif C.colIndex(j, a) > 0
            k = C.colIndex(j, a);
            L(rows, a) = C.LV{k}(result.levels(:, k));
        elseif isfield(C.fixed, result.alternatives{j}) && isfield(C.fixed.(result.alternatives{j}), att{a})
            L(rows, a) = C.fixed.(result.alternatives{j}).(att{a});
        end
    end
end
long = table(repelem((1:S)', J), repelem(result.blocks, J), repmat(result.alternatives(:), S, 1), ...
    'VariableNames', {'Task', 'Block', 'Alternative'});
% an attribute called Task, Block or Alternative gets a number, as in the design table
attVar = matlab.lang.makeUniqueStrings(att, {'Task', 'Block', 'Alternative'});
long = [long array2table(L, 'VariableNames', attVar)];

files = struct();
if any(strcmp(fmt, 'csv'))
    files.design = target(folder, [stem '_design.csv'], p.Results.Overwrite);
    writetable(result.design, files.design);
    files.long = target(folder, [stem '_long.csv'], p.Results.Overwrite);
    writetable(long, files.long);
end
if any(strcmp(fmt, 'txt'))
    files.report = target(folder, [stem '_report.txt'], p.Results.Overwrite);
    reportText = dce_report(result, files.report); %#ok<NASGU>  (assigned so that nothing is printed)
end
if any(strcmp(fmt, 'mat'))
    files.mat = target(folder, [stem '.mat'], p.Results.Overwrite);
    save(files.mat, 'result');
end
if any(strcmp(fmt, 'json'))
    files.json = target(folder, [stem '.json'], p.Results.Overwrite);
    encoded = jsonencode(jsonView(result), 'PrettyPrint', true);
    [fid, message] = fopen(files.json, 'w', 'n', 'UTF-8');
    if fid < 0, error('dce:export:write','Cannot write %s: %s',files.json,message); end
    closeFile = onCleanup(@() fclose(fid));
    fprintf(fid, '%s', encoded);
    clear closeFile
end
if any(strcmp(fmt, 'xlsx'))
    files.xlsx = target(folder, [stem '.xlsx'], p.Results.Overwrite);
    % a workbook has no Inf (writetable would store 65535, also for -Inf): on every sheet such a cell stays empty, and the sheet Notes says where
    emptied = {};
    [sheet, emptied] = noInf(result.design, 'Design', emptied);
    writetable(sheet, files.xlsx, 'Sheet', 'Design');
    [sheet, emptied] = noInf(long, 'Long', emptied);
    writetable(sheet, files.xlsx, 'Sheet', 'Long');
    if ~isempty(fieldnames(C.labels))
        lab = long;
        for a = 1:numel(att)
            if isfield(C.labels, att{a})
                lv = C.globalLevels.(att{a});
                txt = repmat({''}, height(long), 1);
                [tf, loc] = ismember(L(:, a), lv);
                txt(tf) = C.labels.(att{a})(loc(tf));
                lab.(attVar{a}) = txt;
            end
        end
        [lab, emptied] = noInf(lab, 'Labels', emptied);
        writetable(lab, files.xlsx, 'Sheet', 'Labels');
    end
    M = table();
    for m = 1:numel(result.models)
        r = result.models(m);
        n = numel(r.parameters);
        M = [M; table(repmat({r.name}, n, 1), repmat({r.type}, n, 1), r.parameters(:), r.prior(:), r.se(:), r.tRatio(:), ...
            r.Sestimate(:), r.inCriterion(:), repmat(r.Derror, n, 1), repmat(r.Aerror, n, 1), ...
            repmat(numberOf(r, 'Serror'), n, 1), repmat(numberOf(r, 'Cerror'), n, 1), repmat(numberOf(r, 'SerrorFixed'), n, 1), repmat(numberOf(r, 'CerrorFixed'), n, 1), ...
            'VariableNames', {'Model', 'Type', 'Parameter', 'Prior', 'SE_N1', 't_N1', 'N_for_t196', 'InCriterion', 'Derror', 'Aerror', 'Serror', 'Cerror', ...
            'SerrorAtPriorMeans', 'CerrorAtPriorMeans'})]; %#ok<AGROW>
    end
    [M, emptied] = noInf(M, 'Models', emptied);
    writetable(M, files.xlsx, 'Sheet', 'Models');
    Wt = table();
    for m = 1:numel(result.models)
        r = result.models(m);
        if isfield(r, 'wtp') && ~isempty(r.wtp)
            w = r.wtp;
            Wt = [Wt; table(repmat({r.name}, height(w), 1), repmat({r.costCoefficient}, height(w), 1), w.Ratio, w.Parameter, w.Value, w.SE, w.tRatio, ...
                w.Replications, w.SEatSerror, w.Weight, 'VariableNames', {'Model', 'CostCoefficient', 'Ratio', 'Parameter', 'Value', 'SE_N1', 't_N1', ...
                'N_for_t196', 'SE_at_Serror', 'Weight'})]; %#ok<AGROW>
        end
    end
    if ~isempty(Wt)
        [Wt, emptied] = noInf(Wt, 'WTP', emptied);
        writetable(Wt, files.xlsx, 'Sheet', 'WTP');
    end
    mxlLines = {};
    if isfield(result, 'mxlCheck') && ~isempty(result.mxlCheck)
        [sheet, emptied] = noInf(result.mxlCheck.coefficients, 'MixedLogitCheck', emptied);
        writetable(sheet, files.xlsx, 'Sheet', 'MixedLogitCheck');
        mxlLines = strtrim(dd_mxltext(result.mxlCheck));
    end
    Pt = array2table([(1:S)' result.blocks result.probabilities], 'VariableNames', ...
        [{'Task', 'Block'}, strcat('P_', result.alternatives(:)')]);
    [Pt, emptied] = noInf(Pt, 'Probabilities', emptied);
    writetable(Pt, files.xlsx, 'Sheet', 'Probabilities');
    lc = result.levelCounts';
    lcT = array2table(lc, 'VariableNames', arrayfun(@(i) sprintf('Level%d', i), 1:size(lc, 2), 'UniformOutput', false));
    lcT = [table(result.columns(:), 'VariableNames', {'Column'}) lcT];
    [lcT, emptied] = noInf(lcT, 'LevelCounts', emptied);
    writetable(lcT, files.xlsx, 'Sheet', 'LevelCounts');
    info = [{sprintf('Design %s', result.name)}; {result.toolbox}; {['Created ' result.created]}; ...
        {sprintf('Seed %d, specification hash %s', result.seed, result.specHash)}; ...
        {sprintf('Objective %.8g', result.objective)}; result.notes(:); mxlLines(:)];
    for m = 1:numel(result.models)
        r = result.models(m);
        if isinf(r.Derror) || isinf(r.Aerror)
            when = 'for some of the prior draws';
            if ~r.identified, when = 'at the prior means'; end
            info{end + 1} = sprintf('Model %s is not identified %s: its D-error and A-error are infinite (empty cells on the sheet Models).', r.name, when); %#ok<AGROW>
        end
    end
    % the criteria of a model that is not identified are explained above; whatever else was infinite is listed
    emptied = setdiff(emptied, strcat('Models.', {'Derror', 'Aerror', 'Serror', 'Cerror', 'SerrorAtPriorMeans', 'CerrorAtPriorMeans'}), 'stable');
    if ~isempty(emptied)
        info{end + 1} = sprintf('Infinite values are empty cells in this workbook, which cannot hold them (sheet and column: %s).', strjoin(emptied, ', '));
    end
    writetable(table(info, 'VariableNames', {'Notes'}), files.xlsx, 'Sheet', 'Notes');
end
if ~isequal(p.Results.Verbose, false) && ~isequal(p.Results.Verbose, 0)
    what = struct('design', 'Design', 'long', 'Design in long format', 'report', 'Report', 'mat', 'Result struct', ...
        'json', 'Result in JSON', 'xlsx', 'Results');
    fn = fieldnames(files);
    for i = 1:numel(fn)
        dd_saved(what.(fn{i}), files.(fn{i}));
    end
end
end

% =============================================================================
function f = target(folder, name, overwrite)
f = fullfile(folder, name);
if isfile(f)
    if overwrite
        delete(f);
    else
        error('dce:export:exists', '%s already exists. Choose another Name or folder, or set Overwrite to true.', f);
    end
end
end

function [T, where] = noInf(T, sheet, where)
% Infinite numbers of a table as NaN (an empty cell of the workbook); where
% collects the columns that had one, as Sheet.Column.
vn = T.Properties.VariableNames;
for i = 1:numel(vn)
    v = T.(vn{i});
    if isfloat(v) && any(isinf(v(:)))
        v(isinf(v)) = NaN;
        T.(vn{i}) = v;
        where{end + 1} = [sheet '.' vn{i}]; %#ok<AGROW>
    end
end
end

function v = numberOf(r, name)
% A criterion of a model as one number for the workbook (NaN when it is not there).
v = NaN;
if isfield(r, name) && ~isempty(r.(name))
    v = r.(name);
end
end

function spec = evalSpec(result)
% Specification compiled as in dce_evaluate (level frequencies not enforced).
spec = result.spec;
spec.rows = result.rows;
if isfield(spec, 'frequency'), spec = rmfield(spec, 'frequency'); end
spec.balance = 'none';
if max(result.blocks) > 1
    spec.blocks = max(result.blocks);
elseif isfield(spec, 'blocks')
    spec = rmfield(spec, 'blocks');
end
end

function J = jsonView(result)
J = struct();
keep = {'name', 'toolbox', 'created', 'specHash', 'seed', 'rows', 'alternatives', 'columns', 'criterion', 'weights', ...
    'objective', 'meanShare', 'utilityBalance', 'notes'};
for i = 1:numel(keep)
    J.(keep{i}) = result.(keep{i});
end
J.design = table2struct(result.design);
J.blocks = result.blocks(:)';
J.probabilities = result.probabilities;
J.levelCounts = result.levelCounts';
J.checks = result.checks;
if isfield(result, 'sampleSize')
    J.sampleSize = result.sampleSize;
end
if isfield(result, 'mxlCheck') && ~isempty(result.mxlCheck)
    J.mxlCheck = result.mxlCheck;
    J.mxlCheck.coefficients = table2struct(result.mxlCheck.coefficients);
end
J.blocking = result.blocking;
mm = result.models;
for m = 1:numel(mm)
    mm(m).information = squeeze(mm(m).information);
    if isfield(mm, 'wtp') && istable(mm(m).wtp)
        mm(m).wtp = table2struct(mm(m).wtp);
    end
end
J.models = mm;
if ~isempty(result.search)
    s = result.search;
    if isfield(s, 'candidates')
        s.candidates = table2struct(s.candidates);
    end
    J.search = s;
end
sp = result.spec;
if isfield(sp, 'start') && ~(ischar(sp.start) || isstring(sp.start))
    sp = rmfield(sp, 'start');
end
J.spec = sp;
end
