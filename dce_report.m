function [txt, file] = dce_report(result, file)
%DCE_REPORT Print (or return, or save) a plain-text summary of a design.
%
%   DCE_REPORT(result) prints the summary of a result of dce_design or
%   dce_evaluate. txt = DCE_REPORT(result) returns it as text instead.
%   DCE_REPORT(result, file) also writes it to a text file (an existing file
%   is replaced) and prints, as the last line,
%       Report saved to: <full path of the file>
%   [txt, file] = DCE_REPORT(result, file) returns the text and the full path
%   of the file written, and prints nothing.
%
%   See also dce_design, dce_evaluate, dce_export.

L = {};
add = @(varargin) sprintf(varargin{:});
S = result.rows;
J = numel(result.alternatives);
nb = max(result.blocks);
L{end + 1} = add('Design "%s"  (%s, seed %d, spec %s)', result.name, result.toolbox, result.seed, result.specHash);
if nb > 1
    bs = accumarray(result.blocks, 1)';
    if all(bs == bs(1))
        btxt = add(', %d blocks of %d', nb, bs(1));
    else
        btxt = add(', %d blocks (%s)', nb, strtrim(sprintf('%d ', bs)));
    end
else
    btxt = '';
end
L{end + 1} = add('%d choice tasks x %d alternatives (%s)%s', S, J, strjoin(result.alternatives, ', '), btxt);
cname = critLabel(result.criterion);
mixed = any(result.criterion == '+');        % the models have criteria of their own
if mixed
    cname = sprintf('criterion values (%s)', strjoin(cellfun(@critLabel, strsplit(result.criterion, '+'), 'UniformOutput', false), ', '));
end
if numel(result.models) > 1
    L{end + 1} = add('Weighted sum of raw %s%s: %.6g, weights %s', cname, ternary(mixed, '', ' values'), result.objective, mat2str(result.weights, 4));
    if isstruct(result.search) && isfield(result.search, 'evaluatedScore') && result.search.normalized
        L{end + 1} = add('Normalized search score on evaluation draws: %.6g, references %s', result.search.evaluatedScore, mat2str(result.search.evaluationReference, 6));
    end
end
for m = 1:numel(result.models)
    r = result.models(m);
    L{end + 1} = ''; %#ok<*AGROW>
    L{end + 1} = add('Model %s (%s): D-error %.6g, A-error %.6g', r.name, r.type, r.Derror, r.Aerror);
    if ~isempty(r.bayes)
        b = r.bayes;
        L{end + 1} = add('  Bayesian %s over %d prior draws; at the prior means %.6g; median %.6g; 5%%-95%% %.4g-%.4g%s', ...
            r.stat, b.draws, r.DerrorFixed, b.median, b.q05, b.q95, ...
            ternary(b.shareNotIdentified > 0, add('; NOT identified for %s of draws', dd_pct(b.shareNotIdentified, 1)), ''));
    end
    hasCS = isfield(r, 'Serror');           % results of version 0.5.0 and earlier do not hold them
    if hasCS && ~strcmp(result.criterion, 'd')
        L{end + 1} = add('  Criterion of this model: %s, %.6g', critLabel(r.criterionName), r.criterion);
    end
    if ~strcmp(r.type, 'mnl')
        how = r.method;
        if isfield(r, 'panelIntegration') && ~isempty(r.panelIntegration)
            if strcmp(r.panelIntegration.integration, 'importance')
                how = sprintf('%s; coefficients integrated by importance sampling for each sequence (%.0f%% effective draws)', how, 100 * r.panelIntegration.ess);
            else
                how = sprintf('%s; coefficients integrated with the same draws for all sequences', how);
            end
        end
        L{end + 1} = add('  Information: %s', how);
        pg = [];
        if isfield(r, 'panelIntegration'), pg = r.panelIntegration; end
        if ~isempty(pg) && isfield(pg, 'seMethod') && strcmp(pg.seMethod, 'repetitions') && isfinite(pg.se)
            % how far the reported value moves with the seed (dd_evalnoise)
            txt = add('  Simulation noise: one evaluation of the %s-error has a relative standard deviation of %.2g%% (%d evaluations with independent draws%s; 95%% interval %.2g%% to %.2g%%)', ...
                upper(r.criterionName), 100 * pg.se, pg.repetitions.df + 1, ternary(isempty(r.bayes), '', ', also of the priors'), 100 * pg.seInterval(1), 100 * pg.seInterval(2));
            if ~isempty(r.bayes) && isfinite(pg.seFixed)
                txt = add('%s; at the prior means %.2g%% (%.2g%% to %.2g%%)', txt, 100 * pg.seFixed, 100 * pg.seFixedInterval(1), 100 * pg.seFixedInterval(2));
            end
            L{end + 1} = txt;
        elseif ~isempty(pg) && isfield(pg, 'repetitions') && ~isempty(pg.repetitions) && any(~isfinite(pg.repetitions.criterion))
            % a repetition failed: no figure is better than one computed from the repetitions that did not
            L{end + 1} = add('  Simulation noise: not given, because %d of the %d evaluations of the %s-error with independent draws are not finite (see the advice)', ...
                nnz(~isfinite(pg.repetitions.criterion)), numel(pg.repetitions.criterion), upper(r.criterionName));
        end
    end
    if ~r.identified
        L{end + 1} = '  NOT IDENTIFIED at the prior means: the information matrix is singular.';
        continue
    end
    if hasCS && ~isempty(r.Serror) && ~isnan(r.Serror)
        L{end + 1} = add('  S-error %.5g%s: replications of the design for t = 1.96 on every criterion parameter with a non-zero prior%s%s', r.Serror, ...
            overDraws(r, 'Serror'), ternary(isempty(r.Sweakest), '', add(' (weakest at the prior means: %s)', r.Sweakest)), tailOf(r, 'Serror'));
    end
    if hasCS && ~isempty(r.Cerror)
        L{end + 1} = add('  C-error %.6g%s: %s of the %d willingness-to-pay ratio(s) -b / %s, one replication of the design%s', r.Cerror, ...
            overDraws(r, 'Cerror'), ternary(all(r.wtp.Weight == 1), 'sum of the variances', 'weighted sum of the variances'), height(r.wtp), r.costCoefficient, tailOf(r, 'Cerror'));
    end
    L{end + 1} = add('  %-28s %10s %10s %8s %10s', 'Parameter', 'Prior', 's.e.(N=1)', 't(N=1)', 'N: t=1.96');
    for p = 1:numel(r.parameters)
        nm = r.parameters{p};
        if ~r.inCriterion(p) && isnan(r.se(p))
            L{end + 1} = add('  %-28s %10.5g %10s %8s %10s', [nm ' (known)'], r.prior(p), '-', '-', '-');
            continue
        end
        if ~r.inCriterion(p), nm = [nm ' (not in criterion)']; end
        if isnan(r.Sestimate(p)), stxt = '-'; else, stxt = add('%.1f', r.Sestimate(p)); end
        L{end + 1} = add('  %-28s %10.5g %10.4g %8.3f %10s', nm, r.prior(p), r.se(p), r.tRatio(p), stxt);
    end
    if nb > 1 && strcmp(r.type, 'rppanel') && isfield(result.spec, 'panelUnit') && strcmpi(result.spec.panelUnit, 'design')
        L{end + 1} = add(['  N counts respondents who answer all %d rows (panelUnit = ''design''). For respondents who answer one block ' ...
            'each, evaluate the design with panelUnit = ''block''.'], S);
    elseif nb > 1
        L{end + 1} = add('  N counts replications of the whole design; multiply by %d for respondents (one block each).', nb);
    end
    if hasCS && ~isempty(r.wtp)
        L{end + 1} = add('  %-28s %10s %10s %8s %10s %10s', ['WTP = -b / ' r.costCoefficient], 'Value', 's.e.(N=1)', 't(N=1)', 'N: t=1.96', 's.e.(N=S)');
        for p = 1:height(r.wtp)
            if isnan(r.wtp.Replications(p)), stxt = '-'; else, stxt = add('%.1f', r.wtp.Replications(p)); end
            L{end + 1} = add('  %-28s %10.5g %10.4g %8.3f %10s %10.4g', r.wtp.Parameter{p}, r.wtp.Value(p), r.wtp.SE(p), r.wtp.tRatio(p), stxt, r.wtp.SEatSerror(p));
        end
        L{end + 1} = add('  Willingness to pay at the prior means. s.e.(N=S): with the %.1f replications of the design that the S-error asks for there.', r.SerrorFixed);
    end
    if isfield(result, 'sampleSize') && ~isempty(result.sampleSize) && any(strcmp({result.sampleSize.model}, r.name))
        ss = result.sampleSize(find(strcmp({result.sampleSize.model}, r.name), 1));
        L{end + 1} = add('  Respondents for t = 1.96 on criterion parameters with a non-zero prior: %d, each answering %g tasks (weakest: %s). Holds only if the priors are right.', ss.respondents, ss.tasksPerRespondent, ss.weakest);
    end
end
if isfield(result, 'mxlCheck') && ~isempty(result.mxlCheck)
    L = [L {''} dd_mxltext(result.mxlCheck)];
end
L{end + 1} = '';
sh = arrayfun(@(j) add('%s %.0f%%', result.alternatives{j}, 100 * result.meanShare(j)), 1:J, 'UniformOutput', false);
L{end + 1} = add('Predicted shares at the prior means (model 1): %s', strjoin(sh, ', '));
L{end + 1} = add('Utility balance %.0f%%; highest choice probability in a task: median %.2f, max %.2f', ...
    result.utilityBalance, median(result.maxProbability), max(result.maxProbability));
L{end + 1} = 'Level counts (column: count of each level, in the order of its levels):';
for k = 1:numel(result.columns)
    c = result.levelCounts(:, k);
    L{end + 1} = add('  %-28s %s', result.columns{k}, strtrim(sprintf('%d ', c(~isnan(c)))));
end
cr = result.correlations;
if ~any(isnan(cr(:))) && size(cr, 1) > 1
    off = abs(cr);
    off(1:size(off, 1) + 1:end) = -1;           % a column with itself does not count
    [mx, ix] = max(off(:));
    [i1, i2] = ind2sub(size(off), ix);
    if mx == 0
        L{end + 1} = 'Largest correlation between design columns: 0.00 (no two columns are correlated)';
    else
        L{end + 1} = add('Largest correlation between design columns: %.2f (%s, %s)', mx, result.columns{i1}, result.columns{i2});
    end
end
if ~isempty(result.blocking)
    b = result.blocking;
    L{end + 1} = add('Blocks: level balance Psi %.1f%% (upper bound %.1f%%); levels absent from a block: %d (%d avoidable)', ...
        b.Psi, b.PsiBound, b.absentLevels, b.absentAvoidable);
    if ~isempty(b.extremeColumns)
        L{end + 1} = add('  Lowest and highest level in every block (%s): %s', strjoin(b.extremeColumns, ', '), ternary(b.extremesOK, 'yes', 'NO'));
    end
    if ~isempty(b.leaveOneBlockOut)
        L{end + 1} = add('  D-error without one block, relative to all blocks: %s', strtrim(sprintf('%.3f ', b.leaveOneBlockOut)));
    end
end
ck = result.checks;
L{end + 1} = add('Checks: constraints %s; duplicate tasks %s; level frequencies %s', ...
    ternary(ck.constraintsOK, 'OK', add('VIOLATED in %d task(s)', size(ck.violations, 1))), ...
    ternary(isempty(ck.duplicateTasks), 'none', add('%d', numel(ck.duplicateTasks))), ...
    ternary(ck.frequenciesOK, 'OK', 'outside the bounds'));
if ~ck.constraintsOK
    for i = 1:min(10, size(ck.violations, 1))
        L{end + 1} = add('  task %d: %s', ck.violations(i, 1), ck.violationRules{ck.violations(i, 2)});
    end
end
if ~isempty(result.search) && isfield(result.search, 'startObjectives')
    s = result.search;
    best = min(s.startObjectives);
    L{end + 1} = add('Search: %d starts, %d evaluations, %.1f s; %d distinct optima; %d of %d starts within 0.1%% of the best', ...
        s.starts, s.evaluations, s.seconds, s.distinctOptima, nnz(s.startObjectives <= best * 1.001), s.starts);
elseif ~isempty(result.search) && isfield(result.search, 'construction')
    L{end + 1} = add('Construction: %s', result.search.construction);
end
for i = 1:numel(result.notes)
    L{end + 1} = ['Note: ' result.notes{i}];
end
if isfield(result, 'advice') && ~isempty(result.advice)
    L{end + 1} = '';
    L{end + 1} = 'Advice';
    for i = 1:numel(result.advice)
        a = result.advice(i);
        mark = '  - ';
        if strcmp(a.level, 'warning'), mark = '  ! '; end
        L{end + 1} = [mark a.text];
    end
end
out = strjoin(L, newline);
saved = '';
if nargin > 1 && ~isempty(file)
    saved = dd_fullpath(file);
    fid = fopen(saved, 'w', 'n', 'UTF-8');
    if fid < 0
        error('dce:export:file', 'Cannot write %s.', saved);
    end
    fprintf(fid, '%s\n', out);
    fclose(fid);
end
file = saved;
if nargout > 0
    txt = out;
else
    fprintf('\n%s\n\n', out);
    if ~isempty(saved)
        dd_saved('Report', saved);
    end
end
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end

function n = critLabel(c)
switch c
    case 'd', n = 'D-error';
    case 'a', n = 'A-error';
    case 'c', n = 'C-error';
    case 's', n = 'S-error';
    otherwise, n = c;
end
end

function st = statOf(r, name)
% The statistic over the prior draws behind the S-error or C-error of a model: that of the model where
% it is the criterion, otherwise the median (results of the first version of these fields: that of the model).
st = r.stat;
if isfield(r, [name 'Stat'])
    st = r.([name 'Stat']);
end
end

function t = overDraws(r, name)
% For Bayesian priors: which statistic over the prior draws the value is, and the value at the prior means.
t = '';
if isempty(r.bayes) || ~isfield(r.bayes, name) || isempty(r.bayes.(name))
    return
end
t = sprintf(' (%s over the prior draws; at the prior means %.5g)', statOf(r, name), r.([name 'Fixed']));
end

function t = tailOf(r, name)
% For a mean over the prior draws: the median, and how much of the mean the largest draws make up.
t = '';
if isempty(r.bayes) || ~isfield(r.bayes, name) || isempty(r.bayes.(name)) || ~strcmp(statOf(r, name), 'mean')
    return
end
b = r.bayes.(name);
t = sprintf('. Median over the prior draws %.5g', b.median);
if b.topShare > 0.2
    t = sprintf(['%s; the largest 1%% of the draws make up %.0f%% of the mean (draws with a coefficient near zero): ' ...
        'read the median'], t, 100 * b.topShare);
end
end
