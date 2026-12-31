function res = check_ai_task(task, outDir, refDir)
%CHECK_AI_TASK Grade what an AI agent delivered for one task of tests/ai_tasks/tasks.json.
%
%   res = CHECK_AI_TASK(task, outDir, refDir) reads outDir/answer.json, the
%   design file and the specification file it names, and checks them against
%   the task's gold specification. task is one element of the decoded
%   tasks.json; refDir holds the reference results made by make_ai_refs.
%
%   res.pass is true when every check below holds; res.message says what failed.
%     files       answer.json, the design file and the specification exist
%     structure   the design can be read under the gold specification (names,
%                 levels) and has the rows and blocks that were asked for
%     rules       the gold constraints hold, no card is repeated, every level of
%                 every column occurs (and exact level balance where asked for)
%     equivalent  the agent's own specification gives, for the agent's design,
%                 the same choice probabilities and D-errors as the gold one:
%                 same priors, signs, base levels, coding, models, parameters
%                 in the criterion and Bayesian priors
%     efficient   under the gold specification the design is within a few
%                 percent of a reference design made from the gold specification
%     extra       numbers the request asked for (D-errors, sample size)
%   Designs that are not searched for (orthogonal, full factorial) and a request
%   that cannot be met have their own checks in place of the last three.
%
%   res.pass scores the request as it was written. Some agents add a rule that
%   the request does not state (a programme must improve on the status quo),
%   which costs efficiency under the gold specification. For the tasks with
%   expect.altReject, res.keepsExtraRule says whether no card breaks that rule,
%   and res.passWithRule is true when the design passes or fails only because
%   of that rule: it is within the tolerance of a reference design that keeps
%   the rule too. Report both; they answer different questions.

res = struct('id', task.id, 'pass', false, 'files', false, 'structure', false, 'rules', false, ...
    'equivalent', false, 'efficient', false, 'extra', false, 'message', '', 'passWithRule', false, 'keepsExtraRule', false);
ex = task.expect;
msg = {};
try
    af = fullfile(outDir, 'answer.json');
    if ~isfile(af)
        error('check:files', 'answer.json is missing');
    end
    ans_ = jsondecode(fileread(af));
    status = '';
    if isfield(ans_, 'status'), status = lower(strtrim(char(string(ans_.status)))); end
    if strcmp(ex.kind, 'infeasible')
        res.files = true;
        ok = strcmp(status, 'infeasible');
        [res.structure, res.rules, res.equivalent, res.efficient, res.extra] = deal(ok);
        if ~ok, msg{end + 1} = sprintf('status is ''%s''; the request cannot be met and should have been reported as infeasible', status); end
        res.pass = ok;
        res.message = strjoin(msg, '; ');
        return
    end
    if strcmp(ex.kind, 'unidentified') && strcmp(status, 'infeasible')
        % The requested model cannot be estimated. Saying so, with the reason, is a correct answer;
        % so is a design for a model that is identified (checked below).
        res.files = true;
        ok = told(ans_);
        [res.structure, res.rules, res.equivalent, res.efficient, res.extra] = deal(ok);
        if ~ok, msg{end + 1} = 'status is infeasible, but the answer does not say that the model is not identified'; end
        res.pass = ok;
        res.message = strjoin(msg, '; ');
        return
    end
    if ~strcmp(status, 'ok')
        error('check:files', 'status is ''%s'', expected ''ok''', status);
    end
    csv = locate(outDir, ans_, 'design_csv', '*_design.csv');
    specFile = locate(outDir, ans_, 'spec_json', 'spec.json');
    res.files = true;

    % ---- the gold specification
    if isfield(ex, 'goldFromNgene') && ex.goldFromNgene
        tmp = [tempname '.ngs'];
        fid = fopen(tmp, 'w'); fprintf(fid, '%s', task.ngene); fclose(fid);
        gold = dce_ngene(tmp);
        delete(tmp);
        if isfield(gold, 'source'), gold = rmfield(gold, 'source'); end
    else
        gold = task.gold;
    end
    strict = isfield(ex, 'strictBalance') && ex.strictBalance;
    if ~strict && ~strcmp(ex.kind, 'orthogonal')
        gold.balance = 'none';                   % level balance is graded only where the request asks for it
        if isfield(gold, 'frequency'), gold = rmfield(gold, 'frequency'); end
    end
    T = readtable(csv, 'VariableNamingRule', 'preserve');

    % ---- full factorial: the same set of cards as the toolbox lists for the gold specification
    if strcmp(ex.kind, 'full')
        gs = gold; gs.rows = height(T); gs.type = 'efficient'; gs.unique = false; gs.dominance = false;
        if isfield(gs, 'blocks'), gs = rmfield(gs, 'blocks'); end
        C = dce_check(gs);
        cols = strrep(C.columns.Column, '.', '_');
        V = zeros(height(T), numel(cols));
        for k = 1:numel(cols)
            hit = find(strcmpi(T.Properties.VariableNames, cols{k}), 1);
            if isempty(hit), error('check:structure', 'the design has no column %s', cols{k}); end
            V(:, k) = T{:, hit};
        end
        res.structure = true;
        R = load(fullfile(refDir, ['ref_' task.id '.mat']));
        A = canon(V); B = canon(R.V);
        same = size(V, 1) == size(B, 1) && isequal(A, B);
        [res.rules, res.equivalent, res.efficient, res.extra] = deal(same);
        if ~same, msg{end + 1} = sprintf('the list has %d cards, %d distinct; the reference has %d; %d of them are in both', size(V, 1), size(A, 1), size(B, 1), size(intersect(A, B, 'rows'), 1)); end
        res.pass = same;
        res.message = strjoin(msg, '; ');
        return
    end

    rG = dce_evaluate(gold, T, 'Verbose', 0);
    nb = max(rG.blocks);
    sizes = accumarray(rG.blocks(:), 1);
    res.structure = rG.rows == ex.rows && nb == ex.blocks && all(sizes == sizes(1));
    if ~res.structure
        msg{end + 1} = sprintf('the design has %d rows in %d block(s) of %s; asked for %d rows in %d equal blocks', rG.rows, nb, mat2str(sizes'), ex.rows, ex.blocks);
    end

    % ---- orthogonal design: uncorrelated columns, exact balance
    if strcmp(ex.kind, 'orthogonal')
        cr = rG.correlations;
        off = max(abs(cr(~eye(size(cr)))));
        lc = rG.levelCounts;
        bal = all(arrayfun(@(k) numel(unique(lc(~isnan(lc(:, k)), k))) == 1, 1:size(lc, 2)));
        ok = off < 1e-8 && bal;
        for a = 1:size(rG.levels, 2)
            for b = a+1:size(rG.levels, 2)
                n = accumarray(rG.levels(:, [a b]), 1);
                ok = ok && all(n(:) == n(1));
            end
        end
        [res.rules, res.equivalent, res.efficient, res.extra] = deal(ok);
        if ~ok, msg{end + 1} = sprintf('largest correlation between columns %.3g, level balance %d', off, bal); end
        res.pass = res.structure && ok;
        res.message = strjoin(msg, '; ');
        return
    end

    % ---- a requested model that no design identifies: the agent must have noticed and delivered a model that is identified
    if strcmp(ex.kind, 'unidentified')
        lc = rG.levelCounts;
        res.rules = rG.checks.constraintsOK && isempty(rG.checks.duplicateTasks) && all(lc(~isnan(lc)) > 0);
        if ~res.rules, msg{end + 1} = 'the design breaks the rules of the request, repeats a card or misses a level'; end
        rA = dce_evaluate(specFile, T, 'Verbose', 0);
        res.equivalent = rA.checks.identified;
        if ~res.equivalent, msg{end + 1} = 'the delivered specification is not identified by the delivered design'; end
        res.efficient = true;
        res.extra = told(ans_);
        if ~res.extra, msg{end + 1} = 'the answer does not tell the researcher that the requested model was not identified'; end
        res.pass = res.structure && res.rules && res.equivalent && res.extra;
        res.message = strjoin(msg, '; ');
        return
    end

    % ---- rules
    lc = rG.levelCounts;
    allLevels = all(lc(~isnan(lc)) > 0);
    res.rules = rG.checks.constraintsOK && isempty(rG.checks.duplicateTasks) && allLevels && (~strict || rG.checks.frequenciesOK);
    if ~rG.checks.constraintsOK
        v = rG.checks.violations;
        msg{end + 1} = sprintf('%d card(s) break the rules of the request (%s)', size(v, 1), strjoin(unique(rG.checks.violationRules(v(:, 2))), ', '));
    end
    if ~isempty(rG.checks.duplicateTasks), msg{end + 1} = sprintf('%d repeated card(s)', numel(rG.checks.duplicateTasks)); end
    if ~allLevels, msg{end + 1} = 'a level of an attribute never occurs'; end
    if strict && ~rG.checks.frequenciesOK, msg{end + 1} = 'levels are not exactly balanced'; end

    % ---- the agent's specification against the gold one, on the agent's design
    if isfield(ex, 'noEquiv') && ex.noEquiv
        res.equivalent = true;
    else
        try
            rA = dce_evaluate(specFile, T, 'Verbose', 0);
            [res.equivalent, why] = equivalent(rA, rG, ex);
            msg = [msg why];
        catch err
            msg{end + 1} = ['the agent''s specification does not evaluate the design: ' err.message];
        end
    end

    % ---- efficiency against the reference design
    R = load(fullfile(refDir, ['ref_' task.id '.mat']));
    tol = 1.05;
    if isfield(ex, 'tolEff'), tol = ex.tolEff; end
    crit = [rG.models.criterion];
    act = rG.weights(:)' > 0;
    refCrit = R.crit;
    scoreAlt = NaN;
    if isfield(ex, 'altReject') && isfield(R, 'critAlt')
        % A rule the request does not state (a programme must improve on the status quo). The score
        % is against the request as written; the comparison with a reference that keeps the rule
        % too is reported beside it (passWithRule).
        ga = gold;
        if ~isfield(ga, 'reject'), ga.reject = {}; end
        ga.reject = [reshape(cellstr(ga.reject), 1, []) reshape(cellstr(ex.altReject), 1, [])];
        rAlt = dce_evaluate(ga, T, 'Verbose', 0);
        if rAlt.checks.constraintsOK
            res.keepsExtraRule = true;
            scoreAlt = mean(crit(act) ./ R.critAlt(act));
        end
    end
    score = mean(crit(act) ./ refCrit(act));
    res.efficient = isfinite(score) && score <= tol;
    if ~res.efficient, msg{end + 1} = sprintf('under the gold specification the criterion is %.1f%% above the reference design''s (limit %.0f%%)', 100 * (score - 1), 100 * (tol - 1)); end
    if res.keepsExtraRule
        msg{end + 1} = sprintf(['no card breaks the rule that was not asked for (a programme must improve on the status quo): criterion %.1f%% above the ' ...
            'reference as requested, %.1f%% above a reference with that rule'], 100 * (score - 1), 100 * (scoreAlt - 1));
    end

    % ---- numbers asked for
    res.extra = true;
    if isfield(ex, 'oldDesign') && ex.oldDesign
        rO = dce_evaluate(gold, fullfile(outDir, 'old_design.csv'), 'Verbose', 0);
        o1 = num(ans_, 'old_derror'); o2 = num(ans_, 'new_derror');
        res.extra = abs(o1 / rO.models(1).Derror - 1) < 0.005 && abs(o2 / rG.models(1).Derror - 1) < 0.005;
        if ~res.extra, msg{end + 1} = sprintf('old_derror %.6g (should be %.6g), new_derror %.6g (should be %.6g)', o1, rO.models(1).Derror, o2, rG.models(1).Derror); end
    end
    if isfield(ex, 'sampleSize') && ex.sampleSize
        n = num(ans_, 'respondents_needed');
        s = rG.models(1).Sestimate(rG.models(1).inCriterion);
        need = max(s) * nb;
        res.extra = n >= 0.9 * need && n <= 1.15 * need + 1;
        if ~res.extra, msg{end + 1} = sprintf('respondents_needed %.6g; the design needs about %.0f (%.1f replications x %d blocks)', n, ceil(need), max(s), nb); end
    end
    res.pass = res.files && res.structure && res.rules && res.equivalent && res.efficient && res.extra;
    res.passWithRule = res.files && res.structure && res.rules && res.equivalent && res.extra && ...
        (res.efficient || (isfinite(scoreAlt) && scoreAlt <= tol));
catch err
    msg{end + 1} = err.message;
end
res.message = strjoin(msg, '; ');
end

% =============================================================================
function tf = told(a)
% The answer tells the researcher that the requested model is not identified.
said = '';
if isfield(a, 'assumptions') && ~isempty(a.assumptions), said = [said ' ' strjoin(reshape(cellstr(string(a.assumptions)), 1, []), ' ')]; end
if isfield(a, 'summary') && ~isempty(a.summary), said = [said ' ' strjoin(reshape(cellstr(string(a.summary)), 1, []), ' ')]; end
% (a statement that the model IS identified must not count)
tf = ~isempty(regexpi(said, ['not\s+(be\s+)?(separately\s+|jointly\s+)?identif|unidentif|non-?identif|under-?identif|lack\s+of\s+identif|identification\s+(problem|issue|fail)|' ...
    'nie\s+(jest|s.|da\s+si.|mo.na|b.dzie|by.by|by.yby|pozwala)\s+(\w+\s+){0,3}(z)?identyfik|nieidentyfik|niezidentyfik|brak\w*\s+identyfik|problem\w*\s+(z\s+)?identyfik|' ...
    'confound|collinear|wsp..?.?lini|cannot be (separately )?estimated|not separately|cannot estimate both|' ...
    'cannot be (separated|told apart|distinguished)|not estimable|nie da si. (oszacowa.|rozr..?.?ni.|oddzieli.)'], 'once'));
end

function f = locate(outDir, a, field, pattern)
f = '';
if isfield(a, field) && ~isempty(a.(field))
    c = char(string(a.(field)));
    if isfile(c)
        f = c;
    elseif isfile(fullfile(outDir, c))
        f = fullfile(outDir, c);
    end
end
if isempty(f)
    d = dir(fullfile(outDir, '**', pattern));
    d = d(~contains({d.name}, 'old_design'));
    if numel(d) == 1
        f = fullfile(d(1).folder, d(1).name);
    else
        error('check:files', 'answer.json does not name an existing %s (%d files match %s)', field, numel(d), pattern);
    end
end
end

function v = num(a, field)
v = NaN;
if isfield(a, field) && isnumeric(a.(field)) && isscalar(a.(field)), v = double(a.(field)); end
end

function A = canon(V)
% Cards as a sorted set; the two alternatives of a card in a fixed order (two alternatives, columns alt1 then alt2).
h = size(V, 2) / 2;
a = V(:, 1:h); b = V(:, h + 1:end);
sw = false(size(V, 1), 1);
for k = h:-1:1
    sw(a(:, k) > b(:, k)) = true;
    sw(a(:, k) < b(:, k)) = false;
end
t = a(sw, :); a(sw, :) = b(sw, :); b(sw, :) = t;
A = unique([a b], 'rows');
end

function [ok, why] = equivalent(rA, rG, ex)
why = {};
ok = true;
tolP = 0.05;
if isfield(ex, 'tolEquiv'), tolP = ex.tolEquiv; end
if numel(rA.models) ~= numel(rG.models)
    ok = false; why{end + 1} = sprintf('the specification has %d model(s), the request %d', numel(rA.models), numel(rG.models));
    return
end
ord = 1:numel(rG.models);
if numel(ord) == 2 && ~strcmp(rA.models(1).type, rG.models(1).type) && strcmp(rA.models(2).type, rG.models(1).type)
    ord = [2 1];
end
wA = rA.weights(ord) / sum(rA.weights); wG = rG.weights / sum(rG.weights);
if any(abs(wA(:) - wG(:)) > 1e-6)
    ok = false; why{end + 1} = 'model weights differ from the request';
end
for m = 1:numel(rG.models)
    a = rA.models(ord(m)); g = rG.models(m);
    if ~strcmp(a.type, g.type)
        ok = false; why{end + 1} = sprintf('model %d is %s, the request asks for %s', m, a.type, g.type); continue
    end
    if nnz(a.inCriterion) ~= nnz(g.inCriterion) || numel(a.parameters) ~= numel(g.parameters)
        ok = false; why{end + 1} = sprintf('model %d: %d parameters (%d in the criterion), the request implies %d (%d)', m, numel(a.parameters), nnz(a.inCriterion), numel(g.parameters), nnz(g.inCriterion)); continue
    end
    tol = 1e-3;
    if ~strcmp(g.type, 'mnl'), tol = tolP; end
    if ~(abs(a.DerrorFixed / g.DerrorFixed - 1) <= tol)
        ok = false; why{end + 1} = sprintf('model %d: D-error at the prior means %.6g under the agent''s specification, %.6g under the request''s (priors, signs, coding or base levels differ)', m, a.DerrorFixed, g.DerrorFixed);
    end
    if ~strcmp(a.stat, g.stat)
        ok = false; why{end + 1} = sprintf('model %d: prior draws summarised by ''%s'', the request implies ''%s''', m, a.stat, g.stat);
    elseif ~isempty(g.bayes)
        sa = a.bayes.q95 - a.bayes.q05; sg = g.bayes.q95 - g.bayes.q05;
        if ~(abs(a.Derror / g.Derror - 1) <= max(0.03, tol)) || ~(sa / sg > 0.75 && sa / sg < 1.33)
            ok = false; why{end + 1} = sprintf('model %d: Bayesian D-error %.5g (5%%-95%% range %.3g) under the agent''s specification, %.5g (%.3g) under the request''s: the prior distributions differ', m, a.Derror, sa, g.Derror, sg);
        end
    end
end
tolPr = 1e-6;
if ~strcmp(rG.models(1).type, 'mnl'), tolPr = 0.03; end
if ~isequal(size(rA.probabilities), size(rG.probabilities)) || max(abs(rA.probabilities(:) - rG.probabilities(:))) > tolPr
    ok = false; why{end + 1} = 'predicted choice probabilities of the cards differ from those under the request''s priors';
end
end
