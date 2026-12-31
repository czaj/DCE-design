function T = grade_ai_run(runDir, refDir, outFile)
%GRADE_AI_RUN Grade a whole run of the AI tasks.
%
%   T = GRADE_AI_RUN(runDir, refDir) applies check_ai_task to every task of
%   tasks.json; runDir holds one folder per task id with what the agent wrote,
%   refDir the reference results of make_ai_refs. T has one row per task with
%   the outcome of every check and a message for what failed. Pass scores the
%   request as written; PassWithRule also accepts a design that fails only
%   because it keeps a rule that was not asked for (see check_ai_task).
%   GRADE_AI_RUN(runDir, refDir, outFile) also writes T as CSV.

here = fileparts(mfilename('fullpath'));
tasks = jsondecode(fileread(fullfile(here, 'tasks.json')));
if ~iscell(tasks), tasks = num2cell(tasks); end
n = numel(tasks);
T = table('Size', [n 12], 'VariableTypes', {'string', 'string', 'logical', 'logical', 'logical', 'logical', 'logical', 'logical', 'logical', 'logical', 'logical', 'string'}, ...
    'VariableNames', {'Id', 'Trap', 'Pass', 'PassWithRule', 'KeepsExtraRule', 'Files', 'Structure', 'Rules', 'Equivalent', 'Efficient', 'Extra', 'Message'});
for i = 1:n
    t = tasks{i};
    r = check_ai_task(t, fullfile(runDir, t.id), refDir);
    T(i, :) = {string(t.id), string(t.trap), r.pass, r.pass || r.passWithRule, r.keepsExtraRule, r.files, r.structure, r.rules, r.equivalent, r.efficient, r.extra, string(r.message)};
    fprintf('%-26s %s  %s\n', t.id, pick(r.pass, 'PASS', pick(r.passWithRule, 'RULE', 'FAIL')), r.message);
end
fprintf('\n%d of %d tasks passed as requested; %d when a design that keeps the extra rule is compared with a reference that keeps it too.\n', nnz(T.Pass), n, nnz(T.PassWithRule));
if nargin > 2 && ~isempty(outFile)
    writetable(T, outFile);
    d = dir(outFile);
    fprintf('Results saved to: %s\n', fullfile(d(1).folder, d(1).name));
end
end

function v = pick(c, a, b)
if c, v = a; else, v = b; end
end
