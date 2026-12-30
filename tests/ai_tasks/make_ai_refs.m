function make_ai_refs(refDir, ids)
%MAKE_AI_REFS Reference results for the tasks of tests/ai_tasks/tasks.json.
%
%   MAKE_AI_REFS(refDir) generates, for every task, a design from the gold
%   specification with the default settings and stores what check_ai_task
%   compares an agent's design with: ref_<id>.mat (criteria of the reference
%   design under the gold specification, or the list of cards of a full
%   factorial) and ref_<id>_design.csv. For the task that starts from an old
%   design it also writes old_design.csv, which the harness copies into the
%   agent's folder. MAKE_AI_REFS(refDir, ids) does so for the tasks named.
%   Existing files are kept.

here = fileparts(mfilename('fullpath'));
tasks = jsondecode(fileread(fullfile(here, 'tasks.json')));
if ~iscell(tasks), tasks = num2cell(tasks); end
if ~isfolder(refDir), mkdir(refDir); end
for i = 1:numel(tasks)
    t = tasks{i};
    if nargin > 1 && ~any(strcmp(t.id, ids)), continue; end
    out = fullfile(refDir, ['ref_' t.id '.mat']);
    if isfile(out), continue; end
    ex = t.expect;
    tic;
    try
        if isfield(ex, 'goldFromNgene') && ex.goldFromNgene
            tmp = [tempname '.ngs'];
            fid = fopen(tmp, 'w'); fprintf(fid, '%s', t.ngene); fclose(fid);
            gold = dce_ngene(tmp);
            delete(tmp);
            if isfield(gold, 'source'), gold = rmfield(gold, 'source'); end
        else
            gold = t.gold;
        end
        switch ex.kind
            case 'unidentified'
                note = 'no reference: the request cannot be estimated as stated'; %#ok<NASGU>
                save(out, 'note');
            case 'infeasible'
                try
                    dce_design(gold, 'Verbose', 0);
                    error('ref:feasible', 'the toolbox found a design for a task that should be infeasible');
                catch err
                    if ~strcmp(err.identifier, 'dce:search:infeasible'), rethrow(err); end
                end
                note = err.message; %#ok<NASGU>
                save(out, 'note');
            case 'full'
                r = dce_design(gold, 'Verbose', 0);
                V = r.design{:, 3:end}; %#ok<NASGU>
                save(out, 'V');
            case 'orthogonal'
                r = dce_design(gold, 'Verbose', 0);
                rows = r.rows; %#ok<NASGU>
                writetable(r.design, fullfile(refDir, ['ref_' t.id '_design.csv']));
                save(out, 'rows');
            otherwise
                r = dce_design(gold, 'Verbose', 0);
                writetable(r.design, fullfile(refDir, ['ref_' t.id '_design.csv']));
                ge = gold;
                if ~(isfield(ex, 'strictBalance') && ex.strictBalance)
                    ge.balance = 'none';
                    if isfield(ge, 'frequency'), ge = rmfield(ge, 'frequency'); end
                end
                e = dce_evaluate(ge, r.design, 'Verbose', 0);
                crit = [e.models.criterion]; %#ok<NASGU>
                seconds = r.search.seconds; %#ok<NASGU>
                save(out, 'crit', 'seconds');
                if isfield(ex, 'altReject')
                    % reference for designs that also keep a rule of good practice which the request does not state
                    ga = gold;
                    if ~isfield(ga, 'reject'), ga.reject = {}; end
                    ga.reject = [reshape(cellstr(ga.reject), 1, []) reshape(cellstr(ex.altReject), 1, [])];
                    ra = dce_design(ga, 'Verbose', 0);
                    ea = dce_evaluate(ge, ra.design, 'Verbose', 0);
                    critAlt = [ea.models.criterion]; %#ok<NASGU>
                    save(out, 'critAlt', '-append');
                end
                if isfield(ex, 'oldDesign') && ex.oldDesign
                    old = gold;
                    old.model.priors = struct('b_q', 0.4, 'b_access', 0.25, 'b_cost', -0.05, 'asc_sq', 0.1);
                    ro = dce_design(old, 'Verbose', 0, 'Seed', 5, 'Kicks', 0, 'Restarts', 1);
                    writetable(ro.design, fullfile(refDir, 'old_design.csv'));
                end
        end
        fprintf('REF %-24s ok   %.0f s\n', t.id, toc);
    catch err
        fprintf('REF %-24s FAILED %s: %s\n', t.id, err.identifier, err.message);
    end
end
end
