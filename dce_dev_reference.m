function dce_dev_reference(varargin)
%DCE_DEV_REFERENCE Developer tool: reference numbers for the Python package.
%
%   DCE_DEV_REFERENCE() reads the corpus of specifications
%       tests/reference/corpus.json   (written by tests/reference/make_corpus.py),
%       tests/ai_tasks/tasks.json     (the gold specifications),
%       examples/pilot.json
%   and writes, for the tests of the Python package in python/,
%       tests/reference/cases/<id>.json    how the specification is read and compiled, which
%                                          choice tasks its rules allow, regressors, and the full
%                                          evaluation of reference designs (with the draws used)
%       tests/reference/designs/<id>.json  the reference design made by dce_design (kept from
%                                          run to run: delete the file to search again)
%       tests/reference/errors.json        identifier and message for invalid specifications
%       tests/reference/INDEX.json         versions, list of cases, probes of MATLAB functions
%
%   Options (name-value):
%     'Only'    regular expression; only the cases whose id matches are written
%     'Search'  false: do not search for reference designs that are missing (fast)
%     'Fresh'   false: keep case files that exist (to continue an interrupted run)
%     'Out'     folder instead of tests/reference
%
%   This is not part of the toolbox for users. It lives in the root folder
%   because functions in private/ can be called only from there. In the files,
%   arrays are objects {size, data} with the data in MATLAB's column order, and
%   indices are 1-based, as in MATLAB; python/tests/reference.py converts them.
%   See python/PLAN.md, section "Reference numbers".

here = fileparts(mfilename('fullpath'));
p = struct('Out', fullfile(here, 'tests', 'reference'), 'Only', '', 'Search', true, 'Fresh', true);
% Printed warnings are part of what is recorded. Without the stack: it holds paths of this computer.
backtraceWas = warning('off', 'backtrace');
restoreBacktrace = onCleanup(@() warning(backtraceWas)); %#ok<NASGU>
names = fieldnames(p);
if mod(numel(varargin), 2) ~= 0
    error('dce:options:pairs', 'Options must be name-value pairs.');
end
for i = 1:2:numel(varargin)
    hit = find(strcmpi(char(varargin{i}), names));
    if isempty(hit)
        error('dce:options:unknown', 'Unknown option ''%s''.', char(varargin{i}));
    end
    p.(names{hit}) = varargin{i + 1};
end
for f = {'cases', 'designs'}
    if ~isfolder(fullfile(p.Out, f{1})), mkdir(fullfile(p.Out, f{1})); end
end

% ---- the corpus ---------------------------------------------------------------------
corpus = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'corpus.json')));
cases = aslist(corpus.cases);
for i = 1:numel(cases)
    cases{i}.origin = 'tests/reference/corpus.json';
end
c = struct('id', 'example_pilot', 'about', 'the specification of examples/pilot.json', 'origin', 'examples/pilot.json');
c.spec = jsondecode(fileread(fullfile(here, 'examples', 'pilot.json')));
cases{end + 1} = c;
tasks = aslist(jsondecode(fileread(fullfile(here, 'tests', 'ai_tasks', 'tasks.json'))));
for i = 1:numel(tasks)
    t = tasks{i};
    c = struct('id', ['task_' t.id], 'about', t.trap, 'origin', 'tests/ai_tasks/tasks.json');
    if isfield(t.expect, 'goldFromNgene') && t.expect.goldFromNgene
        tmp = [tempname '.ngs'];
        fid = fopen(tmp, 'w'); fprintf(fid, '%s', t.ngene); fclose(fid);
        g = dce_ngene(tmp);
        delete(tmp);
        if isfield(g, 'source'), g = rmfield(g, 'source'); end
        c.spec = g;
        c.ngene = t.ngene;
    else
        c.spec = t.gold;
    end
    c.search = struct();            % the default effort, as an agent would get it
    c.designs = {'search', 'random'};
    cases{end + 1} = c; %#ok<AGROW>
end
ids = cellfun(@(c) c.id, cases, 'UniformOutput', false);

% ---- cases ----------------------------------------------------------------------------
failed = 0;
for i = 1:numel(cases)
    if ~isempty(p.Only) && isempty(regexp(cases{i}.id, p.Only, 'once'))
        continue
    end
    t0 = tic;
    try
        did = oneCase(cases{i}, p);
        if did
            fprintf('REF %-28s ok      %6.1f s\n', cases{i}.id, toc(t0));
        end
    catch err
        failed = failed + 1;
        fprintf('REF %-28s FAILED  %s: %s\n', cases{i}.id, err.identifier, err.message);
        for q = 1:min(3, numel(err.stack))
            fprintf('      at %s, line %d\n', err.stack(q).name, err.stack(q).line);
        end
    end
end

% ---- errors ---------------------------------------------------------------------------
list = aslist(corpus.errors);
recs = cell(1, numel(list));
for i = 1:numel(list)
    e = list{i};
    rec = struct('id', e.id, 'call', e.call, 'identifier', '', 'message', '');
    try
        switch e.call
            case 'check'
                info = dce_check(e.spec); %#ok<NASGU>
            case 'evaluate'
                a = {};
                if isfield(e, 'blocks'), a = {'Blocks', e.blocks}; end
                r = dce_evaluate(e.spec, e.design, 'Verbose', 0, a{:}); %#ok<NASGU>
        end
    catch err
        rec.identifier = err.identifier;
        rec.message = err.message;
    end
    recs{i} = rec;
end
writeJson(fullfile(p.Out, 'errors.json'), recs, false);
fprintf('REF %d error cases written\n', numel(recs));

% ---- sections added by work packages of the Python port -----------------------------------
% One call per line, each to a local function of its own at the end of this file that
% writes into a folder of its own under tests/reference (see python/PLAN.md, section 6).
refA2(p, here);                 % M6-A2, identification check: a2/identify.json, a2/rref.json ('Only', '^a2_identify$' runs it alone)
refP1(cases, p);            % M3-P1, panel information: tests/reference/p1
refP2(p);       % M3-P2: importance sampling of the panel mixed logit (tests/reference/p2; alone with 'Only', '^p2$')
if isempty(p.Only) || ~isempty(regexp('f1', p.Only, 'once')), refFull(p); end      % M4-F1: dce_full, tests/reference/f1
if isempty(p.Only) || ~isempty(regexp('b1_blocking', p.Only, 'once')), refB1Blocking(p, here); end   % M1-B1: tests/reference/b1
if isempty(p.Only) || ~isempty(regexp('d1_draws', p.Only, 'once')), d1Reference(here, p, cases); end    % M2-D1: draws, tests/reference/d1
adviceReference(p, cases);          % M6-A1: tests/reference/a1/advice.json; alone with 'Only', '^a1_'
o1Reference(cases, p);          % report and export (M1-O1); 'Only', '^o1:' writes this folder alone
refNgene(here, p);          % M5-N1: Ngene scripts, tests/reference/n1 ('Only' empty or matching n1_ngene)
if isempty(p.Only) || ~isempty(regexp('#s1', p.Only, 'once')), refS1(p, cases); end    % M1-S1; alone: 'Only', '^#s1$'
refR1(p);                           % M3-R1, cross-sectional mixed logit: tests/reference/r1
simReference(cases, p);         % M6-S1, dce_simulate: tests/reference/sim; alone with dce_dev_reference('Only', '^sim$')
if isempty(p.Only) || ~isempty(regexp('s3', p.Only, 'once')), refS3(p); end     % M1-S3: tests/reference/s3 (alone: 'Only', '^s3$')
refS2(p);       % M1-S2: dd_critgrad and dd_localsearch (folder s2; alone with 'Only', '^s2$')
if isempty(p.Only) || ~isempty(regexp('orth', p.Only, 'once')), refOrth(p); end     % M4-O1: dce_orthogonal and dd_oa, tests/reference/orth; alone: 'Only', '^orth$'
refNgd(here, p);                % M5-N2, reader of Ngene design files: tests/reference/ngd; alone with 'Only', '^ngd_reader$'
refL1(p);       % M3-L1: Laplace surrogate of panel models (folder l1; alone with 'Only', '^l1$')
refS4(p);       % M1-S4: dd_search and dce_design (folder s4; alone with 'Only', '^s4', one part with 'Only', 's4:design')
if isempty(p.Only) || ~isempty(regexp('o2', p.Only, 'once')), refO2(cases, p); end    % M1-O2: dce_cli, tests/reference/o2 (alone: 'Only', '^o2$')
refL2(p);       % M3-L2: the panel stages of dce_design and dd_panelpolish (folder l2; alone with 'Only', '^l2', one part with 'Only', 'l2:stages')
refT1(p);       % M1-T1: references of the AI tasks and verdicts of check_ai_task (folder t1; parts 'Only', 't1:refs' and 'Only', 't1:checker')
refM7c(here, p);                % M7-C: the noise figure and the mixed logit in dce_simulate (folder m7c; alone with 'Only', '^m7c', one part with 'Only', 'm7c:mxl')
refM7d(here, p);                % M7-D: correlated priors and dce_update (folder m7d; alone with 'Only', '^m7d', one part with 'Only', 'm7d:update')
refM7B(p);      % M7-B: C-error, S-error, wtp, a criterion per model (folder m7b; alone with 'Only', '^m7b', one part with 'Only', 'm7b:design')
refInt(here, p);                % M7-B, M7-C and M7-D together (folder int; alone with 'Only', '^int', one part with 'Only', 'int:cov')
refMxl(cases, p, here);         % the mixed logit check (folder mxl; alone with 'Only', '^mxl', one part with 'Only', 'mxl:guard')

% ---- index and probes -------------------------------------------------------------------
idx = struct('toolbox', dd_version(), 'matlab', version);
idx.written = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
idx.cases = ids;
pr = struct();
rs = RandStream('mt19937ar', 'Seed', 4711);
pr.rand4711 = arr(rand(rs, 3, 2));
rs = RandStream('mt19937ar', 'Seed', 4711);
pr.randi4711 = arr(randi(rs, 7, 8, 1));
rs = RandStream('mt19937ar', 'Seed', 12345);
pr.randi12345 = arr(randi(rs, 2^20, 5, 1));
nums = [0.3, -0.012, 24, 1e-5, 0.0006, 1e6, 1e10, 123456789012, 1.5e-7, 100, 1e21, -3.912023005428146, ...
    0.1, 1e15, 1e16, 123456.789, 5.551115123125783e-17, 1e-4, 0.5, 2.5e-5, 0.045, 1/3, 100000.5, 0.1 + 0.2, pi * 1e10];
pr.numbers = arr(nums);
pr.jsonencode = arrayfun(@(v) jsonencode(v), nums, 'UniformOutput', false);
pr.num2str = arrayfun(@(v) num2str(v), nums, 'UniformOutput', false);
pr.mat2str = arrayfun(@(v) mat2str(v), nums, 'UniformOutput', false);
pr.sprintf_g = arrayfun(@(v) sprintf('%g', v), nums, 'UniformOutput', false);
vecs = {[0 1 2], [0.5 20 120], [-1 10], [20 40 80 120], [0.1 0.25 0.5], [1000000 2000000 3000000], [0.001 0.002], ...
    [0.8 1 1.2 1.4 1.6 1.8], [1 2.5 3], [0 1], [25 30 35 40 45 50 55 70], [-0.3 -0.2 -0.1 0 0.1], [1.5 2 2.5 3]};
pr.vectors = cellfun(@arr, vecs, 'UniformOutput', false);
pr.vectorNum2str = cellfun(@(v) num2str(v), vecs, 'UniformOutput', false);
pr.vectorMat2str = cellfun(@(v) mat2str(v), vecs, 'UniformOutput', false);
pr.columnMat2str = cellfun(@(v) mat2str(v'), vecs, 'UniformOutput', false);
idx.probes = pr;
writeJson(fullfile(p.Out, 'INDEX.json'), idx, true);
if failed > 0
    error('dce:dev:failed', '%d case(s) failed; see the lines marked FAILED.', failed);
end
end

% =============================================================================
function did = oneCase(c, p)
file = fullfile(p.Out, 'cases', [c.id '.json']);
did = false;
if ~p.Fresh && isfile(file)
    return
end
did = true;
spec = c.spec;
out = struct('id', c.id, 'about', c.about, 'origin', c.origin, 'toolbox', dd_version(), 'matlab', version);
out.spec = spec;
if isfield(c, 'ngene'), out.ngene = c.ngene; end
kind = 'efficient';
if isfield(spec, 'type') && ~isempty(spec.type)
    kind = lower(char(spec.type));
end
out.kind = kind;

% what dce_check says
try
    out.check = checkOut(dce_check(spec));
catch err
    out.check = struct('error', errOut(err));
end

% the compiled specification (for other design types: compiled as dce_check does)
specC = spec;
if ~strcmp(kind, 'efficient')
    rowsGiven = isfield(spec, 'rows') && ~isempty(spec.rows);
    if ~rowsGiven || ~strcmp(kind, 'full')
        specC.rows = 1e6;
    end
    specC.balance = 'none';
    for f = {'frequency', 'blocks'}
        if isfield(specC, f{1}), specC = rmfield(specC, f{1}); end
    end
end
out.compiledFrom = specC;
try
    C = dd_compile(specC);
catch err
    out.compiled = struct('error', errOut(err));
    writeJson(file, out, true);
    return
end
out.compiled = compiledOut(C);

% choice tasks: all of them when they are few, otherwise a sample
K = C.K;
complete = prod(C.L) <= 2500;
if K == 1
    Dt = (1:C.L(1))';
elseif complete
    g = cell(1, K);
    for k = 1:K
        g{k} = 1:C.L(k);
    end
    [g{:}] = ndgrid(g{:});
    Dt = cell2mat(cellfun(@(v) v(:), g, 'UniformOutput', false));
else
    rs = RandStream('mt19937ar', 'Seed', 20261231);
    Dt = zeros(600, K);
    for k = 1:K
        Dt(:, k) = randi(rs, C.L(k), 600, 1);
    end
end
[ok, why] = dd_rowok(C, Dt);
dup = dd_dups(C, Dt);
if ~isequal(ok, why == 0)
    error('dce:dev:why', 'dd_rowok: a task that is not allowed has no rule that excludes it.');
end
nx = min(size(Dt, 1), 24);
tk = struct('complete', complete, 'nX', nx, 'n', size(Dt, 1));
if ~complete
    tk.D = arr(Dt);             % a complete list is all tasks in the order of ndgrid: the first column varies fastest
end
tk.why = arr(why);              % 0: the task is allowed; otherwise the first rule that excludes it (see dd_rowok)
tk.dup = arr(find(dup));        % tasks that repeat an earlier task of the list (also as a mirror image)
Cf = C;
for m = 1:C.M
    Cf.model(m).stat = 'fixed';
end
DR0 = dd_draws(Cf, 1, 4, 1, 'halton', 0, 0);
tk.X = cell(1, C.M);
tk.rowinfo = cell(1, C.M);
for m = 1:C.M
    X = dd_X(C.model(m), Dt(1:nx, :));
    tk.X{m} = arr(X);
    if strcmp(C.model(m).type, 'mnl')
        tk.rowinfo{m} = arr(dd_rowinfo(Cf.model(m), X, DR0(m)));
    end
end
out.tasks = tk;

s = struct();
try
    [msg, stop] = dd_identify(C);
    s.msg = msg(:)';
    s.stop = stop(:)';
catch err
    s.error = errOut(err);
end
out.identify = s;
if strcmp(kind, 'efficient')
    s = struct();
    try
        s.rare = dd_precheck(C, false);
    catch err
        s.error = errOut(err);
    end
    out.precheck = s;
end

% options of the evaluation: few draws for models that are simulated, so that the draws fit in the file
eo = struct();
if isfield(c, 'evaluate')
    eo = c.evaluate;
elseif any(~strcmp({C.model.type}, 'mnl')) || any([C.model.isBayes] & ~strcmp({C.model.stat}, 'fixed'))
    eo = struct('EvalBayesDraws', 64, 'EvalRandomDraws', 64, 'EvalPanelRespondents', 100, 'PanelIntegration', 'prior');
end
out.evaluate = eo;
evalArgs = nv(eo);

% designs
tags = {'search', 'random', 'raw'};
if isfield(c, 'designs')
    tags = reshape(cellstr(c.designs), 1, []);
end
if ~strcmp(kind, 'efficient')
    tags = {'search'};
end
out.designs = {};
shown = [];
shownTag = '';
for it = 1:numel(tags)
    dz = struct('tag', tags{it});
    switch tags{it}
        case 'search'
            g = searchDesign(c, spec, p, strcmp(kind, 'efficient'));
            if isempty(g), continue; end
            if isfield(g, 'error')
                dz.error = g.error;
                out.designs{end + 1} = dz;
                continue
            end
            V = unarr(g.values);
            y = unarr(g.blocks);
            if max(y) < 2, y = []; end
            dz.madeBy = rmfield(g, intersect(fieldnames(g), {'values', 'blocks'}));
        case 'random'
            good = find(ok & ~dup);
            if isempty(good), continue; end
            rs = RandStream('mt19937ar', 'Seed', 7);
            pick = good(randperm(rs, numel(good), min(C.S, numel(good))));
            pick = pick(mod(0:C.S - 1, numel(pick)) + 1);
            [V, y] = valuesOf(C, Dt(pick, :));
        case 'raw'
            rs = RandStream('mt19937ar', 'Seed', 11);
            D = zeros(C.S, K);
            for k = 1:K
                D(:, k) = randi(rs, C.L(k), C.S, 1);
            end
            [V, y] = valuesOf(C, D);
    end
    dz.values = arr(V);
    dz.blocks = arr(y);
    args = evalArgs;
    if ~isempty(y), args = [{'Blocks', y} args]; end %#ok<AGROW>
    try
        r = dce_evaluate(spec, V, 'Verbose', 0, args{:});
    catch err
        dz.error = errOut(err);
        out.designs{end + 1} = dz;
        continue
    end
    dz.result = resultOut(r);
    [dz, dr] = extras(dz, spec, V, y, evalArgs, r, strcmp(tags{it}, tags{end}));
    if ~isempty(dr)
        % the draws do not depend on the design: they are written once for a case
        if isempty(shown)
            dz.draws = dr;
            shown = dr;
            shownTag = tags{it};
        elseif isequaln(dr, shown)
            dz.drawsOf = shownTag;
        else
            dz.draws = dr;
        end
    end
    out.designs{end + 1} = dz;
end
writeJson(file, out, true);
end

% =============================================================================
function [V, y] = valuesOf(C, D)
V = zeros(size(D));
for k = 1:C.K
    V(:, k) = C.LV{k}(D(:, k));
end
y = [];
if C.B > 1
    y = mod((0:size(D, 1) - 1)', C.B) + 1;
end
end

function g = searchDesign(c, spec, p, efficient)
% The design that dce_design makes for the case, from the file if it is there.
file = fullfile(p.Out, 'designs', [c.id '.json']);
g = [];
if ~isfile(file)
    if ~p.Search
        return
    end
    so = struct();
    if efficient
        so = struct('Restarts', 2, 'Kicks', 4);      % light effort: the cases are about evaluation
    end
    if isfield(c, 'search') && isstruct(c.search)
        so = c.search;
    end
    a = nv(so);
    t0 = tic;
    w = struct('options', so);
    try
        r = dce_design(spec, 'Verbose', 0, a{:});
        w.seconds = toc(t0);
        w.objective = r.objective;
        w.rows = r.rows;
        w.values = arr(r.design{:, 3:end});
        w.blocks = arr(r.blocks);
        w.criterion = arr([r.models.criterion]);
        w.Derror = arr([r.models.Derror]);
        sr = r.search;
        if isstruct(sr) && isfield(sr, 'candidates'), sr = rmfield(sr, 'candidates'); end
        try
            jsonencode(sr);
        catch
            sr = [];
        end
        w.search = sr;
        w.blocking = r.blocking;
        w.notes = r.notes(:)';
    catch err
        w.seconds = toc(t0);
        w.error = errOut(err);
    end
    writeJson(file, w, false);
end
g = jsondecode(fileread(file));
end

function [dz, s] = extras(dz, spec, V, y, evalArgs, r, last)
% What a test needs to follow the evaluation step by step: level indices,
% regressors and the draws that dd_measures used.
spec.rows = size(V, 1);
sizes = [];
if ~isempty(y)
    [~, ~, y] = unique(y);
    spec.blocks = max(y);
    sizes = accumarray(y, 1);
elseif isfield(spec, 'blocks')
    spec = rmfield(spec, 'blocks');
end
C = dd_compile(spec, true, sizes);
o = dd_options(C.spec, 'Verbose', 0, evalArgs{:});
D = dd_tolevels(C, V, 'The design');
dz.levels = arr(D);
dz.X = cell(1, C.M);
for m = 1:C.M
    dz.X{m} = arr(dd_X(C.model(m), D));
end
if ~isempty(y)
    try
        [~, ob] = dce_block(V, max(y), 'Evaluate', y, 'Verbose', false);
        jsonencode(ob, 'ConvertInfAndNaN', false);
        dz.blockingOfDceBlock = ob;
    catch err
        dz.blockingOfDceBlock = struct('error', errOut(err));
    end
end
s = [];
need = false(1, C.M);
for m = 1:C.M
    need(m) = ~(strcmp(C.model(m).type, 'mnl') && strcmp(C.model(m).stat, 'fixed'));
end
if ~any(need)
    return
end
% ---- the same draws as dd_measures (lines 11 to 34 there) ----
Cf = C;
for m = 1:C.M
    Cf.model(m).stat = 'fixed';
end
nIS = o.EvalPanelDraws * strcmp(o.PanelIntegration, 'importance');
DRf = dd_draws(Cf, 1, o.EvalRandomDraws, o.Seed + 1, o.DrawType, o.EvalPanelRespondents, nIS);
nB = repmat(o.EvalBayesDraws, 1, C.M);
for m = 1:C.M
    if strcmp(C.model(m).type, 'rppanel')
        nB(m) = min(nB(m), o.PanelBayesDraws);
    elseif strcmp(C.model(m).type, 'rp')
        nB(m) = min(nB(m), 4 * o.PanelBayesDraws);
    end
end
nSim = o.EvalPanelRespondents;
if any(nB > 1 & strcmp({C.model.type}, 'rppanel'))
    nSim = max(min(nSim, 2000), ceil(nSim / o.PanelBayesDraws));
end
DRe = dd_draws(C, nB, o.EvalRandomDraws, o.Seed + 1, o.DrawType, nSim, nIS);
s = struct('seed', o.Seed + 1, 'DrawType', o.DrawType, 'nIS', nIS, 'nSim', nSim);
s.nB = arr(nB);
s.PanelExactMax = o.PanelExactMax;
s.PanelBayesDraws = o.PanelBayesDraws;
s.fixed = cell(1, C.M);
s.bayes = cell(1, C.M);
imp = cell(1, C.M);
for m = 1:C.M
    if ~need(m), continue; end
    DRf(m).fill = true;
    DRe(m).fill = true;
    If = dd_designinfo(Cf, m, D, y, DRf(m), o);
    if ~isequaln(If, r.models(m).information)
        error('dce:dev:draws', 'The draws written by dce_dev_reference are not those of dd_measures; bring the function extras up to date.');
    end
    if nIS > 0 && strcmp(C.model(m).type, 'rppanel')
        continue                % the pools of importance sampling are too large for a file
    end
    s.fixed{m} = drawOut(DRf(m));
    if ~strcmp(C.model(m).stat, 'fixed')
        s.bayes{m} = drawOut(DRe(m));
    end
    if last && strcmp(C.model(m).type, 'rppanel')
        % importance sampling with a small pool of points, for a test of dd_panelis
        d = DRf(m);
        rz = RandStream('mt19937ar', 'Seed', 99);
        d.zIS = randn(rz, C.model(m).Pr, 1024, 2);
        d.nIS = 8;
        q = struct('nIS', d.nIS);
        q.zIS = arr(d.zIS);
        q.runs = {};
        for fill = [false true]
            d.fill = fill;
            [It, how, pdg] = dd_designinfo(Cf, m, D, y, d, o);
            w = struct('fill', fill, 'method', how, 'DerrorFixed', dd_crit(It, Cf.model(m), 'd'));
            w.information = arr(It);
            w.panelIntegration = pdgOut(pdg);
            q.runs{end + 1} = w;
        end
        imp{m} = q;
    end
end
if any(~cellfun(@isempty, imp))
    dz.importance = imp;
end
end

function s = drawOut(d)
s = struct('R', d.R, 'nIS', d.nIS, 'fill', d.fill);
s.B = arr(d.B);
s.Sg = arr(d.Sg);
s.eta = arr(d.eta);
s.etaSim = arr(d.etaSim);
s.uSim = arr(d.uSim);
end

function s = pdgOut(pdg)
s = pdg;
if isstruct(pdg) && isfield(pdg, 'drawsPerSetByBlock')
    s.drawsPerSetByBlock = arr(pdg.drawsPerSetByBlock);
end
end

% =============================================================================
function s = compiledOut(C)
s = struct();
for f = {'version', 'name', 'J', 'S', 'B', 'K', 'M', 'criterion', 'constantsIn', 'balance', 'panelUnit', 'unique', 'mirror', 'hash'}
    s.(f{1}) = C.(f{1});
end
for f = {'notes', 'altNames', 'colName', 'colAttr', 'attrNames', 'constantNames', 'rejectExpr', 'requireExpr'}
    s.(f{1}) = reshape(C.(f{1}), 1, []);
end
for f = {'colAlt', 'L', 'colIndex', 'scenCol', 'w', 'maxProb'}
    s.(f{1}) = arr(C.(f{1}));
end
for f = {'levels', 'lo', 'hi'}
    s.(f{1}) = cellfun(@arr, C.(f{1}), 'UniformOutput', false);
end
s.fixed = C.fixed;
s.base = C.base;
s.labels = C.labels;
s.globalLevels = structfun(@arr, C.globalLevels, 'UniformOutput', false);
s.lincols = arr(dd_lincols(C));
s.mirrorPairs = cell(1, numel(C.mirrorPairs));
for i = 1:numel(C.mirrorPairs)
    q = struct();
    q.ka = arr(C.mirrorPairs(i).ka);
    q.kb = arr(C.mirrorPairs(i).kb);
    s.mirrorPairs{i} = q;
end
s.dom = cell(1, numel(C.dom));
for i = 1:numel(C.dom)
    d = C.dom(i);
    q = struct('a', d.a, 'b', d.b);
    for f = {'ka', 'kb', 'va', 'vb', 'comp'}
        q.(f{1}) = arr(d.(f{1}));
    end
    q.ua = cellfun(@arr, d.ua, 'UniformOutput', false);
    q.ub = cellfun(@arr, d.ub, 'UniformOutput', false);
    s.dom{i} = q;
end
s.model = cell(1, C.M);
for m = 1:C.M
    Mm = C.model(m);
    q = struct();
    for f = {'name', 'type', 'J', 'P', 'T', 'Pr', 'Pt', 'Peff', 'isBayes', 'stat', 'exMode'}
        q.(f{1}) = Mm.(f{1});
    end
    for f = {'parNames', 'parBase', 'thNames', 'thBase', 'zeroPrior', 'zeroPriorLn'}
        q.(f{1}) = reshape(Mm.(f{1}), 1, []);
    end
    for f = {'tAlt', 'tPar', 'tConst', 'tNF', 'tCol', 'b0', 'bdist', 'ba', 'bb', 'rdist', 'rsign', 's0', 'sdist', 'sa', 'sb', 'ridx', 'eff', 'xs'}
        q.(f{1}) = arr(Mm.(f{1}));
    end
    q.beta0 = arr(dd_beta0(Mm));
    q.tTab = cell(1, Mm.T);
    for t = 1:Mm.T
        q.tTab{t} = cellfun(@arr, Mm.tTab(t, :), 'UniformOutput', false);
    end
    q.colTerms = cellfun(@arr, Mm.colTerms, 'UniformOutput', false);
    q.reg = cell(1, numel(Mm.reg));
    for i = 1:numel(Mm.reg)
        g = Mm.reg(i);
        w = struct('name', g.name, 'coding', g.coding, 'attr', g.attr, 'inline', g.inline);
        w.idx = arr(g.idx);
        w.nb = arr(g.nb);
        q.reg{i} = w;
    end
    [lo, hi, nm] = dd_regrange(C, Mm);
    q.regrange = struct('lo', arr(lo), 'hi', arr(hi));
    q.regrange.names = reshape(nm, 1, []);
    s.model{m} = q;
end
end

function s = checkOut(info)
s = struct('name', info.name, 'rows', info.rows, 'blocks', info.blocks, 'feasibleShare', info.feasibleShare, 'specHash', info.specHash);
s.alternatives = reshape(info.alternatives, 1, []);
s.columns = reshape(num2cell(table2struct(info.columns)), 1, []);
for f = {'fixed', 'reject', 'require', 'dominancePairs', 'notes'}
    s.(f{1}) = reshape(info.(f{1}), 1, []);
end
s.models = cell(1, numel(info.models));
for m = 1:numel(info.models)
    mm = info.models{m};
    q = struct('name', mm.name, 'type', mm.type, 'stat', mm.stat, 'weight', mm.weight);
    q.coefficients = reshape(num2cell(table2struct(mm.coefficients)), 1, []);
    q.reading = reshape(mm.reading, 1, []);
    s.models{m} = q;
end
s.advice = adviceOut(info.advice);
end

function a = adviceOut(adv)
a = {};
if isstruct(adv)
    a = reshape(num2cell(adv), 1, []);
end
end

function s = resultOut(r)
s = struct('name', r.name, 'toolbox', r.toolbox, 'specHash', r.specHash, 'seed', r.seed, 'rows', r.rows, ...
    'criterion', r.criterion, 'objective', r.objective, 'utilityBalance', r.utilityBalance);
s.columns = reshape(r.columns, 1, []);
s.alternatives = reshape(r.alternatives, 1, []);
s.tableNames = r.design.Properties.VariableNames;
for f = {'levels', 'blocks', 'weights', 'probabilities', 'meanShare', 'maxProbability', 'levelCounts', 'correlations'}
    s.(f{1}) = arr(r.(f{1}));
end
ch = r.checks;
q = struct('constraintsOK', ch.constraintsOK, 'frequenciesOK', ch.frequenciesOK, 'identified', ch.identified);
q.violations = arr(ch.violations);
q.duplicateTasks = arr(ch.duplicateTasks);
q.violationRules = reshape(ch.violationRules, 1, []);
s.checks = q;
s.models = cell(1, numel(r.models));
for m = 1:numel(r.models)
    mm = r.models(m);
    q = struct('name', mm.name, 'type', mm.type, 'method', mm.method, 'stat', mm.stat, 'identified', mm.identified, ...
        'DerrorFixed', mm.DerrorFixed, 'AerrorFixed', mm.AerrorFixed, 'Derror', mm.Derror, 'Aerror', mm.Aerror, 'criterion', mm.criterion);
    q.parameters = reshape(mm.parameters, 1, []);
    for f = {'prior', 'inCriterion', 'information', 'avc', 'se', 'tRatio', 'Sestimate'}
        q.(f{1}) = arr(mm.(f{1}));
    end
    q.bayes = mm.bayes;
    q.panelIntegration = pdgOut(mm.panelIntegration);
    s.models{m} = q;
end
s.sampleSize = {};
if isstruct(r.sampleSize)
    s.sampleSize = reshape(num2cell(r.sampleSize), 1, []);
end
s.notes = reshape(r.notes, 1, []);
s.advice = adviceOut(r.advice);
s.spec = r.spec;
end

% =============================================================================
function a = arr(x)
% An array with its size, so that a reader can tell a scalar, a row, a column
% and an empty array apart. Data in column order.
a = struct('size', size(x), 'data', reshape(x, 1, []));
end

function x = unarr(a)
x = reshape(a.data, reshape(a.size, 1, []));
end

function c = aslist(x)
% jsondecode returns a struct array when all elements have the same fields, otherwise a cell array.
if iscell(x)
    c = reshape(x, 1, []);
else
    c = reshape(num2cell(x), 1, []);
end
end

function a = nv(s)
% Name-value arguments from a struct of options.
a = {};
if ~isstruct(s), return; end
f = fieldnames(s);
for i = 1:numel(f)
    a = [a, f(i), {s.(f{i})}]; %#ok<AGROW>
end
end

function e = errOut(err)
e = struct('identifier', err.identifier, 'message', err.message);
end

function writeJson(file, s, tokens)
% tokens = true: NaN and Inf are written as NaN, Infinity, -Infinity (Python reads them);
% false: as null (MATLAB reads the file again).
if tokens
    txt = jsonencode(s, 'ConvertInfAndNaN', false);
else
    txt = jsonencode(s);
end
fid = fopen(file, 'w');
if fid < 0
    error('dce:dev:write', 'Cannot write %s.', file);
end
fwrite(fid, unicode2native(txt, 'UTF-8'), 'uint8');
fclose(fid);
end

% =============================================================================
% Work package M6-A2 of the Python port: the identification check (dd_identify).
function refA2(p, here)
% Writes <Out>/a2/identify.json: for every entry of tests/reference/a2/specs.json
% (written by make_specs.py there; specifications that reach every branch of
% dd_identify) the messages of dd_identify, the advice of dce_check and, where
% the check is certain, the error of dce_design. An entry with D passes these
% tasks (level indices) to dd_identify. Writes <Out>/a2/rref.json: MATLAB's
% rref for matrices that try its pivoting, its tolerance and its rational output.
% Runs in a full dump, or alone with 'Only', '^a2_identify$' (which matches no case).
if ~isempty(p.Only) && isempty(regexp('a2_identify', p.Only, 'once'))
    return
end
t0 = tic;
out = fullfile(p.Out, 'a2');
if ~isfolder(out), mkdir(out); end
list = aslist(jsondecode(fileread(fullfile(here, 'tests', 'reference', 'a2', 'specs.json'))));
recs = cell(1, numel(list));
for i = 1:numel(list)
    e = list{i};
    rec = struct('id', e.id, 'about', e.about);
    rec.spec = e.spec;
    given = isfield(e, 'D') && ~isempty(e.D);
    try
        C = dd_compile(e.spec);
        rec.K = C.K;
        rec.possibleTasks = prod(C.L);
        if given
            D = e.D;
            if size(D, 2) ~= C.K
                error('dce:dev:a2', 'Entry %s: D must have %d columns.', e.id, C.K);
            end
            rec.D = arr(D);
            [msg, stop] = dd_identify(C, D);
        else
            [msg, stop] = dd_identify(C);
        end
        rec.msg = msg(:)';
        rec.stop = stop(:)';
    catch err
        rec.error = errOut(err);
        recs{i} = rec;
        continue
    end
    if ~given
        % dce_check reports the messages as advice (topic 'parameters', level 'warning')
        try
            info = dce_check(e.spec);
            rec.checkAdvice = adviceOut(info.advice);
        catch err
            rec.checkError = errOut(err);
        end
        % dce_design stops before it searches when the check is certain
        if ~isempty(stop)
            rec.designError = struct('identifier', '', 'message', '');
            try
                dce_design(e.spec, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'MaxTime', 2);
            catch err
                rec.designError = errOut(err);
            end
        end
    end
    recs{i} = rec;
end
writeJson(fullfile(out, 'identify.json'), recs, true);

% ---- rref
rs = RandStream('mt19937ar', 'Seed', 2);
A = {magic(4), magic(4) / 7, [1 2 3; 4 5 6; 7 8 10], [1/3 1/7; 0.25 0.2], zeros(2, 3), [0 0 1e-20 1; 0 0 0 2], ...
    [1e-3 1 2; 5 1 0; 2 2 2], [1 2; 2 4; 3 6.000001], [0.1 0.2 0.3; 0.4 0.5 0.6], [2 -2 0; -2 2 0; 1 1 1; 3 3 3], ...
    rand(rs, 3, 5), rand(rs, 5, 3), [1 1; 1 1 + 2 * eps], [1 1; 1 1 + 4 * eps], [1 1; 1 1 + 8 * eps], [3 -3 1e-17], ...
    [0.5 0.5 0.5 0.5], [0.5 0.5 0.5 0.5 1e-17], 1e-300 * [1 2; 3 4], [1 2 3]', [-2 4; 1 -2; 0.5 1]};
% null spaces as dd_identify builds them: right singular vectors, scaled column by column
[~, ~, V] = svd([1 1 1 0 0; 0 0 0 1 0]);
A{end + 1} = V(:, 3:5)';
[~, ~, V] = svd([-1 0 0 -1 1]);
A{end + 1} = (V(:, 2:5) ./ [1 1 1 10 1]')';
X = rand(rs, 12, 3);
X = [X, X * [1; 2; -0.5], X(:, 1) * 1e-3, rand(rs, 12, 1)];
sc = max(abs(X), [], 1);
[~, ~, V] = svd(X ./ sc, 0);
A{end + 1} = (V(:, 5:6) ./ sc')';
X = [1 0 30 1; 1 0 30 0; 0 1 0 2; 0 1 0 5; 1 1 30 3];
sc = max(abs(X), [], 1);
[~, ~, V] = svd(X ./ sc, 0);
A{end + 1} = (V(:, 4) ./ sc')';
rr = cell(1, numel(A) + 2);
for i = 1:numel(A)
    [Rm, jb] = rref(A{i});
    q = struct('A', arr(A{i}), 'R', arr(Rm), 'jb', arr(jb));
    q.tol = [];
    rr{i} = q;
end
tols = [1e-6, 0.5];
for i = 1:2
    [Rm, jb] = rref(A{8}, tols(i));
    q = struct('A', arr(A{8}), 'R', arr(Rm), 'jb', arr(jb));
    q.tol = tols(i);
    rr{numel(A) + i} = q;
end
writeJson(fullfile(out, 'rref.json'), rr, true);
fprintf('REF a2: %d entries of the identification check, %d matrices for rref  %6.1f s\n', numel(recs), numel(rr), toc(t0));
end

% =============================================================================
% Work package M3-P1 of the Python port: panel information (dd_panelinfo and the panel part of
% dd_designinfo) where the cases above do not reach: blocks of unequal size with labels in any
% order, blocks that are listed next to blocks that are simulated, panelUnit, Bayesian priors
% with simulated respondents, the pieces that dd_designinfo adds up, and the errors.
function refP1(cases, p)
% Writes tests/reference/p1/<id>.json: a case file with one design, in the format of
% tests/reference/cases, and "pieces" (see p1Pieces). With the whole dump, or alone:
%   dce_dev_reference('Only', '^p1$', 'Search', false, 'Out', folder)
if ~isempty(p.Only) && isempty(regexp('p1', p.Only, 'once'))
    return
end
folder = fullfile(p.Out, 'p1');
if ~isfolder(folder), mkdir(folder); end
ids = cellfun(@(c) c.id, cases, 'UniformOutput', false);
panel = cases{strcmp(ids, 'panel_blocks_exact')}.spec;
logn = cases{strcmp(ids, 'panel_bayes_lognormal')}.spec;
two = cases{strcmp(ids, 'mnl_plus_panel')}.spec;
four = cases{strcmp(ids, 'rp_four_distributions')}.spec;
four.model.type = 'rppanel';
unitDesign = panel;
unitDesign.panelUnit = 'design';
noBlocks = rmfield(panel, 'blocks');
med = logn;
med.model.stat = 'median';
noRandom = panel;
noRandom.model.random = struct('b_q', 'fixed', 'b_acc', 'fixed');
binary = panel;
binary.alternatives = {'a'; 'b'};
binary.model.utility = rmfield(panel.model.utility, 'sq');
binary.model.priors = rmfield(panel.model.priors, 'asc_sq');
under = panel;
under.model.priors.b_cost = -100;
mix = struct('EvalRandomDraws', 64, 'EvalBayesDraws', 16, 'EvalPanelRespondents', 100, 'PanelIntegration', 'prior');
% 'importance', false: without the evaluation by importance sampling that the function extras adds (it repeats the
% pool of points in every file); it is kept where a test of dd_panelis gains a case of a new kind.
sc = {};
sc{end + 1} = p1Scenario('unequal_exact', 'blocks of 5 and 6 tasks with the labels 3 and 7, their rows interleaved; all sequences listed', ...
    panel, 11, 101, [7 3 7 3 3 7 7 3 7 3 7], mix, 'importance', false);
sc{end + 1} = p1Scenario('unequal_mixed', 'blocks of 3, 4 and 6 tasks; PanelExactMax = 100 lists the sequences of two blocks and simulates the third', ...
    panel, 13, 102, [1 2 3 3 2 1 3 3 2 1 3 2 3], p1With(mix, 'PanelExactMax', 100), 'importancePieces', true);
sc{end + 1} = p1Scenario('small_blocks', 'three blocks of 3 tasks (27 sequences each)', ...
    panel, 9, 103, [1 2 3 1 2 3 1 2 3], mix, 'importancePieces', true);
sc{end + 1} = p1Scenario('unit_design_blocks', 'panelUnit = design with blocks given: one respondent answers all 8 rows; 6561 sequences in two chunks (1000 draws)', ...
    unitDesign, 8, 104, [1 1 1 1 2 2 2 2], p1With(mix, 'PanelExactMax', 10000, 'EvalRandomDraws', 1000), 'importance', false);
sc{end + 1} = p1Scenario('no_blocks', 'panelUnit = block without blocks: one respondent answers every row', ...
    noBlocks, 6, 105, [], mix, 'importance', false);
sc{end + 1} = p1Scenario('bayes_simulated', 'Bayesian priors, a lognormal coefficient, blocks of 5 and 7 tasks, simulated respondents; prior draws [3 1] through rsub', ...
    logn, 12, 106, [1 2 2 1 2 1 2 2 1 2 1 2], p1With(mix, 'PanelBayesDraws', 3, 'PanelExactMax', 100), 'rsub', [3 1], 'importancePieces', true);
sc{end + 1} = p1Scenario('bayes_mixed_median', 'Bayesian priors summarised by the median, blocks of 4 (listed) and 8 tasks (simulated)', ...
    med, 12, 107, [1 2 2 2 1 2 2 1 2 2 1 2], p1With(mix, 'PanelBayesDraws', 3, 'PanelExactMax', 100), 'importance', false);
sc{end + 1} = p1Scenario('two_models', 'a multinomial logit and a panel mixed logit, blocks of 5 and 7 tasks', ...
    two, 12, 108, [1 2 2 1 2 1 2 2 1 2 1 2], mix, 'importance', false);
sc{end + 1} = p1Scenario('four_distributions', 'normal, uniform, negative lognormal, triangular and fixed coefficients; blocks of 5 (listed) and 7 tasks (simulated)', ...
    four, 12, 109, [1 2 2 1 2 1 2 2 1 2 1 2], p1With(mix, 'PanelExactMax', 500));
sc{end + 1} = p1Scenario('no_random_exact', 'a panel model without random coefficients, sequences listed; also with PanelIntegration = importance', ...
    noRandom, 12, 110, [1 2 1 2 1 2 1 2 1 2 1 2], mix, 'also', p1With(mix, 'PanelIntegration', 'importance'), 'importance', false);
sc{end + 1} = p1Scenario('binary_mixed', 'two alternatives; blocks of 5 (32 sequences, listed) and 7 tasks (128 sequences, simulated)', ...
    binary, 12, 113, [1 2 2 1 2 1 2 2 1 2 1 2], p1With(mix, 'PanelExactMax', 100), 'importancePieces', true);
sc{end + 1} = p1Scenario('exact_limit', 'two blocks of 6 tasks and PanelExactMax = 729: as many sequences as the limit are listed', ...
    panel, 12, 111, [1 2 1 2 1 2 1 2 1 2 1 2], p1With(mix, 'PanelExactMax', 729), 'importance', false);
sc{end + 1} = p1Scenario('below_limit', 'the same with PanelExactMax = 728: one sequence more than the limit, simulated', ...
    panel, 12, 111, [1 2 1 2 1 2 1 2 1 2 1 2], p1With(mix, 'PanelExactMax', 728), 'importance', false);
sc{end + 1} = p1Scenario('underflow', 'a cost coefficient of -100: the designed alternatives have probability 0, and a sequence with two of them cannot be scored', ...
    under, 6, 114, [1 2 1 2 1 2], mix, 'importance', false);
sc{end + 1} = p1Scenario('err_respondents_prior', 'sequences must be simulated and EvalPanelRespondents = 0', ...
    panel, 12, 111, [1 2 1 2 1 2 1 2 1 2 1 2], p1With(mix, 'PanelExactMax', 100, 'EvalPanelRespondents', 0));
sc{end + 1} = p1Scenario('err_respondents_importance', 'the same with PanelIntegration = importance', ...
    panel, 12, 111, [1 2 1 2 1 2 1 2 1 2 1 2], p1With(mix, 'PanelExactMax', 100, 'EvalPanelRespondents', 0, 'PanelIntegration', 'importance'));
sc{end + 1} = p1Scenario('no_random_simulated', 'a panel model without random coefficients whose sequences must be simulated', ...
    noRandom, 12, 110, [1 2 1 2 1 2 1 2 1 2 1 2], p1With(mix, 'PanelExactMax', 100));
for i = 1:numel(sc)
    t0 = tic;
    what = p1One(sc{i}, folder);
    fprintf('REF p1/%-26s %-8s %6.1f s\n', sc{i}.id, what, toc(t0));
end
t0 = tic;
found = p1Pooled(panel, folder);
fprintf('REF p1/%-26s %-8s %6.1f s\n', 'pooled', mat2str(found), toc(t0));
end

function s = p1Scenario(id, about, spec, rows, seed, blocks, options, varargin)
s = struct('id', id, 'about', about, 'rows', rows, 'seed', seed, 'importance', true, 'importancePieces', false);
s.spec = spec;
s.blocks = blocks(:);
s.options = options;
s.rsub = [];
s.also = [];
for i = 1:2:numel(varargin)
    s.(varargin{i}) = varargin{i + 1};
end
end

function s = p1With(s, varargin)
for i = 1:2:numel(varargin)
    s.(varargin{i}) = varargin{i + 1};
end
end

function what = p1One(sc, folder)
% One scenario: a design of random levels, evaluated by dce_evaluate with the actual blocks.
out = struct('id', sc.id, 'about', sc.about, 'origin', 'dce_dev_reference.m, refP1', 'toolbox', dd_version(), 'matlab', version);
out.spec = sc.spec;
out.evaluate = sc.options;
sp = sc.spec;
sp.rows = sc.rows;
if isfield(sp, 'blocks'), sp = rmfield(sp, 'blocks'); end
C = dd_compile(sp, true);
rs = RandStream('mt19937ar', 'Seed', sc.seed);
V = zeros(sc.rows, C.K);
for k = 1:C.K
    V(:, k) = C.LV{k}(randi(rs, C.L(k), sc.rows, 1));
end
y = sc.blocks;
dz = struct('tag', 'random levels');
dz.values = arr(V);
dz.blocks = arr(y);
evalArgs = nv(sc.options);
args = evalArgs;
if ~isempty(y), args = [{'Blocks', y} args]; end
what = 'ok';
try
    r = dce_evaluate(sc.spec, V, 'Verbose', 0, args{:});
    dz.result = resultOut(r);
    [dz, dr] = extras(dz, sc.spec, V, y, evalArgs, r, sc.importance);
    if ~isempty(dr), dz.draws = dr; end
    dz.pieces = p1Pieces(sc, V, y, evalArgs);
    if ~isempty(sc.also)
        a2 = nv(sc.also);
        if ~isempty(y), a2 = [{'Blocks', y} a2]; end
        dz.also = struct('evaluate', sc.also, 'result', resultOut(dce_evaluate(sc.spec, V, 'Verbose', 0, a2{:})));
    end
catch err
    dz.error = errOut(err);
    what = 'error';
end
out.designs = {dz};
writeJson(fullfile(folder, [sc.id '.json']), out, true);
end

function [C, Cf, o, D, y, DRf, DRe] = p1Setup(spec, V, y, evalArgs)
% The compiled specification, the options and the draws of dd_measures (as in the function extras).
spec.rows = size(V, 1);
sizes = [];
if ~isempty(y)
    [~, ~, y] = unique(y);
    spec.blocks = max(y);
    sizes = accumarray(y, 1);
elseif isfield(spec, 'blocks')
    spec = rmfield(spec, 'blocks');
end
C = dd_compile(spec, true, sizes);
o = dd_options(C.spec, 'Verbose', 0, evalArgs{:});
D = dd_tolevels(C, V, 'The design');
Cf = C;
for m = 1:C.M
    Cf.model(m).stat = 'fixed';
end
nIS = o.EvalPanelDraws * strcmp(o.PanelIntegration, 'importance');
DRf = dd_draws(Cf, 1, o.EvalRandomDraws, o.Seed + 1, o.DrawType, o.EvalPanelRespondents, nIS);
nB = repmat(o.EvalBayesDraws, 1, C.M);
for m = 1:C.M
    if strcmp(C.model(m).type, 'rppanel')
        nB(m) = min(nB(m), o.PanelBayesDraws);
    elseif strcmp(C.model(m).type, 'rp')
        nB(m) = min(nB(m), 4 * o.PanelBayesDraws);
    end
end
nSim = o.EvalPanelRespondents;
if any(nB > 1 & strcmp({C.model.type}, 'rppanel'))
    nSim = max(min(nSim, 2000), ceil(nSim / o.PanelBayesDraws));
end
DRe = dd_draws(C, nB, o.EvalRandomDraws, o.Seed + 1, o.DrawType, nSim, nIS);
for m = 1:C.M
    DRf(m).fill = true;
    DRe(m).fill = true;
end
end

function groups = p1Groups(C, D, y)
% The rows one respondent answers (dd_designinfo, lines 38 to 42).
if strcmp(C.panelUnit, 'block') && ~isempty(y)
    groups = arrayfun(@(b) find(y == b), unique(y(:))', 'UniformOutput', false);
else
    groups = {(1:size(D, 1))'};
end
end

function pc = p1Pieces(sc, V, y, evalArgs)
% What dd_designinfo adds up for a panel model: for every prior draw and every block the
% information of one respondent (dd_panelinfo), its method and the choice sequences.
%   fixed, bayes   with the draws of dd_measures at the prior means and over the prior
%   rsub           dd_designinfo with a list of prior draws
%   importance     (importancePieces) importance sampling with a pool of 1024 points per set, 8
%                  draws per sequence and set, fill false and true: what dd_panelinfo returns for
%                  every block (information, ess, noise, pooled, wy, S, exact, draws), what
%                  dd_designinfo makes of it, and the gradient of the D-error that its noise
%                  diagnostic uses. A test can replay dd_designinfo without dd_panelis.
%   importanceBayes  the same over the prior draws (S and wy for the first draw only)
[C, Cf, o, D, y, DRf, DRe] = p1Setup(sc.spec, V, y, evalArgs);
groups = p1Groups(C, D, y);
pc = cell(1, C.M);
for m = 1:C.M
    if ~strcmp(C.model(m).type, 'rppanel'), continue; end
    X = dd_X(C.model(m), D);
    q = struct();
    q.groups = cellfun(@arr, groups, 'UniformOutput', false);
    q.fixed = p1Blocks(Cf.model(m), X, groups, DRf(m), 1, o.PanelExactMax, true);
    bayes = ~strcmp(C.model(m).stat, 'fixed');
    if bayes
        q.bayes = p1Blocks(C.model(m), X, groups, DRe(m), 1:DRe(m).R, o.PanelExactMax, true);
        if ~isempty(sc.rsub)
            [It, how, pdg] = dd_designinfo(C, m, D, y, DRe(m), o, sc.rsub);
            w = struct('method', how);
            w.rsub = arr(sc.rsub);
            w.information = arr(It);
            w.panelIntegration = pdgOut(pdg);
            q.rsub = w;
        end
    end
    if sc.importancePieces
        rz = RandStream('mt19937ar', 'Seed', 99);
        zIS = randn(rz, C.model(m).Pr, 1024, 2);
        d = DRf(m);
        d.zIS = zIS;
        d.nIS = 8;
        q.importance = {};
        for fill = [false true]
            d.fill = fill;
            q.importance{end + 1} = p1Importance(Cf, m, D, y, X, groups, d, o, 1);
        end
        if bayes
            d = DRe(m);
            d.zIS = zIS;
            d.nIS = 8;
            d.fill = true;
            q.importanceBayes = p1Importance(C, m, D, y, X, groups, d, o, 1:d.R);
        end
    end
    pc{m} = q;
end
end

function w = p1Importance(C, m, D, y, X, groups, d, o, rsub)
w = struct('fill', d.fill, 'nIS', d.nIS);
w.rsub = arr(rsub);
w.blocks = p1Blocks(C.model(m), X, groups, d, rsub, o.PanelExactMax, false);
[It, how, pdg] = dd_designinfo(C, m, D, y, d, o, rsub);
w.method = how;
w.information = arr(It);
w.panelIntegration = pdgOut(pdg);
w.Derror = dd_crit(It(:, :, 1, 1), C.model(m), 'd');
w.gradient = arr(dd_critgrad(It(:, :, 1, 1), C.model(m), 'd'));
end

function b = p1Blocks(Mm, X, groups, d, rsub, exactMax, withY)
% dd_panelinfo for every prior draw in rsub and every block, in the order of dd_designinfo.
b = {};
for i = 1:numel(rsub)
    for g = 1:numel(groups)
        Xg = X(:, :, groups{g});
        [I, meth, dg] = dd_panelinfo(Mm, Xg, d, rsub(i), exactMax);
        w = struct('draw', rsub(i), 'block', g, 'method', meth);
        w.information = arr(I);
        Y = p1Sequences(Mm, Xg, d, rsub(i), exactMax);
        w.sequences = size(Y, 1);
        if withY && numel(Y) <= 5000
            w.Y = arr(Y);
        end
        if ~isempty(dg)
            w.ess = dg.ess;
            w.noise = dg.noise;
            w.exact = strcmp(meth, 'exact');    % dd_panelinfo of 0.6.0 no longer returns dg.exact, nor the scores dg.S
            w.draws = dg.draws;
            w.pooled = arr(dg.pooled);
            if i == 1
                w.Y = arr(Y);
                w.wy = arr(dg.wy);
            end
        end
        b{end + 1} = w; %#ok<AGROW>
    end
end
end

function Y = p1Sequences(Mm, X, d, r, exactMax)
% The choice sequences of dd_panelinfo, which it does not return: a copy of its lines 21 to 45.
[J, P, T] = size(X);
if J^T <= exactMax
    n = J^T;
    Y = zeros(n, T);
    idx = (0:n - 1)';
    for t = 1:T
        Y(:, t) = mod(floor(idx / J^(t - 1)), J) + 1;
    end
else
    n = size(d.etaSim, 2);
    BetaS = dd_betas(Mm, d.B(:, r), d.Sg(:, r), d.etaSim);
    Vs = pagemtimes(X, reshape(BetaS, P, 1, 1, n));
    Vs = Vs - max(Vs, [], 1);
    ps = exp(Vs);
    ps = cumsum(ps ./ sum(ps, 1), 1);
    u = reshape(d.uSim(:, 1:T)', 1, 1, T, n);
    Y = reshape(1 + sum(u > ps(1:J - 1, :, :, :), 1), T, n)';
end
end

function found = p1Pooled(panel, folder)
% A case in which dd_designinfo falls back on the pooled estimate (lines 66 to 71): every
% respondent answers one task (or two), few simulated respondents and the smallest number of
% draws, so that the spreads carry little information and the noise-corrected sum over blocks
% is not positive definite. The layout, the design and the pool of points are searched for.
out = struct('id', 'pooled', 'about', 'importance sampling whose noise-corrected information is not positive definite: the pooled estimate is used', ...
    'origin', 'dce_dev_reference.m, refP1', 'toolbox', dd_version(), 'matlab', version);
out.spec = panel;
out.evaluate = struct('EvalRandomDraws', 64, 'EvalPanelRespondents', 12, 'PanelExactMax', 1, 'PanelIntegration', 'prior');
evalArgs = nv(out.evaluate);
layouts = {(1:4)', [1 1 2 2 3 3]'};
found = false;
out.tried = 0;
for a = 1:numel(layouts)
    y = layouts{a};
    S = numel(y);
    sp = panel;
    sp.rows = S;
    sp = rmfield(sp, 'blocks');
    C0 = dd_compile(sp, true);
    for designSeed = 112:116
        rs = RandStream('mt19937ar', 'Seed', designSeed);
        V = zeros(S, C0.K);
        for k = 1:C0.K
            V(:, k) = C0.LV{k}(randi(rs, C0.L(k), S, 1));
        end
        [~, Cf, o, D, y, DRf] = p1Setup(panel, V, y, evalArgs);
        d = DRf(1);
        d.nIS = 8;
        d.fill = true;
        for seed = 1:100
            rz = RandStream('mt19937ar', 'Seed', seed);
            d.zIS = randn(rz, Cf.model(1).Pr, 64, 2);
            [~, ~, pdg] = dd_designinfo(Cf, 1, D, y, d, o);
            out.tried = out.tried + 1;
            if pdg.pooled
                found = true;
                break
            end
        end
        if found, break; end
    end
    if found, break; end
end
out.found = found;
if found
    groups = p1Groups(Cf, D, y);
    X = dd_X(Cf.model(1), D);
    dz = struct('tag', 'random levels', 'designSeed', designSeed, 'poolSeed', seed);
    dz.values = arr(V);
    dz.blocks = arr(y);
    dz.levels = arr(D);
    dr = drawOut(d);
    dr.zIS = arr(d.zIS);
    dz.draws = dr;
    q = struct();
    q.groups = cellfun(@arr, groups, 'UniformOutput', false);
    q.importance = {p1Importance(Cf, 1, D, y, X, groups, d, o, 1)};
    dz.pieces = {q};
    out.designs = {dz};
end
writeJson(fullfile(folder, 'pooled.json'), out, true);
end

% =============================================================================
% Work package M3-P2 of the Python port: importance sampling of the panel mixed logit
function refP2(p)
% Reference numbers for python/dcedesign/_panelis.py (dd_panelis), in <Out>/p2:
%   pool.json        two pools of standard normal points, 4-by-2500-by-2; a case uses Z(1:Pr, 1:M, :)
%   is_<name>.json   dd_panelis called directly: its inputs and all its outputs
%   di_<name>.json   dd_designinfo with importance sampling from the small pool: inputs, information,
%                    method and diagnostics (blocks of different sizes, listed and simulated sequences
%                    in one design, several prior draws, the pooled fallback)
% The case files hold only normal and lognormal coefficients, one chunk of sequences and 8 or 12
% draws per set; these cases add uniform and triangular coefficients, models without fixed
% coefficients, several chunks (the Newton search stops per chunk), 2048 draws, other shares, and
% searches that end early, at the limit of 15 iterations, and with shortened steps.
% Runs in a full dump and whenever 'Only' matches the text 'p2': dce_dev_reference('Only', '^p2$')
% writes nothing else but errors.json and INDEX.json (give 'Out' to keep those of the repository).
if ~isempty(p.Only) && isempty(regexp('p2', p.Only, 'once'))
    return
end
out = fullfile(p.Out, 'p2');
if ~isfolder(out), mkdir(out); end
rs = RandStream('mt19937ar', 'Seed', 99);
Zall = -sqrt(2) * erfcinv(2 * rand(rs, 4, 2500, 2));
writeJson(fullfile(out, 'pool.json'), struct('seed', 99, 'zIS', arr(Zall)), true);

% ---- dd_panelis called directly ------------------------------------------------------
% n = 0: all sequences are listed; otherwise n sequences drawn at random (equal weights).
% spread: factor on the prior spreads.
%      name                  spec         rows seed   n     Rh  share    M  spread
cs = {'normal_exact_wrap',  'normal',      6,  101,    0,    8,  0.8, 1000, 1, 'normal coefficients, all 729 sequences; the pool of 1000 points is used almost six times over'
      'four_exact',         'four',        5,  102,    0,   16,  0.8, 2500, 1, 'normal, uniform, negative lognormal, triangular and a fixed coefficient; all 243 sequences'
      'four_sim',           'four',        8,  103,   60,   64,  0.8, 2500, 1, 'four distributions, 60 sequences with equal weights, 64 draws per set'
      'four_1024_chunks',   'four',        5,  119,    0, 1024,  0.8, 2500, 1, 'four distributions, 243 sequences in two chunks (195 and 48) whose Newton searches stop after different numbers of iterations'
      'wide_chunks_sim',    'wide',        6,  105,  400,  512,  0.8, 2500, 1, 'wide spreads: the Newton search shortens steps and ends at 15 iterations; two chunks'
      'wide_sim',           'wide',        9,  106,   80,   32,  0.8, 2500, 1, 'wide spreads, nine tasks'
      'wide_sim_x4',        'wide',        9,  106,   80,   32,  0.8, 2500, 4, 'spreads four times wider still: many shortened steps, low effective share'
      'two_chunks_exact',   'two',        12,  107,    0,   64,  0.8, 2500, 1, 'two alternatives, 12 tasks: 4096 sequences in three chunks; positive lognormal and uniform'
      'one_coef',           'one',         4,  108,    0,    5,  0.8,   64, 1, 'a model with one coefficient; Rh = 5 becomes 8; a pool of 64 points'
      'allrandom',          'allrandom',   4,  109,    0,   12,  0.8, 1000, 1, 'no fixed coefficient; triangular, normal, uniform; 12 draws per set (8 around the mode)'
      'share_half',         'normal',      4,  110,    0,   24,  0.5, 2500, 1, 'share 0.5: 12 draws around the mode, 12 from the standard normal'
      'share_low',          'normal',      4,  111,    0,   10,  0.3, 2500, 1, 'share 0.3 of 10 draws: the smallest number around the mode (4)'
      'fill_2048_chunks',   'four',        5,  112,    0, 2048,  0.8, 2500, 1, '2048 draws per set (the most that filling gives): 243 sequences in three chunks that stop after different numbers of iterations'
      'normal_chunks_sim',  'normal',      8,  113, 2000,   64,  0.8, 2500, 1, 'the default of an evaluation in small: simulated respondents, 64 draws per set, two chunks'};
for i = 1:size(cs, 1)
    [name, sp, rows, seed, n, Rh, share, M, sc, about] = cs{i, :};
    spec = p2Spec(sp);
    C = dd_compile(spec);
    Mm = C.model(1);
    rs = RandStream('mt19937ar', 'Seed', seed);
    D = p2Design(C, rs, rows);
    X = dd_X(Mm, D);
    J = C.J;
    listed = n == 0;
    if listed
        idx = (0:J^rows - 1)';
        Y = zeros(J^rows, rows);
        for t = 1:rows
            Y(:, t) = mod(floor(idx / J^(t - 1)), J) + 1;
        end
    else
        Y = randi(rs, J, n, rows);
    end
    mu = Mm.b0;
    sg = sc * Mm.s0(Mm.ridx);
    [I, dg, S] = dd_panelis(Mm, X, mu, sg, Y, listed, Zall(1:Mm.Pr, 1:M, :), Rh, share);
    w = struct('name', name, 'about', about, 'spec', spec, 'allSequences', listed, 'Rh', Rh, 'share', share, 'M', M);
    w.levels = arr(D);
    w.X = arr(X);
    w.mu = arr(mu);
    w.sg = arr(sg);
    w.Y = arr(Y);
    w.information = arr(I);
    w.ess = dg.ess;
    w.noise = dg.noise;
    w.pooled = arr(dg.pooled);
    w.wy = arr(dg.wy);
    % the scores of all sequences when they are few, otherwise of those around the chunk borders and of a sample
    nY = size(Y, 1);
    keep = 1:nY;
    if nY > 300
        chunk = max(1, floor(3e6 / (J * rows * max(8, 2 * floor(Rh / 2)))));
        keep = unique([1:3, reshape((chunk:chunk:nY)' + (-1:2), 1, []), nY - 2:nY, 1:ceil(nY / 120):nY]);
        keep = keep(keep >= 1 & keep <= nY);
    end
    w.keep = arr(keep);
    w.S = arr(S(:, keep, :));
    w.Ssum = arr(sum(S, 2));
    w.Sabs = arr(sum(abs(S), 2));
    writeJson(fullfile(out, ['is_' name '.json']), w, true);
    fprintf('REF p2 is_%-24s ok\n', name);
end

% ---- dd_designinfo with importance sampling ---------------------------------------------
% blocks of 5, 3 and 4 tasks with labels that are not 1, 2, 3: with fill the draws per set differ by block
spec = p2Spec('four');
spec.blocks = 3;
C = dd_compile(spec);
D = p2Design(C, RandStream('mt19937ar', 'Seed', 121), 12);
p2Info(out, 'blocks_unequal', 'blocks of 5, 3 and 4 tasks, labels 5, 2, 9', spec, D, [5 2 9 2 5 9 5 2 9 5 9 5]', p2Draws(C, 0, 1000, Zall), 5000, [false true], {[]});
% a block of 3 tasks (27 sequences, listed) and one of 9 (19683 sequences: 40 simulated respondents)
spec = p2Spec('normal');
spec.blocks = 2;
C = dd_compile(spec);
D = p2Design(C, RandStream('mt19937ar', 'Seed', 122), 12);
p2Info(out, 'blocks_mixed', 'listed sequences in one block, simulated respondents in the other', spec, D, [1 2 2 2 1 2 2 2 1 2 2 2]', p2Draws(C, 40, 1000, Zall), 5000, [false true], {[]});
% three prior draws; also a subset of them in another order (the noise diagnostic describes the first one evaluated)
spec = p2Spec('four');
spec.blocks = 2;
C = dd_compile(spec);
D = p2Design(C, RandStream('mt19937ar', 'Seed', 123), 10);
d = p2Draws(C, 30, 1000, Zall);
d.R = 3;
d.B = d.B * [1 1.15 0.9];
d.Sg = d.Sg * [1 0.8 1.3];
p2Info(out, 'bayes', 'three prior draws, two blocks of five tasks, listed sequences', spec, D, repmat([1; 2], 5, 1), d, 5000, false, {[], [3 1]});
p2Info(out, 'bayes_sim', 'three prior draws, 30 simulated respondents', spec, D, repmat([1; 2], 5, 1), d, 100, false, {[], [3 1]});
% two blocks of two binary choices: the noise-corrected sum is not positive definite, the pooled one is
spec = p2Spec('twoall');
spec.blocks = 2;
C = dd_compile(spec);
p2Info(out, 'pooled', 'the pooled estimate replaces a sum that is not positive definite', spec, [4 1 1 1; 2 1 3 3; 2 3 2 3; 4 3 3 1], [1 2 1 2]', p2Draws(C, 0, 1000, Zall), 5000, [false true], {[]});
% a respondent answers every row, whatever the blocks
spec = p2Spec('normal');
spec.blocks = 2;
spec.panelUnit = 'design';
C = dd_compile(spec);
D = p2Design(C, RandStream('mt19937ar', 'Seed', 124), 7);
p2Info(out, 'unit_design', 'panelUnit design: one respondent answers all seven rows (2187 sequences)', spec, D, [1 2 1 2 1 2 1]', p2Draws(C, 0, 1000, Zall), 5000, [false true], {[]});
end

function p2Info(out, name, about, spec, D, y, d, exactMax, fills, rsubs)
% dd_designinfo of model 1 at the draws d, as dd_measures calls it for the values at the prior means.
C = dd_compile(spec);
Cf = C;
for m = 1:C.M
    Cf.model(m).stat = 'fixed';
end
o = dd_options(C.spec, 'Verbose', 0, 'PanelExactMax', exactMax);
w = struct('name', name, 'about', about, 'spec', spec, 'PanelExactMax', exactMax, 'M', size(d.zIS, 2));
w.levels = arr(D);
w.blocks = arr(y);
w.draws = drawOut(d);
w.runs = {};
for fill = fills
    for q = 1:numel(rsubs)
        d.fill = fill;
        [It, how, pdg] = dd_designinfo(Cf, 1, D, y, d, o, rsubs{q});
        [f, fr] = dd_crit(It, Cf.model(1), 'd');
        r = struct('fill', fill, 'method', how, 'Derror', f);
        r.rsub = arr(rsubs{q});
        r.information = arr(It);
        r.DerrorByDraw = arr(fr);
        r.panelIntegration = pdgOut(pdg);
        w.runs{end + 1} = r;
    end
end
writeJson(fullfile(out, ['di_' name '.json']), w, true);
fprintf('REF p2 di_%-24s ok\n', name);
end

function d = p2Draws(C, nSim, M, Zall)
% The draws of model 1 at the prior means, with a small pool for the importance sampling (8 draws per set).
Cf = C;
for m = 1:C.M
    Cf.model(m).stat = 'fixed';
end
DR = dd_draws(Cf, 1, 4, 1, 'halton', nSim, 0);
d = DR(1);
d.zIS = Zall(1:C.model(1).Pr, 1:M, :);
d.nIS = 8;
end

function D = p2Design(C, rs, rows)
% Random level indices, column by column.
D = zeros(rows, C.K);
for k = 1:C.K
    D(:, k) = randi(rs, C.L(k), rows, 1);
end
end

function s = p2Spec(name)
% Small panel mixed logit specifications (12 rows; the cases take as many rows as they need).
s = struct('rows', 12, 'balance', 'none', 'dominance', false);
u3 = 'b_q*quality + b_acc*access + b_cost*cost';
u5 = 'b_q*quality + b_acc*access + b_cost*cost + b_t*time + b_c*comfort';
ux = 'b_x*x + b_p*p + b_q*q';
switch name
    case 'normal'       % two normal coefficients, two fixed ones
        s.alternatives = {'a', 'b', 'sq'};
        s.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [10 20 30 40]);
        s.model = struct('type', 'rppanel', 'utility', struct('a', u3, 'b', u3, 'sq', 'asc_sq'), ...
            'priors', struct('b_q', 0.5, 'b_acc', 0.4, 'b_cost', -0.03, 'asc_sq', 0.2), ...
            'random', struct('b_q', 'normal(0.4)', 'b_acc', 'normal(0.5)'));
    case {'four', 'wide'}       % normal, uniform, negative lognormal, triangular, and two fixed coefficients
        s.alternatives = {'a', 'b', 'sq'};
        s.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [10 20 30 40], 'time', [1 2 3], 'comfort', [0 1]);
        s.model = struct('type', 'rppanel', 'utility', struct('a', u5, 'b', u5, 'sq', 'asc_sq'), ...
            'priors', struct('b_q', 0.5, 'b_acc', 0.4, 'b_cost', -3.5, 'b_t', -0.2, 'b_c', 0.3, 'asc_sq', 0.2), ...
            'random', struct('b_q', 'normal(0.4)', 'b_acc', 'uniform(0.3)', 'b_cost', '-lognormal(0.5)', 'b_t', 'triangular(0.15)', 'b_c', 'fixed'));
        if strcmp(name, 'wide')
            s.model.priors.b_cost = -3;
            s.model.random = struct('b_q', 'normal(1.5)', 'b_acc', 'uniform(2)', 'b_cost', '-lognormal(1.2)', 'b_t', 'triangular(1.5)', 'b_c', 'fixed');
        end
    case 'two'          % two alternatives; a positive lognormal and a uniform coefficient, one fixed
        s.alternatives = {'a', 'b'};
        s.attributes = struct('x', [0 1 2 3], 'p', [1 2 3], 'q', [0 1]);
        s.model = struct('type', 'rppanel', 'utility', struct('a', ux, 'b', ux), ...
            'priors', struct('b_x', -0.7, 'b_p', -0.4, 'b_q', 0.3), ...
            'random', struct('b_x', 'lognormal(0.6)', 'b_q', 'uniform(0.8)'));
    case 'one'          % a single coefficient
        s.alternatives = {'a', 'b'};
        s.attributes = struct('x', [0 1 2 3]);
        s.model = struct('type', 'rppanel', 'utility', struct('a', 'b*x', 'b', 'b*x'), 'priors', struct('b', 0.4), 'random', struct('b', 'normal(0.5)'));
    case 'allrandom'    % every coefficient is random
        s.alternatives = {'a', 'b', 'c'};
        s.attributes = struct('x', [0 1 2], 'p', [1 2 3], 'q', [0 1]);
        s.model = struct('type', 'rppanel', 'utility', struct('a', ux, 'b', ux, 'c', ux), ...
            'priors', struct('b_x', 0.5, 'b_p', -0.4, 'b_q', 0.3), ...
            'random', struct('b_x', 'triangular(0.8)', 'b_p', 'normal(0.3)', 'b_q', 'uniform(0.6)'));
    case 'twoall'       % two alternatives, two normal coefficients, nothing else
        s.alternatives = {'a', 'b'};
        s.rows = 8;
        s.attributes = struct('x', [0 1 2 3], 'p', [1 2 3]);
        s.model = struct('type', 'rppanel', 'utility', struct('a', 'b_x*x + b_p*p', 'b', 'b_x*x + b_p*p'), ...
            'priors', struct('b_x', 0.5, 'b_p', -0.4), 'random', struct('b_x', 'normal(0.6)', 'b_p', 'normal(0.5)'));
end
end

% =============================================================================
% Work package M4-F1 of the Python port (python/dcedesign/full.py, python/tests/test_f1.py)
function refFull(p)
% What dce_full returns for the calls of tests/reference/f1/calls.json (written by make_calls.py
% in that folder): the whole result, or the error. Written to <Out>/f1/full.json.
here = fileparts(mfilename('fullpath'));
in = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'f1', 'calls.json')));
calls = aslist(in.calls);
folder = fullfile(p.Out, 'f1');
if ~isfolder(folder), mkdir(folder); end
recs = cell(1, numel(calls));
for i = 1:numel(calls)
    c = calls{i};
    rec = struct('id', c.id, 'about', c.about, 'via', c.via);
    rec.spec = c.spec;
    rec.options = c.options;
    a = nv(c.options);
    t0 = tic;
    try
        if strcmp(c.via, 'design')
            r = dce_design(c.spec, 'Verbose', 0, a{:});
        else
            r = dce_full(c.spec, 'Verbose', 0, a{:});
        end
        s = resultOut(r);
        s.task = arr(r.design.Task);
        s.values = arr(r.design{:, 3:end});
        s.search = r.search;
        s.blocking = r.blocking;
        if ~isempty(r.blocking)
            s.blocking.blockSizes = arr(r.blocking.blockSizes);
            % What dce_block says about these blocks. Its search is not repeated: the diagnostics
            % that dce_full keeps are a function of the blocks.
            [~, ext] = ismember(r.blocking.extremeColumns, r.columns);
            [~, ob] = dce_block(r.design{:, 3:end}, max(r.blocks), 'Evaluate', r.blocks, 'Extremes', ext, ...
                'Names', r.columns, 'Verbose', false);
            q = struct('Psi', ob.Psi, 'PsiBound', ob.PsiBound);
            q.blockSizes = arr(ob.blockSizes);
            q.absent = fullTable(ob.absent);
            q.extremes = fullTable(ob.extremes);
            s.dceBlock = q;
        end
        rec.result = s;
        rec.seconds = toc(t0);
        what = sprintf('%d rows', r.rows);
    catch err
        rec.error = errOut(err);
        what = err.identifier;
    end
    if isfield(c, 'cli') && isequal(c.cli, true)
        % the command line for a specification with type = 'full': check mode, then the files
        w = struct();
        [w.checkLine, ~, e] = fullCli(c.spec, '', 'Check', true);
        if ~isempty(e), w.checkError = errOut(e); end
        tmp = fullfile(folder, ['cli_' c.id]);
        if isfolder(tmp), rmdir(tmp, 's'); end      % left by a run that was stopped: dce_cli does not replace files
        [~, sm, e] = fullCli(c.spec, tmp);
        if isfolder(tmp), rmdir(tmp, 's'); end
        if isempty(e)
            w.fileKeys = reshape(fieldnames(sm.files), 1, []);
            w.summaryFields = reshape(fieldnames(sm), 1, []);
            w.summary = rmfield(sm, 'files');           % the paths are those of this computer
        else
            w.error = errOut(e);
        end
        rec.cli = w;
    end
    recs{i} = rec;
    fprintf('REF f1 %-26s %s\n', c.id, what);
end
out = struct('toolbox', dd_version(), 'matlab', version);
out.calls = recs;

writeJson(fullfile(folder, 'full.json'), out, true);
fprintf('REF f1: %d calls written\n', numel(recs));
fullRandperm(folder);
end

function fullRandperm(folder)
% What randperm returns for a stream of rand. dce_full draws its random fraction with
% randperm(rs, n, k) (mt19937ar, seed mod(Seed + 31, 2^32 - 1)); MatlabMT.randperm in
% python/dcedesign/_matlab.py rebuilds both forms from the uniform numbers of the stream.
% Written to <Out>/f1/randperm.json: for n up to 10, every k and 12 seeds, the whole results;
% for single larger cases a result is given whole when it is short, otherwise by its ends and
% two sums. 'taken' is how many uniform numbers the stream had given afterwards (-1: not found).
out = struct('matlab', version);
sw = {};
for n = 1:10
    for k = 0:n
        q = struct('n', n, 'k', k);             % k = 0 stands for randperm(rs, n)
        pm = zeros(12, max(k, 1) + (k == 0) * (n - 1));
        tk = zeros(12, 1);
        for s = 1:12
            rs = RandStream('mt19937ar', 'Seed', s);
            if k == 0
                pm(s, :) = randperm(rs, n);
            else
                pm(s, :) = randperm(rs, n, k);
            end
            tk(s) = fullTaken(rs, s, 2 * n + 8);
        end
        q.perms = arr(pm);
        q.taken = arr(tk);
        sw{end + 1} = q; %#ok<AGROW>
    end
end
out.sweep = sw;
pr = {};
for v = [1 32 32 36 32 40 34 3 3 7 7 2 5 5 5 11 12 13 14 15 15 16 17 18 19 20 21 22 23
        9 9 9 9 81 9 576 1000 1000 20 20 64 200 200 200 3000 65537 100000 100000 100000 100000 100000 1048576 400000 400000 5000000 5000000 200000 300000
        6 9 5 5 10 4 20 3 500 19 1 15 49 50 51 3000 10 5 20000 24999 25000 30000 1000 100000 99999 100 20000 200000 100000]
    q = struct('seed', v(1), 'n', v(2), 'k', v(3));
    rs = RandStream('mt19937ar', 'Seed', v(1));
    p = randperm(rs, v(2), v(3));
    q = fullPerm(q, 'perm', p, fullTaken(rs, v(1), 2 * v(3) + 8));
    if v(2) <= 100000
        rs = RandStream('mt19937ar', 'Seed', v(1));
        p = randperm(rs, v(2));
        q = fullPerm(q, 'all', p, fullTaken(rs, v(1), v(2) + 8));
    end
    pr{end + 1} = q; %#ok<AGROW>
end
out.cases = pr;
writeJson(fullfile(folder, 'randperm.json'), out, true);
fprintf('REF f1: randperm, %d small and %d single cases written\n', numel(sw), numel(pr));
end

function q = fullPerm(q, name, p, taken)
% One result of randperm: whole when it is short, otherwise its ends and two sums that pin
% down the numbers and their order.
k = numel(p);
q.([name 'Taken']) = taken;
if k <= 40
    q.(name) = arr(p);
else
    q.([name 'Head']) = arr(p(1:20));
    q.([name 'Tail']) = arr(p(end - 19:end));
    q.([name 'Sum']) = sum(p);
    q.([name 'Check']) = sum(mod(p .* (1:k), 9973));
end
end

function n = fullTaken(rs, seed, most)
% How many uniform numbers a stream with this seed has given so far (-1: more than most).
nx = rand(rs);
r0 = RandStream('mt19937ar', 'Seed', seed);
n = find(rand(r0, 1, most + 1) == nx, 1) - 1;
if isempty(n), n = -1; end
end

function s = fullTable(t)
% A table as a struct of columns: numbers and logical values with their size, text as a list.
s = struct();
vn = t.Properties.VariableNames;
for i = 1:numel(vn)
    v = t.(vn{i});
    if iscell(v)
        s.(vn{i}) = reshape(v, 1, []);
    else
        s.(vn{i}) = arr(v);
    end
end
end

function [line, summary, e] = fullCli(varargin)
% The DCE_RESULT line that dce_cli prints, the struct it returns and the error it raises.
summary = [];
e = [];
txt = evalc('try, summary = dce_cli(varargin{:}); catch e, end');
lines = regexp(strtrim(txt), '\r?\n', 'split');
line = lines{end};
end

% =============================================================================
% Work package M1-B1 (blocking): reference numbers of dce_block for python/dcedesign/block.py
function refB1Blocking(p, here)
% Writes tests/reference/b1:
%   evaluate.json  dce_block(..., 'Evaluate', y) with every option: all diagnostics and the printed summary
%   errors.json    identifier and message of every error
%   tests.json     the searches and the random designs of test_dce_block.m, with what MATLAB found
%   search.json    the blocked designs of the case files (each distinct one once): the given blocks
%                  evaluated as dce_design does it (Info, Extremes), and three searches
% Indices are MATLAB's (columns and levels 1-based), arrays are {size, data}.
outDir = fullfile(p.Out, 'b1');
if ~isfolder(outDir), mkdir(outDir); end
head = struct('toolbox', dd_version(), 'matlab', version);
t0 = tic;

% ---- the hotel design of test_dce_block.m (Bliemer, Hess, Collins & Amaris 2026, Table 2) ----
T2 = [
 1 1 3 3 3 1 0 1 2 0 1 2 1 1
 2 1 1 1 2 0 1 1 2 0 0 2 1 1
 3 1 2 2 2 1 1 1 2 1 2 0 0 0
 4 1 2 1 1 1 0 2 0 1 1 0 2 0
 5 1 2 1 3 1 0 0 1 1 1 1 0 0
 6 1 1 2 1 1 0 1 1 1 2 0 0 0
 7 2 1 2 1 0 2 0 0 1 1 1 1 0
 8 2 3 3 2 0 2 0 0 1 2 2 1 0
 9 2 3 3 3 0 1 2 0 0 0 1 2 1
10 2 2 3 1 1 2 1 1 1 1 2 2 0
11 2 1 2 2 1 2 0 0 0 0 2 2 1
12 2 1 1 1 0 2 1 0 0 0 2 2 1
13 3 3 2 1 0 1 2 1 0 0 0 2 1
14 3 2 1 3 0 1 2 2 1 2 0 1 0
15 3 2 2 2 1 0 2 2 0 1 1 1 1
16 3 1 3 3 0 0 2 2 0 2 0 0 1
17 3 3 3 2 0 1 0 1 1 0 1 0 0
18 3 3 1 3 1 2 0 1 0 2 1 0 1];
blk = T2(:, 2:5);
X = T2(:, 6:14);
names = {'Purpose', 'Price1', 'Stars1', 'Meals1', 'Pool1', 'Price2', 'Stars2', 'Meals2', 'Pool2'};
across = [1 2 3 4 5 2 3 4 5];
priceVal = [240 180 120];
Xi = zeros(18, 2, 7);
for j = 1:2
    off = 1 + 4 * (j - 1);
    pr = reshape(priceVal(X(:, off + 1) + 1), [], 1);
    st = X(:, off + 2);
    me = X(:, off + 3);
    po = X(:, off + 4);
    Xi(:, j, :) = reshape([pr, st == 1, st == 2, me == 1, me == 2, po == 1, pr .* (X(:, 1) == 1)], 18, 1, 7);
end
info = struct('X', Xi, 'beta', [-0.02 0.4 0.7 0.3 0.8 0.3 0]');
meals = {'none'; 'breakfast'; 'all'};

% ---- given blocks, every option ---------------------------------------------------
ev = {};
tg = {'N', 'O', 'B1', 'B2'};
for j = 1:4
    ev{end + 1} = b1Eval(['hotel_' tg{j}], X, 3, struct('Evaluate', blk(:, j), 'Names', {names})); %#ok<AGROW>
    ev{end + 1} = b1Eval(['hotel_' tg{j} '_across'], X, 3, struct('Evaluate', blk(:, j), 'Names', {names}, 'Groups', across)); %#ok<AGROW>
    ev{end + 1} = b1Eval(['hotel_' tg{j} '_ext'], X, 3, struct('Evaluate', blk(:, j), 'Extremes', [2 6])); %#ok<AGROW>
    ev{end + 1} = b1Eval(['hotel_' tg{j} '_across_ext'], X, 3, struct('Evaluate', blk(:, j), 'Groups', across, 'Extremes', [6 2 2])); %#ok<AGROW>
    ev{end + 1} = b1Eval(['hotel_' tg{j} '_info'], X, 3, struct('Evaluate', blk(:, j), 'Info', info)); %#ok<AGROW>
end
for unit = [1e-8 1e8]
    Xu = Xi;
    Xu(:, :, [1 7]) = Xi(:, :, [1 7]) * unit;
    iu = struct('X', Xu, 'beta', info.beta ./ [unit 1 1 1 1 1 unit]');
    ev{end + 1} = b1Eval(sprintf('hotel_B1_info_unit_%g', unit), X, 3, struct('Evaluate', blk(:, 3), 'Info', iu)); %#ok<AGROW>
end
pm = perms(1:3);
for j = 1:6
    ev{end + 1} = b1Eval(sprintf('hotel_N_relabel_%d', j), X, 3, struct('Evaluate', pm(j, blk(:, 1))')); %#ok<AGROW>
end
ev{end + 1} = b1Eval('hotel_sizes_765', X, 3, struct('Evaluate', repelem((1:3)', [7 6 5])));
ev{end + 1} = b1Eval('hotel_sizes_567_across', X, 3, struct('Evaluate', repelem([2 3 1]', [5 6 7]), 'Groups', across, 'Extremes', [2 6]));
ev{end + 1} = b1Eval('hotel_sizes_ignored', X, 3, struct('Evaluate', blk(:, 3), 'BlockSizes', [7 6 5]));
ev{end + 1} = b1Eval('rare_1', [1 2 2 2 2 3 3 3 2 2 3 3]', 3, struct('Evaluate', repelem((1:3)', 4)));
ev{end + 1} = b1Eval('rare_2', [1 1 2 2 3 2 2 2 3 3 2 3]', 3, struct('Evaluate', repelem([1 2 3]', [5 5 2])));
Xc = X;
Xc(:, 5) = 1;
ev{end + 1} = b1Eval('constant_column', Xc, 3, struct('Evaluate', blk(:, 1), 'Extremes', [2 5 6]));
Xc2 = X;
Xc2(:, 6) = 1;
ev{end + 1} = b1Eval('constant_in_group', Xc2, 3, struct('Evaluate', blk(:, 1), 'Groups', across, 'Extremes', [2 6]));
ev{end + 1} = b1Eval('groups_cells', X, 3, struct('Evaluate', blk(:, 2), 'Groups', {{[3 7], [6 2]}}));
ev{end + 1} = b1Eval('groups_cells_ext', X, 3, struct('Evaluate', blk(:, 1), 'Groups', {{[3 7], [6 2], 9}}, 'Extremes', 6));
ev{end + 1} = b1Eval('groups_ids', X, 3, struct('Evaluate', blk(:, 4), 'Groups', [7 3 3 9 9 7 1 1 2]));
ev{end + 1} = b1Eval('require_all_false', X, 3, struct('Evaluate', blk(:, 1), 'RequireAll', false));
ev{end + 1} = b1Eval('require_all_false_ext', X, 3, struct('Evaluate', blk(:, 1), 'RequireAll', false, 'Extremes', [2 6], 'Groups', across));
Xi3 = cat(2, Xi, zeros(18, 1, 7));
av = true(18, 3);
av(3:3:18, 3) = false;
av(5, 1) = false;
ev{end + 1} = b1Eval('info_avail', X, 3, struct('Evaluate', blk(:, 3), 'Info', struct('X', Xi3, 'beta', info.beta, 'avail', av)));
ev{end + 1} = b1Eval('info_singular', X, 3, struct('Evaluate', blk(:, 3), 'Info', struct('X', cat(3, Xi, Xi(:, :, 2)), 'beta', [info.beta; 0]), 'Select', 'info'));
Mi = zeros(6, 2, 5);
Mi(:, 1, :) = reshape([eye(5); ones(1, 5)], 6, 1, 5);
ev{end + 1} = b1Eval('info_lobo_inf', [1 2 1 2 1 2; 1 1 2 2 3 3]', 3, struct('Evaluate', [1 1 2 2 3 3]', 'Info', struct('X', Mi, 'beta', zeros(5, 1))));
ev{end + 1} = b1Eval('names_table', X, 3, struct('Evaluate', blk(:, 1), 'Names', {{'Block', 'Level', 'alt1.price', 'alt1_price', 'x', 'x', 'b.c', 'b.c', 'y'}}));
ev{end + 1} = b1Eval('small_blocks', [repmat((1:4)', 2, 1), repmat((1:2)', 4, 1), (1:8)'], 4, struct('Evaluate', [1 2 3 4 4 3 2 1]', 'Extremes', [1 3]));
ev{end + 1} = b1Eval('one_task_blocks', [1 2 1 2; 1 1 2 2]', 4, struct('Evaluate', (1:4)'));
Xt = array2table(X, 'VariableNames', names);
Xt.Meals1 = meals(X(:, 4) + 1);
Xt.Pool1 = logical(X(:, 5));
ev{end + 1} = b1Eval('table_mixed', Xt, 3, struct('Evaluate', blk(:, 1), 'Extremes', [2 6]));
Xk = array2table(X, 'VariableNames', names);
Xk.Purpose = categorical(Xk.Purpose, [0 1], {'leisure', 'business'});
ev{end + 1} = b1Eval('table_categorical', Xk, 3, struct('Evaluate', blk(:, 3)));
w = head;
w.cases = ev;
writeJson(fullfile(outDir, 'evaluate.json'), w, true);

% ---- errors ------------------------------------------------------------------------
Xn = X;
Xn(3, 2) = NaN;
y1 = blk(:, 1);
yz = y1; yz(1) = 0;
yf = y1; yf(1) = 1.5;
ye = y1; ye(ye == 2) = 1;
er = {};
er{end + 1} = b1Err('names', @() dce_block(X, 3, 'Names', {'a', 'b'}, 'Verbose', false));
er{end + 1} = b1Err('nan', @() dce_block(Xn, 3, 'Verbose', false));
er{end + 1} = b1Err('B', @() dce_block(X(1:2, :), 3, 'Verbose', false));
er{end + 1} = b1Err('evaluate_length', @() dce_block(X, 3, 'Evaluate', [1 2 3 1 2]', 'Verbose', false));
er{end + 1} = b1Err('evaluate_zero', @() dce_block(X, 3, 'Evaluate', yz, 'Verbose', false));
er{end + 1} = b1Err('evaluate_fraction', @() dce_block(X, 3, 'Evaluate', yf, 'Verbose', false));
er{end + 1} = b1Err('evaluate_max', @() dce_block(X, 3, 'Evaluate', min(y1, 2), 'Verbose', false));
er{end + 1} = b1Err('evaluate_empty', @() dce_block(X, 3, 'Evaluate', ye, 'Verbose', false));
er{end + 1} = b1Err('sizes_count', @() dce_block(X, 3, 'BlockSizes', [9 9], 'Verbose', false));
er{end + 1} = b1Err('sizes_sum', @() dce_block(X, 3, 'BlockSizes', [6 6 5], 'Verbose', false));
er{end + 1} = b1Err('sizes_zero', @() dce_block(X, 3, 'BlockSizes', [9 9 0], 'Verbose', false));
er{end + 1} = b1Err('sizes_fraction', @() dce_block(X, 3, 'BlockSizes', [6.5 5.5 6], 'Verbose', false));
er{end + 1} = b1Err('groups_index_zero', @() dce_block(X, 3, 'Groups', {[0 1]}, 'Verbose', false));
er{end + 1} = b1Err('groups_index_high', @() dce_block(X, 3, 'Groups', {[1 10]}, 'Verbose', false));
er{end + 1} = b1Err('groups_index_fraction', @() dce_block(X, 3, 'Groups', {[1.5 2]}, 'Verbose', false));
er{end + 1} = b1Err('groups_twice', @() dce_block(X, 3, 'Groups', {[1 2], [2 3]}, 'Verbose', false));
er{end + 1} = b1Err('groups_length', @() dce_block(X, 3, 'Groups', [1 1 2], 'Verbose', false));
er{end + 1} = b1Err('constant', @() dce_block(ones(6, 2), 2, 'Verbose', false));
er{end + 1} = b1Err('extremes_zero', @() dce_block(X, 3, 'Extremes', 0, 'Verbose', false));
er{end + 1} = b1Err('extremes_high', @() dce_block(X, 3, 'Extremes', 10, 'Verbose', false));
er{end + 1} = b1Err('extremes_fraction', @() dce_block(X, 3, 'Extremes', 1.5, 'Verbose', false));
er{end + 1} = b1Err('extremes_not_numeric', @() dce_block(Xt, 3, 'Extremes', [2 4], 'Verbose', false));
er{end + 1} = b1Err('info_fields', @() dce_block(X, 3, 'Info', struct('X', Xi), 'Verbose', false));
er{end + 1} = b1Err('info_rows', @() dce_block(X, 3, 'Info', struct('X', Xi(1:17, :, :), 'beta', info.beta), 'Verbose', false));
er{end + 1} = b1Err('info_beta', @() dce_block(X, 3, 'Info', struct('X', Xi, 'beta', (1:6)'), 'Verbose', false));
er{end + 1} = b1Err('select', @() dce_block(X, 3, 'Info', info, 'Select', 'information', 'Restarts', 1, 'Verbose', false));
er{end + 1} = b1Err('select_without_info', @() dce_block(X, 3, 'Select', 'best', 'Verbose', false));
% the order of the checks
er{end + 1} = b1Err('order_names_nan', @() dce_block(Xn, 3, 'Names', {'a', 'b'}, 'Verbose', false));
er{end + 1} = b1Err('order_nan_B', @() dce_block(Xn(1:3, :), 4, 'Verbose', false));
er{end + 1} = b1Err('order_B_evaluate', @() dce_block(X(1:2, :), 3, 'Evaluate', [1 2 3 1 2]', 'Verbose', false));
er{end + 1} = b1Err('order_sizes_groups', @() dce_block(X, 3, 'BlockSizes', [9 9], 'Groups', [1 1 2], 'Verbose', false));
er{end + 1} = b1Err('order_groups_extremes', @() dce_block(X, 3, 'Groups', [1 1 2], 'Extremes', 10, 'Verbose', false));
er{end + 1} = b1Err('order_extremes_info', @() dce_block(X, 3, 'Extremes', 10, 'Info', struct('X', Xi), 'Verbose', false));
er{end + 1} = b1Err('order_info_select', @() dce_block(X, 3, 'Info', struct('X', Xi), 'Select', 'best', 'Verbose', false));
% what MATLAB's inputParser and unvalidated options do (the Python function has identifiers of its own for these)
er{end + 1} = b1Err('parser_B_one', @() dce_block(X, 1, 'Verbose', false));
er{end + 1} = b1Err('parser_B_fraction', @() dce_block(X, 2.5, 'Verbose', false));
er{end + 1} = b1Err('parser_B_text', @() dce_block(X, 'three', 'Verbose', false));
er{end + 1} = b1Err('parser_unknown', @() dce_block(X, 3, 'Foo', 1, 'Verbose', false));
er{end + 1} = b1Err('parser_missing_value', @() dce_block(X, 3, 'Seed'));
er{end + 1} = b1Err('restarts_zero', @() dce_block(X, 3, 'Restarts', 0, 'Verbose', false));
w = head;
w.errors = er;
writeJson(fullfile(outDir, 'errors.json'), w, true);

% ---- the searches and the random designs of test_dce_block.m -----------------------------
ts = head;
hs = {};
hs{end + 1} = b1Search('within', X, 3, struct('Names', {names}));
hs{end + 1} = b1Search('across', X, 3, struct('Names', {names}, 'Groups', across));
hs{end + 1} = b1Search('info_tol0', X, 3, struct('Info', info, 'Tolerance', 0));
hs{end + 1} = b1Search('info_tol2', X, 3, struct('Info', info, 'Tolerance', 2));
hs{end + 1} = b1Search('info_default', X, 3, struct('Info', info));
hs{end + 1} = b1Search('info_balance', X, 3, struct('Info', info, 'Select', 'balance'));
hs{end + 1} = b1Search('extremes', X, 3, struct('Names', {names}, 'Extremes', [2 6]));
hs{end + 1} = b1Search('sizes_765', X, 3, struct('BlockSizes', [7 6 5]));
hs{end + 1} = b1Search('across_extremes', X, 3, struct('Groups', across, 'Extremes', [2 6]));
hs{end + 1} = b1Search('no_polish', X, 3, struct('Polish', false, 'Restarts', 20, 'Iterations', 200));
hs{end + 1} = b1Search('no_accept_equal', X, 3, struct('AcceptEqual', false));
hs{end + 1} = b1Search('require_all_false', X, 3, struct('RequireAll', false));
hs{end + 1} = b1Search('seed_7', X, 3, struct('Seed', 7));
hs{end + 1} = b1Search('table_categorical', Xk, 3, struct());
ts.hotel = hs;

st = rng;                               % test_dce_block.m draws the designs of its test 3 from the global stream
cfgs = {12, 3, [2 3 3 4 2 3]; 12, 2, [2 3 4 3 2 4 3]; 12, 4, [3 2 3 2 3]};
ex = {};
for c = 1:size(cfgs, 1)
    [S, B, Lk] = cfgs{c, :};
    Pall = b1Partitions(S, B);
    Sb = (S / B) * ones(1, B);
    for seed = 1:3
        rng(100 * c + seed, 'twister');
        Xr = zeros(S, numel(Lk));
        for k = 1:numel(Lk)
            Xr(:, k) = repmat((1:Lk(k))', S / Lk(k), 1);
            Xr(:, k) = Xr(randperm(S), k);
        end
        h2all = zeros(size(Pall, 2), 1);
        mall = h2all;
        for j = 1:size(Pall, 2)
            [h2all(j), mall(j)] = b1RefObjective(Xr, Pall(:, j), B, Sb);
        end
        hmax = sqrt(B * sum(Lk - 1));
        q = struct('config', c, 'seed', seed, 'B', B, 'partitions', size(Pall, 2));
        q.X = arr(Xr);
        q.psiOpt = 100 * (1 - sqrt(min(h2all)) / hmax);
        q.mOpt = min(mall);
        q.psiLex = 100 * (1 - sqrt(min(h2all(mall == q.mOpt))) / hmax);
        [~, o1] = dce_block(Xr, B, 'RequireAll', false, 'Restarts', 50, 'Iterations', 500, 'Verbose', false);
        [y2, o2] = dce_block(Xr, B, 'Restarts', 50, 'Iterations', 500, 'Verbose', false);
        [h2c, mc] = b1RefObjective(Xr, y2, B, Sb);
        q.search1 = b1Out(o1, false);
        q.search2 = b1Out(o2, false);
        q.refPsi2 = 100 * (1 - sqrt(h2c) / hmax);
        q.refMiss2 = mc;
        ex{end + 1} = q; %#ok<AGROW>
    end
end
rng(st);
ts.exhaustive = ex;

P9 = b1Partitions(9, 3);
rs6 = RandStream('mt19937ar', 'Seed', 6);
pg = {};
for i = 1:8
    Xr = [randi(rs6, 4, 9, 2) randi(rs6, 2, 9, 2)];
    refm = zeros(1, size(P9, 2));
    for j = 1:size(P9, 2)
        refm(j) = b1RefMissing(Xr, P9(:, j), 3, [1 1 2 2], [1 2]);
    end
    [yG, oG] = dce_block(Xr, 3, 'Groups', [1 1 2 2], 'Extremes', [1 2], 'Restarts', 30, 'Iterations', 300, 'Verbose', false);
    q = struct('minMissing', min(refm), 'refMissing', b1RefMissing(Xr, yG, 3, [1 1 2 2], [1 2]));
    q.X = arr(Xr);
    q.search = b1Out(oG, false);
    pg{end + 1} = q; %#ok<AGROW>
end
ts.pooled = pg;
P7 = nchoosek(1:7, 4);
ub = {};
for i = 1:40
    Xr = [randi(rs6, 2, 7, 1) randi(rs6, 3, 7, 1) randi(rs6, 2, 7, 1)];
    q = struct('skipped', true);
    q.X = arr(Xr);
    if numel(unique(Xr(:, 1))) >= 2 && numel(unique(Xr(:, 2))) >= 3 && numel(unique(Xr(:, 3))) >= 2
        Lk = max(Xr);
        h2 = zeros(1, size(P7, 1));
        for j = 1:size(P7, 1)
            yy = 2 * ones(7, 1);
            yy(P7(j, :)) = 1;
            h2(j) = b1RefObjective(Xr, yy, 2, [4 3]);
        end
        [~, oB] = dce_block(Xr, 2, 'Evaluate', yy, 'Verbose', false);
        q.skipped = false;
        q.bestPsi = 100 * (1 - sqrt(min(h2)) / sqrt(2 * sum(Lk - 1)));
        q.PsiBound = oB.PsiBound;
    end
    ub{end + 1} = q; %#ok<AGROW>
end
ts.bound = ub;
writeJson(fullfile(outDir, 'tests.json'), ts, true);

% ---- the blocked designs of the case files ----------------------------------------------
caseDir = fullfile(p.Out, 'cases');
if isempty(dir(fullfile(caseDir, '*.json')))
    caseDir = fullfile(here, 'tests', 'reference', 'cases');
end
files = dir(fullfile(caseDir, '*.json'));
fn = sort({files.name});
seen = containers.Map('KeyType', 'char', 'ValueType', 'double');
sr = {};
nFail = 0;
for i = 1:numel(fn)
    c = jsondecode(fileread(fullfile(caseDir, fn{i})));
    if ~isfield(c, 'designs') || isempty(c.designs)
        continue
    end
    dl = aslist(c.designs);
    for j = 1:numel(dl)
        d = dl{j};
        if ~isfield(d, 'blockingOfDceBlock') || ~isfield(d, 'values') || isfield(d.blockingOfDceBlock, 'error')
            continue
        end
        tagName = [c.id '/' d.tag];
        try
            V = unarr(d.values);
            y = unarr(d.blocks);
            S = size(V, 1);
            B = max(y);
            spec = c.spec;
            spec.rows = S;
            spec.blocks = B;
            C = dd_compile(spec, true, accumarray(y, 1));
            D = dd_tolevels(C, V, 'The design');
            Mm = C.model(1);
            inf1 = struct('X', permute(dd_X(Mm, D), [3 1 2]), 'beta', dd_beta0(Mm));
            lin = dd_lincols(C);
            key = jsonencode({V, y, find(lin), inf1.beta, inf1.X});
            if isKey(seen, key)
                sr{seen(key)}.cases{end + 1} = tagName;
                continue
            end
            q = struct('B', B);
            q.cases = {tagName};
            q.names = reshape(C.colName, 1, []);
            q.V = arr(V);
            q.y = arr(y);
            q.extremes = arr(find(lin));
            q.info = struct('X', arr(inf1.X), 'beta', arr(inf1.beta));
            base = {'Names', C.colName, 'Verbose', false, 'Seed', 1};
            if any(lin)
                base = [base {'Extremes', find(lin)}]; %#ok<AGROW>
            end
            eff = {'Restarts', 30, 'Iterations', max(1000, 20 * S)};
            [~, o] = dce_block(V, B, base{:}, 'Evaluate', y, 'Info', inf1, eff{:});     % blockDesign(C, D, o, y0) of dce_design
            q.evaluate = b1Out(o, false);
            [~, o] = dce_block(V, B, base{:}, 'Info', inf1, eff{:});                    % blockDesign(C, D, o) of dce_design
            q.design = b1Out(o, false);
            [~, o] = dce_block(V, B, base{:}, eff{:});                                  % as dce_orthogonal calls it: balance only
            q.balance = b1Out(o, false);
            if mod(numel(sr), 3) == 0
                [~, o] = dce_block(V, B, 'Verbose', false);                             % all defaults
                q.plain = b1Out(o, false);
            end
            sr{end + 1} = q; %#ok<AGROW>
            seen(key) = numel(sr);
        catch err
            nFail = nFail + 1;
            fprintf('REF b1 %-40s FAILED  %s: %s\n', tagName, err.identifier, err.message);
        end
    end
end
w = head;
w.designs = sr;
writeJson(fullfile(outDir, 'search.json'), w, true);
fprintf('REF b1 blocking: %d evaluations, %d errors, %d distinct blocked designs (%d failed), %.1f s\n', ...
    numel(ev), numel(er), numel(sr), nFail, toc(t0));
end

function r = b1Eval(id, X, B, opts)
% dce_block for given blocks ('Evaluate' is among opts): the diagnostics, the warning and the printed summary.
r = struct('id', id, 'B', B);
r.X = b1X(X);
r.options = b1Opts(opts);
a = nv(opts);
o = [];
lastwarn('');
txt = evalc('[~, o] = dce_block(X, B, a{:});');
[wmsg, wid] = lastwarn;
r.warning = struct('identifier', wid, 'message', wmsg);
r.summary = txt;
r.out = b1Out(o, true);
end

function r = b1Search(id, X, B, opts)
% A search of dce_block with its printed summary.
r = struct('id', id, 'B', B);
r.X = b1X(X);
r.options = b1Opts(opts);
a = nv(opts);
o = [];
txt = evalc('[~, o] = dce_block(X, B, a{:});');
r.summary = txt;
r.out = b1Out(o, false);
end

function r = b1Err(id, f)
r = struct('id', id, 'identifier', '', 'message', '');
try
    f();
catch err
    r.identifier = err.identifier;
    r.message = err.message;
end
end

function q = b1X(X)
% A matrix as an array; a table as its names and columns (text columns as lists of words).
if istable(X)
    q = struct('table', true);
    q.names = X.Properties.VariableNames;
    q.columns = cell(1, width(X));
    for k = 1:width(X)
        x = X{:, k};
        if isnumeric(x) || islogical(x)
            q.columns{k} = arr(x);
        else
            q.columns{k} = reshape(cellstr(x), 1, []);
        end
    end
else
    q = arr(X);
end
end

function q = b1Opts(o)
% The options of a call, with MATLAB's 1-based column indices.
q = struct();
f = fieldnames(o);
for i = 1:numel(f)
    v = o.(f{i});
    switch f{i}
        case 'Groups'
            g = struct();
            if iscell(v)
                g.cells = cellfun(@arr, v, 'UniformOutput', false);
            else
                g.vector = arr(v);
            end
            q.Groups = g;
        case 'Info'
            g = struct();
            g.X = arr(v.X);
            if isfield(v, 'beta'), g.beta = arr(v.beta); end
            if isfield(v, 'avail'), g.avail = arr(v.avail); end
            q.Info = g;
        case 'Names'
            q.Names = reshape(cellstr(v), 1, []);
        case 'Select'
            q.Select = v;
        otherwise
            q.(f{i}) = arr(v);
    end
end
end

function s = b1Out(o, full)
% The second output of dce_block; tables as structs of columns. full: with the table of counts.
s = struct();
s.y = arr(o.y);
s.blockSizes = arr(o.blockSizes);
for f = {'Psi', 'h', 'hmax', 'PsiWithin', 'PsiBound', 'PsiWithinBound', 'absentRequired', 'corrNgene', 'designBalanced'}
    s.(f{1}) = o.(f{1});
end
s.CramerV = arr(o.CramerV);
g = struct();
g.groups = cellfun(@arr, o.grouping.groups, 'UniformOutput', false);
g.levels = cellfun(@arr, o.grouping.levels, 'UniformOutput', false);
g.dropped = arr(o.grouping.dropped);
s.grouping = g;
s.names = reshape(o.names, 1, []);
s.levels = cellfun(@arr, o.levels, 'UniformOutput', false);
if full
    c = struct();
    c.names = o.counts.Properties.VariableNames;
    c.data = arr(o.counts{:, :});
    s.counts = c;
end
a = struct();
a.Block = arr(o.absent.Block);
a.Column = reshape(o.absent.Column, 1, []);
a.Level = arr(o.absent.Level);
a.Avoidable = arr(o.absent.Avoidable);
s.absent = a;
e = struct();
e.Block = arr(o.extremes.Block);
e.Column = reshape(o.extremes.Column, 1, []);
e.HasLowest = arr(o.extremes.HasLowest);
e.HasHighest = arr(o.extremes.HasHighest);
s.extremes = e;
if isempty(o.info)
    s.info = [];
else
    q = struct();
    q.I = arr(o.info.I);
    q.Derror = o.info.Derror;
    for f = {'share', 'DerrorLOBO', 'blockRank', 'DerrorBlock', 'LOBOratio'}
        q.(f{1}) = arr(o.info.(f{1}));
    end
    s.info = q;
end
c = struct();
if height(o.candidates) > 0
    vn = o.candidates.Properties.VariableNames;
    for i = 1:numel(vn)
        c.(vn{i}) = arr(o.candidates.(vn{i}));
    end
end
s.candidates = c;
q = o.search;
q.restartPsi = arr(q.restartPsi);
q.groupWarnings = reshape(q.groupWarnings, 1, []);
s.search = q;
end

function P = b1Partitions(S, B)
% All partitions of tasks 1..S into B unlabelled blocks of equal size (allPartitions of test_dce_block.m).
P = b1EnumRec(zeros(S, 1), (1:S)', 1, S / B);
end

function P = b1EnumRec(y, rest, b, m)
if isempty(rest)
    P = y;
    return
end
first = rest(1);
others = rest(2:end);
combs = nchoosek(others, m - 1);
P = [];
for i = 1:size(combs, 1)
    members = [first; combs(i, :)'];
    yy = y;
    yy(members) = b;
    P = [P, b1EnumRec(yy, setdiff(rest, members), b + 1, m)]; %#ok<AGROW>
end
end

function [h2, miss] = b1RefObjective(Xc, y, B, Sb)
% refObjective of test_dce_block.m: an independent implementation of the balance measure.
h2 = 0;
miss = 0;
for k = 1:size(Xc, 2)
    L = max(Xc(:, k));
    for b = 1:B
        n = accumarray(Xc(y == b, k), 1, [L 1])';
        Rr = L * n / Sb(b);
        h2 = h2 + mean((Rr - 1).^2);
        if Sb(b) >= L
            miss = miss + nnz(n == 0);
        end
    end
end
end

function m = b1RefMissing(Xc, y, B, gid, ext)
% refMissing of test_dce_block.m: required cells without a task.
m = 0;
for b = 1:B
    for g = unique(gid)
        lev = unique(Xc(:, gid == g));
        in = Xc(y == b, gid == g);
        if numel(in) >= numel(lev)
            m = m + nnz(~ismember(lev, in));
        end
    end
    for k = ext
        m = m + nnz(~ismember([min(Xc(:, k)) max(Xc(:, k))], Xc(y == b, k)));
    end
end
end

% =============================================================================
% Work package M2-D1 of the Python port: draws (python/dcedesign/draws.py).
function d1Reference(here, p, cases)
% tests/reference/d1/draws.json          the uniform points of dd_draws; for hand-made models the
%                                        whole output of dd_draws with the uniform points behind
%                                        every stream; the draws per choice sequence; the
%                                        information of a subset of prior draws
% tests/reference/d1/evaluate.json       bayes: the cases with Bayesian priors, evaluated with the
%                                        default numbers of draws, for several seeds; halton: the
%                                        mixed logit cases evaluated as in their case file, but
%                                        with Halton draws (which Python makes number for number)
% Only this part: dce_dev_reference('Only', '^d1_draws$', 'Out', folder)
out = fullfile(p.Out, 'd1');
if ~isfolder(out), mkdir(out); end
t0 = tic;
s = struct('toolbox', dd_version(), 'matlab', version);

% ---- uniform points: method, n, d, seed of the stream
% (a stream seed that is a multiple of 2^32 - 1 becomes 0; 'sobol' with more than 1111 dimensions gives Halton points)
pts = {'halton', 64, 4, 7921; 'halton', 500, 3, 12345; 'halton', 17, 1, 2^32 - 1; 'halton', 40, 30, 99; ...
    'halton', 5, 3, 2^33 + 11; 'sobol', 1, 1112, 6; 'sobol', 64, 4, 7921; 'sobol', 512, 4, 1; 'sobol', 1000, 2, 3; 'sobol', 100, 3, 4};
s.points = cell(1, size(pts, 1));
for i = 1:size(pts, 1)
    q = struct('method', pts{i, 1}, 'n', pts{i, 2}, 'd', pts{i, 3}, 'seed', pts{i, 4});
    q.u = arr(d1Points(q.n, q.d, q.seed, q.method));
    s.points{i} = q;
end

% ---- whole sets of draws for hand-made models. Priors: one row [dist a b] per coefficient
bpA = [0 0.5 0; 1 0.3 0.1; 1 -1 0.2; 2 -2 -1; 0 0.8 0; 2 0.1 0.5];
rdA = [0 1 2 2 3 4];
rsA = [1 1 1 -1 1 1];
spA = [0 0 0; 0 0.4 0; 1 0.2 0.25; 2 0.2 0.6; 0 0.3 0; 2 0 1];      % N(0.2, 0.25): a fifth of the draws is below zero
bpB = [1 0.2 0.25; 0 0.3 0; 2 -0.02 -0.004];
rpA = d1Model('rp', 'mean', bpA, rdA, rsA, spA);
paA = d1Model('rppanel', 'mean', bpA, rdA, rsA, spA);
paF = d1Model('rppanel', 'fixed', bpA, rdA, rsA, spA);
mnB = d1Model('mnl', 'median', bpB, [], [], []);
rp0 = d1Model('rp', 'mean', bpB, [], [], []);                        % no coefficient is random
pa0 = d1Model('rppanel', 'fixed', bpB, [], [], []);
% multinomial-logit surrogate of a panel model (dd_searchmodel): lognormal coefficients stay marked
bpL = [0 0.5 0; 1 -1 0.2; 2 -2 -1];
suL = d1Model('mnl', 'mean', bpL, [0 2 2], [1 1 -1], zeros(3, 3));
suL.ridx = zeros(1, 0);
suL.Pr = 0;
suL.Pt = suL.P;
suF = suL;
suF.stat = 'fixed';
sets = {};
for method = {'halton', 'sobol'}
    mt = method{1};
    sets{end + 1} = d1Set(['rp_' mt], {rpA}, 8, 8, 16, 2, mt, 0, 0); %#ok<AGROW>
    sets{end + 1} = d1Set(['two_models_' mt], {mnB, paA}, 12, [8 4], 16, 7, mt, 30, 32); %#ok<AGROW>
    sets{end + 1} = d1Set(['stat_fixed_' mt], {paF}, 6, 16, 40, 3, mt, 20, 0); %#ok<AGROW>
end
sets{end + 1} = d1Set('nothing_random_halton', {rp0, pa0}, 4, 8, 10, 4, 'halton', 6, 16);
sets{end + 1} = d1Set('lognormal_surrogate_halton', {suL, suF}, 4, 8, 1, 9, 'halton', 0, 0);
sets{end + 1} = d1Set('large_seed_halton', {paA}, 5, 4, 16, 2^32 + 12345, 'halton', 10, 8);
s.sets = sets;

% ---- draws per choice sequence and pool, from the option value
pa1 = d1Model('rppanel', 'fixed', [0 0.5 0], 1, 1, [0 0.4 0]);
C1 = struct('M', 1, 'S', 2);
C1.model = pa1;
nis = [0 1 3 4 8 15 16 17 31 32 33 64 127 128 1000];
got = zeros(size(nis));
for i = 1:numel(nis)
    DR = dd_draws(C1, 1, 2, 1, 'halton', 0, nis(i));
    got(i) = DR(1).nIS;
end
s.nIS = struct('option', arr(nis), 'nIS', arr(got));

% ---- the cases of the corpus with simulated models: Halton draws of the compiled models,
% and the cases with Bayesian priors evaluated with the default numbers of draws
bayes = {};
halton = {};
compiled = {};
sub = [];
for i = 1:numel(cases)
    id = cases{i}.id;
    file = fullfile(p.Out, 'cases', [id '.json']);
    if ~isfile(file)
        file = fullfile(here, 'tests', 'reference', 'cases', [id '.json']);
    end
    if ~isfile(file), continue; end
    c = jsondecode(fileread(file));
    if ~isfield(c, 'compiled') || ~isfield(c.compiled, 'model') || ~isfield(c, 'designs'), continue; end
    mdl = aslist(c.compiled.model);
    isB = cellfun(@(q) q.isBayes && ~strcmp(q.stat, 'fixed'), mdl);
    types = cellfun(@(q) q.type, mdl, 'UniformOutput', false);
    if ~any(isB) && all(strcmp(types, 'mnl')), continue; end
    if any(strcmp(types, 'rppanel'))
        % costly: two seeds; with 'prior' and Halton draws nothing depends on MATLAB's randn
        runs = {struct('DrawType', 'sobol', 'Seed', 1), struct('DrawType', 'sobol', 'Seed', 2), struct('DrawType', 'halton', 'Seed', 1), ...
            struct('DrawType', 'halton', 'Seed', 1, 'PanelIntegration', 'prior')};
    else
        runs = cell(1, 7);
        for sd = 1:6
            runs{sd} = struct('DrawType', 'sobol', 'Seed', sd);
        end
        runs{7} = struct('DrawType', 'halton', 'Seed', 1);
    end
    ds = aslist(c.designs);
    first = true;
    for k = 1:numel(ds)
        d = ds{k};
        if ~isfield(d, 'values') || ~isfield(d, 'result') || isempty(d.result), continue; end
        V = unarr(d.values);
        y = unarr(d.blocks);
        if first
            % the draws do not depend on the design: once for a case
            first = false;
            C = d1Compile(cases{i}.spec, V, y);
            DR = dd_draws(C, 6, 12, 3, 'halton', 9, 0);
            w = struct('id', id, 'tag', d.tag, 'nBayes', 6, 'nRand', 12, 'seed', 3, 'method', 'halton', 'nSim', 9, 'nIS', 0);
            w.draws = arrayfun(@drawOut, DR, 'UniformOutput', false);
            compiled{end + 1} = w; %#ok<AGROW>
            if any(~strcmp(types, 'mnl'))
                eo = c.evaluate;
                eo.DrawType = 'halton';
                w = struct('id', id, 'tag', d.tag);
                w.run = d1Evaluate(cases{i}.spec, V, y, eo, true);
                halton{end + 1} = w; %#ok<AGROW>
            end
            if isempty(sub) && any(isB) && all(strcmp(types, 'mnl'))
                % information of a subset of the prior draws (subDraws in dd_designinfo)
                o = dd_options(C.spec, 'Verbose', 0);
                D = dd_tolevels(C, V, 'The design');
                DR = dd_draws(C, 12, 1, 5, 'halton', 0, 0);
                rsub = [7 2 12 3];
                sub = struct('id', id, 'tag', d.tag, 'nBayes', 12, 'seed', 5, 'method', 'halton');
                sub.rsub = arr(rsub);
                sub.B = arr(DR(1).B);
                sub.information = arr(dd_designinfo(C, 1, D, y, DR(1), o, rsub));
                sub.informationAll = arr(dd_designinfo(C, 1, D, y, DR(1), o));
            end
        end
        if ~any(isB), continue; end
        w = struct('id', id, 'tag', d.tag);
        w.runs = cell(1, numel(runs));
        for q = 1:numel(runs)
            w.runs{q} = d1Evaluate(cases{i}.spec, V, y, runs{q}, false);
        end
        bayes{end + 1} = w; %#ok<AGROW>
    end
end
s.compiled = compiled;
s.subset = sub;
writeJson(fullfile(out, 'draws.json'), s, true);
b = struct('toolbox', dd_version(), 'matlab', version);
b.bayes = bayes;
b.halton = halton;
writeJson(fullfile(out, 'evaluate.json'), b, true);
fprintf('REF d1: %d point sets, %d sets of draws, %d compiled cases, %d Bayesian designs, %d Halton evaluations  %6.1f s\n', ...
    numel(s.points), numel(sets), numel(compiled), numel(bayes), numel(halton), toc(t0));
end

function g = d1Evaluate(spec, V, y, opts, withInformation)
% dce_evaluate with the options opts: the values that a comparison of simulated results needs.
a = nv(opts);
if ~isempty(y), a = [{'Blocks', y(:)}, a]; end
t1 = tic;
r = dce_evaluate(spec, V, 'Verbose', 0, a{:});
g = struct('options', opts, 'seconds', toc(t1), 'objective', r.objective);
g.models = cell(1, numel(r.models));
for m = 1:numel(r.models)
    mm = r.models(m);
    q = struct('name', mm.name, 'type', mm.type, 'stat', mm.stat, 'method', mm.method, 'Derror', mm.Derror, ...
        'Aerror', mm.Aerror, 'DerrorFixed', mm.DerrorFixed, 'AerrorFixed', mm.AerrorFixed, 'criterion', mm.criterion, 'bayes', mm.bayes);
    if withInformation
        q.information = arr(mm.information);
        q.panelIntegration = pdgOut(mm.panelIntegration);
    end
    g.models{m} = q;
end
end

function C = d1Compile(spec, V, y)
% The specification compiled as dce_evaluate does for the design V with the blocks y.
spec.rows = size(V, 1);
sizes = [];
if ~isempty(y)
    [~, ~, y] = unique(y);
    spec.blocks = max(y);
    sizes = accumarray(y, 1);
elseif isfield(spec, 'blocks')
    spec = rmfield(spec, 'blocks');
end
C = dd_compile(spec, true, sizes);
end

function u = d1Points(n, d, ss, method)
% The n-by-d points that uniformPoints(n, d, ss, method) returns inside dd_draws, without
% rounding: a uniform prior on (0, 1) hands its point on unchanged, and model 1 takes the
% points of its priors from the stream with the seed "seed + 7919".
u = zeros(n, d);
if n == 0 || d == 0
    return
end
C = struct('M', 1, 'S', 1);
C.model = d1Model('mnl', 'mean', repmat([2 0 1], d, 1), [], [], []);
DR = dd_draws(C, n, 1, ss - 7919, method, 0, 0);
u = DR(1).B';
end

function Mm = d1Model(type, stat, bp, rdist, rsign, sp)
% The fields of a compiled model that dd_draws, dd_betas and dd_beta0 read. bp, sp: one row
% [dist a b] per coefficient, as dd_parseprior returns them (0: the fixed value a; 1: normal
% with mean a and standard deviation b; 2: uniform between a and b).
P = size(bp, 1);
if isempty(rdist)
    rdist = zeros(P, 1);
    rsign = ones(P, 1);
    sp = zeros(P, 3);
end
Mm = struct('name', 'm', 'type', type, 'stat', stat, 'P', P);
[Mm.b0, Mm.bdist, Mm.ba, Mm.bb] = d1Prior(bp);
Mm.rdist = rdist(:);
Mm.rsign = rsign(:);
[Mm.s0, Mm.sdist, Mm.sa, Mm.sb] = d1Prior(sp);
Mm.ridx = find(Mm.rdist > 0)';
Mm.Pr = numel(Mm.ridx);
Mm.Pt = P + Mm.Pr;
Mm.lap = [];
Mm.pcov = [];           % no correlated prior (dd_draws of 0.6.0 reads the field)
end

function [mu, dist, a, b] = d1Prior(q)
dist = q(:, 1);
a = q(:, 2);
b = q(:, 3);
mu = a;
mu(dist == 2) = (a(dist == 2) + b(dist == 2)) / 2;
end

function q = d1Set(id, models, S, nBayes, nRand, seed, method, nSim, nIS)
% dd_draws for hand-made models: every field, and the uniform points of the three
% quasi-random streams of every model (dd_draws: prior, coefficients, respondents).
C = struct('M', numel(models), 'S', S);
C.model = [models{:}];
DR = dd_draws(C, nBayes, nRand, seed, method, nSim, nIS);
q = struct('id', id, 'S', S, 'nRand', nRand, 'seed', seed, 'method', method, 'nSim', nSim, 'nIS', nIS);
q.nBayes = arr(nBayes);
q.models = cell(1, C.M);
q.draws = cell(1, C.M);
for m = 1:C.M
    Mm = C.model(m);
    w = struct('type', Mm.type, 'stat', Mm.stat, 'P', Mm.P, 'Pr', Mm.Pr);
    for f = {'b0', 'bdist', 'ba', 'bb', 'rdist', 'rsign', 's0', 'sdist', 'sa', 'sb', 'ridx'}
        w.(f{1}) = arr(Mm.(f{1}));
    end
    q.models{m} = w;
    d = DR(m);
    w = struct('R', d.R, 'nIS', d.nIS, 'fill', d.fill);
    for f = {'B', 'Sg', 'eta', 'etaSim', 'uSim'}
        w.(f{1}) = arr(d.(f{1}));
    end
    w.Beta = arr(cat(3, d.Beta{:}));                % P-by-Rr-by-R
    w.dmu = arr(cat(3, d.dmu{:}));
    w.dsig = arr(cat(3, d.dsig{:}));                % Pr-by-Rr-by-R
    w.zISsize = arr(size(d.zIS));
    if ~isempty(d.zIS)
        w.zISmean = arr(reshape(mean(d.zIS, 2), Mm.Pr, 2));
        w.zISstd = arr(reshape(std(d.zIS, 0, 2), Mm.Pr, 2));
    end
    nd = nnz(Mm.bdist > 0) + nnz(Mm.sdist(Mm.ridx) > 0);
    w.uPrior = arr(zeros(0, nd));
    if nd > 0 && ~strcmp(Mm.stat, 'fixed')
        w.uPrior = arr(d1Points(d.R, nd, seed + 7919 * m, method));
    end
    w.uEta = arr(zeros(0, Mm.Pr));
    w.uRespondents = arr(zeros(0, Mm.Pr));
    if ~strcmp(Mm.type, 'mnl')
        w.uEta = arr(d1Points(nRand, Mm.Pr, seed + 104729 * m + 1, method));
        if strcmp(Mm.type, 'rppanel') && nSim > 0
            w.uRespondents = arr(d1Points(nSim, Mm.Pr, seed + 15485863 * m + 2, method));
        end
    end
    q.draws{m} = w;
end
end

% =============================================================================
% Work package M6-A1 of the Python port (python/dcedesign/advice.py): the remarks of dd_advice
% that the case files do not reach. Reads tests/reference/a1/specs.json (written by make_specs.py
% in that folder, which explains its parts) and the designs of tests/reference/designs; writes
% <Out>/a1/advice.json. dce_dev_reference('Only', '^a1_', 'Out', folder) runs this section alone.
function adviceReference(p, cases)
if ~isempty(p.Only) && isempty(regexp('a1_advice', p.Only, 'once'))
    return
end
src = fullfile(fileparts(mfilename('fullpath')), 'tests', 'reference');
in = jsondecode(fileread(fullfile(src, 'a1', 'specs.json')));
% the reference designs: those of this run when it wrote any, otherwise those of the repository
dfile = @(id) adviceFile(fullfile(p.Out, 'designs', [id '.json']), fullfile(src, 'designs', [id '.json']));
ids = cellfun(@(c) c.id, cases, 'UniformOutput', false);
out = struct('toolbox', dd_version(), 'matlab', version);
out.written = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
failed = 0;

% ---- how MATLAB writes numbers (the texts use %.0f, %.1f, %.4g, %.5g, %.2g, %g and %d)
pr = struct();
v = [0.5 1.5 2.5 3.5 12.5 87.5 7812.5 1234.5 0.49999999999999994 1e15 NaN Inf -Inf 3.125 6.25 99.95 0.05 82.65];
pr.f = arr(v);
pr.f0 = arrayfun(@(x) sprintf('%.0f', x), v, 'UniformOutput', false);
pr.f1 = arrayfun(@(x) sprintf('%.1f', x), v, 'UniformOutput', false);
v = [1234.5 0.12345 12345 1e-5 123456 1.2345e-5 0.3 40 -0.0125 1e5 99995 2.5 1000.5 1/3 0.03125 0.045 0.125 20/3 8.5 1e6 NaN Inf -Inf];
pr.g = arr(v);
pr.g2 = arrayfun(@(x) sprintf('%.2g', x), v, 'UniformOutput', false);
pr.g4 = arrayfun(@(x) sprintf('%.4g', x), v, 'UniformOutput', false);
pr.g5 = arrayfun(@(x) sprintf('%.5g', x), v, 'UniformOutput', false);
pr.g6 = arrayfun(@(x) sprintf('%g', x), v, 'UniformOutput', false);
v = [3 2.5 0 -4 1e10 2^53 1e20 NaN Inf -Inf];
pr.d = arr(v);
pr.dText = arrayfun(@(x) sprintf('%d', x), v, 'UniformOutput', false);
out.probes = pr;

% ---- specifications: the advice of dce_check, the messages of dd_identify, evaluated designs
specs = aslist(in.specs);
out.specs = cell(1, numel(specs));
for i = 1:numel(specs)
    c = specs{i};
    rec = struct('id', c.id, 'about', c.about);
    rec.spec = c.spec;
    try
        info = dce_check(c.spec);
        rec.check = adviceOut(info.advice);
        C = dd_compile(c.spec);
        [msg, stop] = dd_identify(C);
        rec.identify = struct();
        rec.identify.msg = msg(:)';
        rec.identify.stop = stop(:)';
        rec.designs = {};
        kinds = aslist(c.designs);
        for q = 1:numel(kinds)
            [V, y] = adviceDesign(C, kinds{q}.kind, false);
            a = {};
            if ~isempty(y), a = {'Blocks', y}; end
            r = dce_evaluate(c.spec, V, 'Verbose', 0, a{:});
            dz = struct('kind', kinds{q}.kind);
            dz.values = arr(V);
            dz.blocks = arr(y);
            dz.result = adviceResult(r);
            rec.designs{end + 1} = dz;
        end
    catch err
        failed = failed + 1;
        rec.error = errOut(err);
        fprintf('REF a1 %-34s FAILED  %s: %s\n', c.id, err.identifier, err.message);
    end
    out.specs{i} = rec;
end

% ---- results of dce_design: the evaluation of every reference design with its search and blocking
out.searched = {};
for i = 1:numel(cases)
    file = dfile(cases{i}.id);
    if ~isfile(file), continue; end
    g = jsondecode(fileread(file));
    if isfield(g, 'error'), continue; end
    rec = struct('caseId', cases{i}.id, 'tag', 'search');
    try
        [r, C, V, y] = adviceEvaluate(cases{i}, 'search', dfile, [], []);
        r.search = g.search;
        r.blocking = g.blocking;
        rec.values = arr(V);
        rec.blocks = arr(y);
        rec.advice = adviceOut(dd_advice(C, r));
    catch err
        failed = failed + 1;
        rec.error = errOut(err);
        fprintf('REF a1 %-34s FAILED  %s: %s\n', ['searched ' cases{i}.id], err.identifier, err.message);
    end
    out.searched{end + 1} = rec;
end

% ---- designs of the cases under other evaluation options
evs = aslist(in.evaluations);
out.evaluations = cell(1, numel(evs));
for i = 1:numel(evs)
    e = evs{i};
    rec = e;
    try
        y = [];
        if isfield(e, 'blocks'), y = e.blocks(:); end
        [r, ~, V, y] = adviceEvaluate(cases{strcmp(ids, e.caseId)}, e.tag, dfile, e.options, y);
        rec.values = arr(V);
        rec.blocks = arr(y);
        rec.result = adviceResult(r);
    catch err
        failed = failed + 1;
        rec.error = errOut(err);
        fprintf('REF a1 %-34s FAILED  %s: %s\n', e.id, err.identifier, err.message);
    end
    out.evaluations{i} = rec;
end

% ---- results with fields set by hand
pts = aslist(in.patches);
out.patches = cell(1, numel(pts));
for i = 1:numel(pts)
    pt = pts{i};
    rec = pt;
    rec.set = aslist(pt.set);
    try
        [r, C, V, y] = adviceEvaluate(cases{strcmp(ids, pt.caseId)}, pt.tag, dfile, [], []);
        if pt.search
            g = jsondecode(fileread(dfile(pt.caseId)));
            r.search = g.search;
            r.blocking = g.blocking;
        end
        for q = 1:numel(rec.set)
            st = rec.set{q};
            if isfield(st, 'remove') && ~isempty(st.remove)
                eval(sprintf('r.%s = rmfield(r.%s, st.remove);', st.path, st.path));
            else
                val = st.value; %#ok<NASGU>
                eval(sprintf('r.%s = val;', st.path));
            end
        end
        rec.values = arr(V);
        rec.blocks = arr(y);
        rec.advice = adviceOut(dd_advice(C, r));
    catch err
        failed = failed + 1;
        rec.error = errOut(err);
        fprintf('REF a1 %-34s FAILED  %s: %s\n', pt.id, err.identifier, err.message);
    end
    out.patches{i} = rec;
end

if ~isfolder(fullfile(p.Out, 'a1')), mkdir(fullfile(p.Out, 'a1')); end
writeJson(fullfile(p.Out, 'a1', 'advice.json'), out, true);
fprintf('REF a1 advice: %d specifications, %d searched designs, %d evaluations, %d patches, %d failed\n', ...
    numel(out.specs), numel(out.searched), numel(out.evaluations), numel(out.patches), failed);
end

function f = adviceFile(a, b)
% The file a if it exists, otherwise b.
f = b;
if isfile(a), f = a; end
end

function [r, C, V, y] = adviceEvaluate(c, tag, dfile, opts, y)
% The evaluation of a design of a case, as oneCase makes it: the design that dce_design made
% (tag 'search', from the file dfile(id)) or the random feasible one (tag 'random'), with the
% options of the case unless opts gives others, and C as dce_evaluate compiles it. y: other blocks.
spec = c.spec;
kind = 'efficient';
if isfield(spec, 'type') && ~isempty(spec.type)
    kind = lower(char(spec.type));
end
specC = spec;
if ~strcmp(kind, 'efficient')
    if ~(isfield(spec, 'rows') && ~isempty(spec.rows)) || ~strcmp(kind, 'full')
        specC.rows = 1e6;
    end
    specC.balance = 'none';
    for f = {'frequency', 'blocks'}
        if isfield(specC, f{1}), specC = rmfield(specC, f{1}); end
    end
end
C0 = dd_compile(specC);
eo = struct();
if isfield(c, 'evaluate')
    eo = c.evaluate;
elseif any(~strcmp({C0.model.type}, 'mnl')) || any([C0.model.isBayes] & ~strcmp({C0.model.stat}, 'fixed'))
    eo = struct('EvalBayesDraws', 64, 'EvalRandomDraws', 64, 'EvalPanelRespondents', 100, 'PanelIntegration', 'prior');
end
if isstruct(opts)
    eo = opts;
end
if strcmp(tag, 'search')
    g = jsondecode(fileread(dfile(c.id)));
    V = unarr(g.values);
    y0 = unarr(g.blocks);
    if max(y0) < 2, y0 = []; end
else
    [V, y0] = adviceDesign(C0, tag, true);
end
if isempty(y), y = y0; end
a = nv(eo);
if ~isempty(y), a = [{'Blocks', y} a]; end
r = dce_evaluate(spec, V, 'Verbose', 0, a{:});
spec.rows = size(V, 1);
sizes = [];
if ~isempty(y)
    [~, ~, yu] = unique(y);
    spec.blocks = max(yu);
    sizes = accumarray(yu, 1);
elseif isfield(spec, 'blocks')
    spec = rmfield(spec, 'blocks');
end
C = dd_compile(spec, true, sizes);
end

function [V, y] = adviceDesign(C, kind, asCase)
% A design in level values: 'random' (feasible tasks that do not repeat, drawn at random) or 'raw'
% (random tasks), with the seeds of oneCase. asCase: the tasks to draw from are those of oneCase
% (all of them only when they are at most 2500).
K = C.K;
switch kind
    case 'random'
        if asCase && prod(C.L) > 2500
            rs = RandStream('mt19937ar', 'Seed', 20261231);
            Dt = zeros(600, K);
            for k = 1:K
                Dt(:, k) = randi(rs, C.L(k), 600, 1);
            end
        elseif K == 1
            Dt = (1:C.L(1))';
        else
            g = cell(1, K);
            for k = 1:K
                g{k} = 1:C.L(k);
            end
            [g{:}] = ndgrid(g{:});
            Dt = cell2mat(cellfun(@(v) v(:), g, 'UniformOutput', false));
        end
        good = find(dd_rowok(C, Dt) & ~dd_dups(C, Dt));
        rs = RandStream('mt19937ar', 'Seed', 7);
        pick = good(randperm(rs, numel(good), min(C.S, numel(good))));
        pick = pick(mod(0:C.S - 1, numel(pick)) + 1);
        D = Dt(pick, :);
    case 'raw'
        rs = RandStream('mt19937ar', 'Seed', 11);
        D = zeros(C.S, K);
        for k = 1:K
            D(:, k) = randi(rs, C.L(k), C.S, 1);
        end
    otherwise
        error('dce:dev:design', 'Unknown kind of design ''%s''.', kind);
end
[V, y] = valuesOf(C, D);
end

function s = adviceResult(r)
% The fields of a result that dd_advice reads, and its advice.
s = struct('rows', r.rows, 'objective', r.objective);
s.alternatives = reshape(r.alternatives, 1, []);
for f = {'levels', 'blocks', 'probabilities', 'meanShare', 'maxProbability'}
    s.(f{1}) = arr(r.(f{1}));
end
s.models = cell(1, numel(r.models));
for m = 1:numel(r.models)
    mm = r.models(m);
    q = struct('name', mm.name, 'type', mm.type, 'identified', mm.identified, 'DerrorFixed', mm.DerrorFixed, 'Derror', mm.Derror);
    q.parameters = reshape(mm.parameters, 1, []);
    q.inCriterion = arr(mm.inCriterion);
    q.Sestimate = arr(mm.Sestimate);
    q.bayes = mm.bayes;
    q.panelIntegration = pdgOut(mm.panelIntegration);
    s.models{m} = q;
end
s.notes = reshape(r.notes, 1, []);
s.advice = adviceOut(r.advice);
s.spec = r.spec;
end

% =============================================================================
% Work package M1-O1 of the Python port: report and export (python/tests/test_o1_*.py)
function o1Reference(cases, p)
%O1REFERENCE Reference texts and files for the Python port of dce_report and dce_export.
%   <Out>/o1/<id>.json      for every case: the text of dce_report for each of its reference
%                           designs, with the advice and the time stamp of this evaluation
%                           (the rest of the result is in cases/<id>.json; it is repeated here
%                           only when it differs, as for a specification named after a
%                           temporary file) and, for one of them, the files of dce_export as text
%   <Out>/o1/extra_*.json   evaluations with shapes that the cases do not have, with the result
%   <Out>/o1/gen_*.json     results of dce_design (light searches), dce_full and dce_orthogonal:
%                           only these have the fields search and blocking
%   <Out>/o1/INDEX.json     the files, and probes of sprintf, mat2str and writetable
%   'Only' selects here as well; 'Only', '^o1:' writes this folder and no case file. A case
%   file that is not in <Out> is read from tests/reference.
here = fileparts(mfilename('fullpath'));
folder = fullfile(p.Out, 'o1');
if ~isfolder(folder), mkdir(folder); end
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
wanted = @(id) isempty(p.Only) || ~isempty(regexp(id, p.Only, 'once')) || ~isempty(regexp(['o1:' id], p.Only, 'once'));
withSheets = {'example_pilot', 'labels_notes_search', 'two_models', 'scenario', 'exclude_known', 'rp_bayes', 'mnl_plus_panel'};
failed = 0;
for i = 1:numel(cases)
    c = cases{i};
    if ~wanted(c.id), continue; end
    t0 = tic;
    try
        [ds, evalArgs] = o1CaseDesigns(c.id, p, here);
        if isempty(ds), continue; end
        pick = mod(i - 1, numel(ds)) + 1;       % the design whose files are kept: another tag from case to case
        out = struct('id', c.id, 'toolbox', dd_version(), 'matlab', version);
        out.designs = cell(1, numel(ds));
        for q = 1:numel(ds)
            d = ds{q};
            args = evalArgs;
            if ~isempty(d.y), args = [{'Blocks', d.y} args]; end %#ok<AGROW>
            r = dce_evaluate(c.spec, d.V, 'Verbose', 0, args{:});
            same = strcmp(d.name, r.name) && strcmp(d.specHash, r.specHash) && (~isfinite(d.objective) || d.objective == r.objective);
            out.designs{q} = o1Item(r, d.tag, q == pick, tmp, any(strcmp(c.id, withSheets)), ~same);
        end
        writeJson(fullfile(folder, [c.id '.json']), out, true);
        fprintf('REF o1 %-25s ok      %6.1f s\n', c.id, toc(t0));
    catch err
        failed = failed + 1;
        fprintf('REF o1 %-25s FAILED  %s: %s\n', c.id, err.identifier, err.message);
    end
end
ids = {'extra_unequal_blocks', 'extra_one_violation', 'extra_single_column', 'extra_not_identified', 'extra_block_attribute', ...
    'extra_panel_importance', 'extra_panel_design_blocks', 'gen_pilot', 'gen_two_models', 'gen_bayes', 'gen_rp', 'gen_panel', ...
    'gen_mnl_plus_panel', 'gen_full', 'gen_orthogonal', 'gen_exhaustive'};
for i = 1:numel(ids)
    if ~wanted(ids{i}), continue; end
    t0 = tic;
    try
        [r, about] = o1Make(ids{i}, cases, p, here);
        out = struct('id', ids{i}, 'about', about, 'toolbox', dd_version(), 'matlab', version);
        tag = 'evaluated';
        if strncmp(ids{i}, 'gen_', 4), tag = 'generated'; end
        out.designs = {o1Item(r, tag, true, tmp, true, true)};
        writeJson(fullfile(folder, [ids{i} '.json']), out, true);
        fprintf('REF o1 %-25s ok      %6.1f s\n', ids{i}, toc(t0));
    catch err
        failed = failed + 1;
        fprintf('REF o1 %-25s FAILED  %s: %s\n', ids{i}, err.identifier, err.message);
    end
end
idx = struct('toolbox', dd_version(), 'matlab', version);
idx.written = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
d = dir(fullfile(folder, '*.json'));
idx.files = reshape(setdiff({d.name}, {'INDEX.json'}), 1, []);
idx.probes = o1Probes(tmp);
writeJson(fullfile(folder, 'INDEX.json'), idx, true);
fprintf('REF o1: %d files, %d failed\n', numel(idx.files), failed);
end

function [ds, evalArgs] = o1CaseDesigns(id, p, here)
% The reference designs of a case that were evaluated (tag, level values V, blocks y; objective,
% name and specHash of the result) and the options of their evaluation, from the case file.
ds = {};
evalArgs = {};
file = fullfile(p.Out, 'cases', [id '.json']);
if ~isfile(file)
    file = fullfile(here, 'tests', 'reference', 'cases', [id '.json']);
end
if ~isfile(file), return; end
txt = fileread(file, 'Encoding', 'UTF-8');
cf = jsondecode(regexprep(txt, '(?<=[:,\[])(NaN|-?Infinity)(?=[,\]\}])', 'null'));
if isfield(cf, 'evaluate'), evalArgs = nv(cf.evaluate); end
if ~isfield(cf, 'designs') || isempty(cf.designs), return; end
list = aslist(cf.designs);
for i = 1:numel(list)
    d = list{i};
    if ~isfield(d, 'result') || ~isstruct(d.result), continue; end
    q = struct('tag', d.tag, 'objective', NaN, 'name', d.result.name, 'specHash', d.result.specHash);
    q.V = unarr(d.values);
    q.y = unarr(d.blocks);
    if isnumeric(d.result.objective) && isscalar(d.result.objective)
        q.objective = d.result.objective;
    end
    ds{end + 1} = q; %#ok<AGROW>
end
end

function z = o1Item(r, tag, files, tmp, sheets, whole)
% What the tests need of one result: the report and the exported files; the time stamp and the
% advice, which differ from run to run (the advice quotes a measured speed); and the result
% itself when no case file holds it.
z = struct('tag', tag, 'created', r.created);
if whole
    z.result = resultOut(r);
    z.values = arr(r.design{:, 3:end});
    z.blocking = o1Typed(r.blocking);
    z.search = o1Typed(r.search);
else
    z.advice = adviceOut(r.advice);
end
z.report = dce_report(r);
if files
    z.exported = o1Export(r, tmp, sheets);
end
end

function e = o1Export(r, tmp, sheets) %#ok<INUSL>
% The files that dce_export writes, as text (the JSON file without its line ends and
% indentation, with the hash of the file); the workbook, when asked for, as the cells of
% its sheets and with the lines that dce_export prints.
sub = tempname(tmp);
f = struct();
if sheets
    printed = evalc('f = dce_export(r, sub);');
else
    printed = '';
    f = dce_export(r, sub, 'Formats', {'csv', 'txt', 'json'}, 'Verbose', false);
end
e = struct();
e.keys = reshape(fieldnames(f), 1, []);
paths = struct2cell(f);
e.names = cell(1, numel(paths));
for i = 1:numel(paths)
    [~, nm, ex] = fileparts(paths{i});
    e.names{i} = [nm ex];
end
e.printed = strrep(printed, [sub filesep], '');
e.design_csv = o1Read(f.design);
e.long_csv = o1Read(f.long);
e.report_txt = o1Read(f.report);
[txt, bytes] = o1Read(f.json);
e.json = regexprep(txt, '\n\s*', '');
e.jsonBytes = numel(bytes);
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(bytes);
e.jsonSha256 = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'))', 1, []));
if sheets
    sn = sheetnames(f.xlsx);
    e.sheets = cell(1, numel(sn));
    for i = 1:numel(sn)
        s = struct('name', char(sn(i)));
        s.cells = o1Cells(readcell(f.xlsx, 'Sheet', sn(i)));
        e.sheets{i} = s;
    end
end
end

function [txt, bytes] = o1Read(file)
fid = fopen(file, 'r');
bytes = fread(fid, Inf, '*uint8')';
fclose(fid);
txt = native2unicode(bytes, 'UTF-8');
end

function rows = o1Cells(cc)
% The cells of a sheet, row by row; an empty cell is NaN.
rows = cell(1, size(cc, 1));
for a = 1:size(cc, 1)
    row = cc(a, :);
    for b = 1:numel(row)
        if isa(row{b}, 'missing')
            row{b} = NaN;
        elseif isstring(row{b})
            row{b} = char(row{b});
        elseif isdatetime(row{b}) || isduration(row{b})
            row{b} = char(row{b});
        end
    end
    rows{a} = row;
end
end

function v = o1Typed(x)
% A value with its MATLAB type kept, so that the reader can tell what jsonencode would make
% of it: text as text, a cell array as a list, a numeric or logical array as {size, data},
% a scalar struct as an object, any other struct array as {structArray: [...]}, a table as
% {table: {names, columns}}.
if ischar(x)
    v = x;
elseif isstring(x)
    v = char(x);
elseif iscell(x)
    v = cell(1, numel(x));
    for i = 1:numel(x)
        v{i} = o1Typed(x{i});
    end
elseif istable(x)
    t = struct();
    t.names = x.Properties.VariableNames;
    t.columns = cell(1, width(x));
    for i = 1:width(x)
        t.columns{i} = o1Typed(x.(i));
    end
    v = struct();
    v.table = t;
elseif isstruct(x)
    if isscalar(x)
        v = struct();
        f = fieldnames(x);
        for i = 1:numel(f)
            v.(f{i}) = o1Typed(x.(f{i}));
        end
    else
        list = cell(1, numel(x));
        for i = 1:numel(x)
            list{i} = o1Typed(x(i));
        end
        v = struct();
        v.structArray = list;
    end
else
    v = arr(x);
end
end

function [r, about] = o1Make(id, cases, p, here)
% Results for the tests of the report and the export that no case file holds.
caseOf = @(name) cases{find(cellfun(@(c) strcmp(c.id, name), cases), 1)};
switch id
    case 'extra_unequal_blocks'
        about = 'blocks of unequal size: the report lists the sizes; a respondent answers 2.4 tasks on average';
        c = caseOf('example_pilot');
        ds = o1CaseDesigns(c.id, p, here);
        r = dce_evaluate(c.spec, ds{end}.V, 'Verbose', 0, 'Blocks', [1 1 1 2 2 2 3 3 4 4 5 5]);
    case 'extra_one_violation'
        about = 'one task that breaks a rule and one repeated task: jsonencode writes a pair and a number, not lists';
        c = caseOf('base2');
        ds = o1CaseDesigns(c.id, p, here);
        V = ds{1}.V;
        rr = dce_evaluate(c.spec, ds{end}.V, 'Verbose', 0);
        V(1, :) = ds{end}.V(rr.checks.violations(1, 1), :);
        V(3, :) = V(2, :);
        r = dce_evaluate(c.spec, V, 'Verbose', 0);
    case 'extra_single_column'
        about = 'one design column and one parameter: vectors and matrices are numbers in the JSON file; no line on correlations';
        s = struct('name', 'single column', 'rows', 4);
        s.alternatives = {'a', 'sq'};
        s.attributes.x = [1 2 3 4];
        s.fixed.sq.x = 0;
        s.dominance = false;
        s.model.utility = struct('a', 'b*x', 'sq', 'b*x');
        s.model.priors.b = 0.3;
        r = dce_evaluate(s, [1; 2; 3; 4], 'Verbose', 0);
    case 'extra_not_identified'
        about = 'the same constant in both alternatives: not identified, infinite D-error (spI of dce_selftest)';
        s = struct('rows', 4);
        s.alternatives = {'a', 'b'};
        s.attributes.x = [0 1 2];
        s.dominance = false;
        s.model.utility = struct('a', 'asc + b*x', 'b', 'asc + b*x');
        s.model.priors = struct('asc', 0.1, 'b', 0.5);
        r = dce_evaluate(s, [0 1; 1 2; 2 0; 0 2], 'Verbose', 0);
    case 'extra_block_attribute'
        about = 'an attribute called Block, levels such as 1/3, a name with a space and letters outside ASCII';
        s = struct('name', char([104 111 116 101 108 32 380 243 322 119]), 'rows', 4);
        s.alternatives = {'a', 'b'};
        s.attributes = struct('Block', [0 1 2], 'share', [0 1/3 2/3 1]);
        s.dominance = false;
        s.model.utility = struct('a', 'b1*Block + b2*share', 'b', 'b1*Block + b2*share');
        s.model.priors = struct('b1', 0.5, 'b2', -0.3);
        r = dce_evaluate(s, [0 0 1 1/3; 1 1/3 2 1; 2 2/3 0 0; 0 1 1 2/3], 'Verbose', 0);
    case 'extra_panel_importance'
        about = 'panel mixed logit evaluated with importance sampling (the default integration), few draws';
        c = caseOf('panel_blocks_exact');
        ds = o1CaseDesigns(c.id, p, here);
        r = dce_evaluate(c.spec, ds{end}.V, 'Verbose', 0, 'Blocks', ds{end}.y, 'EvalRandomDraws', 64, 'EvalPanelDraws', 32, 'EvalPanelRespondents', 100);
    case 'extra_panel_design_blocks'
        about = 'panel mixed logit with panelUnit design, evaluated with blocks: N counts respondents who answer all rows';
        c = caseOf('panel_unit_design');
        [ds, ev] = o1CaseDesigns(c.id, p, here);
        r = dce_evaluate(c.spec, ds{end}.V, 'Verbose', 0, 'Blocks', [1 1 1 1 2 2 2 2], ev{:});
    case 'gen_exhaustive'
        about = 'dce_design with Method exhaustive on a tiny problem';
        s = struct('name', 'tiny', 'rows', 6);
        s.alternatives = {'a', 'b'};
        s.attributes = struct('x', [0 1 2], 'y', [0 1]);
        s.dominance = false;
        s.model.utility = struct('a', 'b1*x + b2*y', 'b', 'b1*x + b2*y');
        s.model.priors = struct('b1', 0.5, 'b2', -0.4);
        r = dce_design(s, 'Verbose', 0, 'Method', 'exhaustive');
    otherwise
        from = struct('gen_pilot', 'example_pilot', 'gen_two_models', 'two_models', 'gen_bayes', 'water_main_bayes', ...
            'gen_rp', 'rp_four_distributions', 'gen_panel', 'panel_blocks_exact', 'gen_mnl_plus_panel', 'mnl_plus_panel', ...
            'gen_full', 'full_factorial', 'gen_orthogonal', 'orthogonal');
        c = caseOf(from.(id));
        about = ['dce_design for the case ' c.id ' (efficient designs with a light search)'];
        so = struct('Restarts', 2, 'Kicks', 4);
        if isfield(c, 'search') && isstruct(c.search), so = c.search; end
        if isfield(c.spec, 'type') && ~isempty(c.spec.type) && ~strcmpi(c.spec.type, 'efficient'), so = struct(); end
        a = nv(so);
        r = dce_design(c.spec, 'Verbose', 0, a{:});
end
end

function pr = o1Probes(tmp)
% How MATLAB writes numbers in the report, and what writetable stores in a workbook and a text file.
pr = struct();
fm = {'%.0f', '%.1f', '%.2f', '%.3f', '%8.3f', '%.4g', '%.6g', '%10.5g', '%10.4g', '%d', '%g', '%.2g', '%.8g', '%5d', '%-6d|', '%.0f%%'};
vals = [0.5 1.5 2.5 12.5 0.25 0.35 0.125 2.0625 0.00012345 1.0000005 NaN Inf -Inf 4.5 1e10 123456789 0.05 0.15 0.45 1e-5 100000 1234567 ...
    0.000123456789 -0.5 3 12 1e15 1e16 99.5 0.0625 0.375 1.005 2.675 999999.5 0.1 1/3 2/3 49.5 50.5 0.045 0.055 0 -3 7.6129 540.134 1620.4];
pr.formats = fm;
pr.values = arr(vals);
pr.sprintf = cell(1, numel(fm));
for i = 1:numel(fm)
    pr.sprintf{i} = arrayfun(@(v) sprintf(fm{i}, v), vals, 'UniformOutput', false);
end
ms = {[0.5 0.5], [1 2], [1/3 2/3], 1, 0.123456789, [0.123456789 12345.6789 1e-7], [1e6 2.5e10], [NaN Inf 1], [1 2; 3 4], 1e5, 123456, ...
    [0.0001234 100000], [0.25 0.25 0.5]};
pr.matrices = cellfun(@arr, ms, 'UniformOutput', false);
pr.mat2str4 = cellfun(@(v) mat2str(v, 4), ms, 'UniformOutput', false);
pr.mat2str6 = cellfun(@(v) mat2str(v, 6), ms, 'UniformOutput', false);
T = table([1; Inf; -Inf; NaN; 0.1], [true; false; true; false; true], {'a'; ''; '=b'; '1'; 'x,y "z"'}, 'VariableNames', {'N', 'L', 'T'});
file = fullfile(tmp, 'probe.xlsx');
writetable(T, file, 'Sheet', 'P');
pr.workbook = o1Cells(readcell(file, 'Sheet', 'P'));
file = fullfile(tmp, 'probe.csv');
writetable(T, file);
pr.csv = o1Read(file);
end

% =============================================================================
function refNgene(here, p)
% Work package M5-N1 of the Python port: what dce_ngene makes of the scripts in
% tests/reference/n1/scripts.json (written by make_scripts.py in that folder),
% with and without 'Emulate': the specification, its notes and identification,
% the specification as dd_compile reads it, or identifier and message of the
% error. Written to <Out>/n1/ngene.json, with probes.json: results of the
% MATLAB text functions that the translator relies on. Runs when 'Only' is
% empty or matches 'n1_ngene', so that dce_dev_reference('Only', '^n1_ngene$')
% writes nothing but these files, errors.json and INDEX.json.
if ~isempty(p.Only) && isempty(regexp('n1_ngene', p.Only, 'once'))
    return
end
list = aslist(jsondecode(fileread(fullfile(here, 'tests', 'reference', 'n1', 'scripts.json'))));
out = fullfile(p.Out, 'n1');
if ~isfolder(out), mkdir(out); end
tmp = 'n1_ngene_files';         % relative to the current folder, so that no path of this computer gets into the file
if isfolder(tmp), rmdir(tmp, 's'); end
mkdir(tmp);
recs = cell(1, numel(list));
for i = 1:numel(list)
    s = list{i};
    rec = struct('id', s.id, 'about', s.about, 'script', s.script);
    arg = s.script;
    if isfield(s, 'file') && ~isempty(s.file)
        % the script is read from a file in a folder of its own (python/tests/test_n1_ngene.py writes the same files)
        folder = fullfile(tmp, s.id);
        mkdir(folder);
        arg = fullfile(folder, s.file);
        body = s.script;
        if isfield(s, 'fileText') && ~isempty(s.fileText)
            body = s.fileText;
        end
        enc = 'UTF-8';
        if isfield(s, 'encoding') && ~isempty(s.encoding)
            enc = s.encoding;
        end
        ngWrite(arg, body, enc);
        rec.file = s.file;
        rec.fileText = body;
        rec.encoding = enc;
        rec.folder = folder;
        rec.extra = {};
        if isfield(s, 'extra') && ~isempty(s.extra)
            rec.extra = aslist(s.extra);
            for q = 1:numel(rec.extra)
                f = fullfile(folder, rec.extra{q}.name);
                if ~isfolder(fileparts(f)), mkdir(fileparts(f)); end
                ngWrite(f, rec.extra{q}.text, 'UTF-8');
            end
        end
    end
    rec.runs = cell(1, 2);
    for em = [false true]
        run = struct('emulate', em);
        try
            [spec, notes] = dce_ngene(arg, 'Emulate', em);
        catch err
            run.error = errOut(err);
            rec.runs{em + 1} = run;
            continue
        end
        run.spec = spec;
        run.notes = reshape(notes, 1, []);
        run.hash = dd_spechash(spec);
        C = [];
        if ~(isfield(s, 'compile') && isequal(s.compile, false))
            try
                C = dd_compile(ngCompileSpec(spec));
            catch err
                run.compileError = errOut(err);
            end
        end
        if ~isempty(C)
            run.compiled = ngCompiled(C);
        end
        rec.runs{em + 1} = run;
    end
    recs{i} = rec;
end
rmdir(tmp, 's');
writeJson(fullfile(out, 'ngene.json'), recs, true);
writeJson(fullfile(out, 'probes.json'), ngProbes(), true);
fprintf('REF %d Ngene scripts written\n', numel(recs));
end

function ngWrite(file, txt, enc)
bytes = unicode2native(txt, enc);
if strcmpi(enc, 'UTF-16LE')
    bytes = [uint8([255 254]) bytes];           % with a byte order mark
end
fid = fopen(file, 'w');
if fid < 0
    error('dce:dev:write', 'Cannot write %s.', file);
end
fwrite(fid, bytes, 'uint8');
fclose(fid);
end

function pr = ngProbes()
% MATLAB functions that the translator relies on and Python has to copy: input and result.
pr = struct();
S = {'0,5', '1,2,3', ',5', '5,', '1e3', '1d3', '1E3', '1D3', 'inf', 'Inf', '-inf', 'INF', 'iNf', '+inf', 'infinity', 'Infinity', 'nan', 'NaN', '.5', '5.', ...
    '+5', '- 5', '+ 5', '1 2', '', ' ', '1_000', '1e', 'e5', '1e+', '1.2.3', '+-5', '--1', 'true', '1,', '1e400', '1e-400', '1/2', 'pi', '3 ', ' 3', ...
    sprintf('\t3'), sprintf('3\n'), '1e3.5', '1.', '.', '+', '-', '+.e1', '.e3', '5.e3', '-.5', 'Inf2', '5d', '5e', 'd5', '1,e3', 'NaN5', '1.5e-3', '1.5E+3', ...
    '1.5 e3', '-0', '00012', '1,200.5', '1,,2', '1.0e', '0e0', '1e+05', '1 ', '1,2 ', '(1)', '1;', '1e1e1', '- inf', '5 +', '12', '-0.02', '0.30000000000000004', ...
    '1e-2', '2.5e1', '10', '0.1', '1e5d', '1u8', [char(160) '5'], ['5' char(8195)], [char(1633) char(1634)], '0x1F', '2i', '1+2i', 'i', 'infi'};
v = nan(1, numel(S));
c = false(1, numel(S));
for i = 1:numel(S)
    x = str2double(S{i});
    c(i) = ~isreal(x);
    v(i) = real(x);
end
pr.str2double = struct('text', {S}, 'value', arr(v), 'complex', arr(c));
S = {'2, minmax', ' 3', '3.5', '1e1', 'x', '', '.5', '+4', '-2', 'inf', 'Inf', 'NaN', '1d1', '3blocks', '2;', '  2 3', '1.', '1e', '- 2', 'nan3', 'i', '3,4', ...
    '1e+2x', '.', '+', 'infinity', 'INF', '1D1', '-inf', '+inf', '-.5e1', '12.5.3', sprintf('\t\n 7'), 'minsum', '0', '1', '2.5', '0x10', '0b11'};
v = nan(1, numel(S));
f = false(1, numel(S));
for i = 1:numel(S)
    b = sscanf(S{i}, '%f', 1);
    f(i) = ~isempty(b);
    if f(i), v(i) = b; end
end
pr.sscanf = struct('text', {S}, 'found', arr(f), 'value', arr(v));
x = [12.5, 24, 0, -3, 1e10, 1e15, 1e16, 2^53, 2^62, 2^63, 2^64, 1e20, 1e25, Inf, -Inf, NaN, 0.1, -0.5, 1e-5, 123456789.5, 3e9, -2^31, -2^63, -1e20, 4.5, 1e6 + 0.25];
pr.sprintf_d = struct('value', arr(x), 'text', {arrayfun(@(q) sprintf('%d', q), x, 'UniformOutput', false)});
x = [Inf, -Inf, NaN, 0.5, 2, 1e10, 1e-5, 100000, 1000000, 0.1 + 0.2, 0.25, 1/3, 123456789, 0.02, 1e20, 1e-7, 0.020000000000000004, -0.030000000000000002, 0, 12345.678];
pr.sprintf_g = struct('value', arr(x), 'text', {arrayfun(@(q) sprintf('%g', q), x, 'UniformOutput', false)});
pr.sprintf_g.text15 = arrayfun(@(q) sprintf('%.15g', q), x, 'UniformOutput', false);
% ranges as the translator builds them: first:step:last + 1e-9 * step
R = {};
for a = [0 0.1 0.05 1 -1 0.3 -0.45]
    for d = [0.1 0.2 0.3 0.15 0.7 1.5 0.05 -0.1 -0.25 1 2]
        for k = [2 3 6 7 10]
            R{end + 1} = [a, round(a + k * d, 6), d]; %#ok<AGROW>
        end
        R{end + 1} = [a, round(a + 3.5 * d, 6), d]; %#ok<AGROW>
        R{end + 1} = [a, round(a + 4.2 * d, 6), d]; %#ok<AGROW>
    end
end
R = [R, {[0 1 0], [1 0 1], [0 1 -1], [2 2 1], [5 1 -1], [1e9 + 0.5, 1e9 + 2.5, 1], [0 1 1/3], [0.001 0.005 0.001], [0 100 12.5], [1 4 1], [0 1 5], [3 3.9 0.3]}];
q = cell(1, numel(R));
for i = 1:numel(R)
    r = R{i};
    q{i} = struct('range', arr(r), 'levels', arr(r(1):r(3):r(2) + 1e-9 * r(3)));
end
pr.colon = q;
S = {'  a b  ', [char(160) 'a' char(160)], [char(0) 'a' char(0)], [char(8232) 'a' char(8239) char(12288)], [char(133) 'a' char(28) char(31)], ...
    sprintf('\t\n\v\f\r a \r\f\v\n\t'), [char(5760) char(8192) char(8199) 'a' char(8202) char(8287)], '', '   ', [char(65279) 'a']};
pr.strtrim = struct('text', {S}, 'trimmed', {cellfun(@strtrim, S, 'UniformOutput', false)});
S = {{'', 'x.csv'}, {'C:\a', 'sub/x.csv'}, {'C:\a\', '\x.csv'}, {'C:\a', ''}, {'', ''}, {'C:\a', './x.csv'}, {'C:\a', '..\x.csv'}, {'a/b', 'c'}, ...
    {'C:\a', 'C:\b\x.csv'}, {'\\server\share', 'x.csv'}, {'C:\a\\b', 'c\\d.csv'}, {'C:\a', '.\.\x.csv'}, {'rel', 'x y.csv'}};
pr.fullfile = struct('parts', {S}, 'result', {cellfun(@(q) fullfile(q{1}, q{2}), S, 'UniformOutput', false)});
S = {'C:\x\my.script.ngs', 'rel/dir/s.NGS', 'plain', 'C:\x\noext', 'a.ngd', '.ngs', 'C:\x\', 'x\y.tar.gz', 'name.'};
q = cell(1, numel(S));
for i = 1:numel(S)
    [a, b, c] = fileparts(S{i});
    q{i} = {a, b, c};
end
pr.fileparts = struct('file', {S}, 'parts', {q});
x = [-0, 0, 0.5, -0.02, 24, 1e-5, 1e9, 0.30000000000000004, 1/3, 123456.7, 1e5, 1e6, -1e-4];
pr.jsonencode = struct('value', {arrayfun(@(q) sprintf('%.17g', q), x, 'UniformOutput', false)}, 'text', {arrayfun(@(q) jsonencode(q), x, 'UniformOutput', false)});
pr.system = struct('pc', ispc, 'matlab', version, 'namelengthmax', namelengthmax);
end

function specC = ngCompileSpec(spec)
% Other design types are compiled as dce_check and oneCase do: no level balance, no blocks.
specC = spec;
kind = 'efficient';
if isfield(spec, 'type') && ~isempty(spec.type)
    kind = lower(char(spec.type));
end
if ~strcmp(kind, 'efficient')
    rowsGiven = isfield(spec, 'rows') && ~isempty(spec.rows);
    if ~rowsGiven || ~strcmp(kind, 'full')
        specC.rows = 1e6;
    end
    specC.balance = 'none';
    for f = {'frequency', 'blocks'}
        if isfield(specC, f{1}), specC = rmfield(specC, f{1}); end
    end
end
end

function s = ngCompiled(C)
% The part of the compiled specification that a translated script decides
% (compiledOut writes all of it; here 378 scripts are written twice).
s = struct();
for f = {'hash', 'J', 'S', 'B', 'K', 'M', 'criterion', 'constantsIn', 'balance', 'panelUnit', 'unique', 'mirror'}
    s.(f{1}) = C.(f{1});
end
for f = {'notes', 'altNames', 'colName', 'constantNames', 'rejectExpr', 'requireExpr'}
    s.(f{1}) = reshape(C.(f{1}), 1, []);
end
s.L = arr(C.L);
s.w = arr(C.w);
for f = {'levels', 'lo', 'hi'}
    s.(f{1}) = cellfun(@arr, C.(f{1}), 'UniformOutput', false);
end
s.fixed = C.fixed;
s.base = C.base;
s.dom = arr([reshape([C.dom.a], 1, []); reshape([C.dom.b], 1, [])]);     % the pairs compared for dominance
s.model = cell(1, C.M);
for m = 1:C.M
    Mm = C.model(m);
    q = struct();
    for f = {'name', 'type', 'stat', 'isBayes', 'exMode', 'P', 'Pr', 'Peff'}
        q.(f{1}) = Mm.(f{1});
    end
    for f = {'parNames', 'thNames', 'zeroPrior'}
        q.(f{1}) = reshape(Mm.(f{1}), 1, []);
    end
    for f = {'b0', 'bdist', 'ba', 'bb', 'rdist', 'rsign', 's0', 'sdist', 'sa', 'sb', 'eff'}
        q.(f{1}) = arr(Mm.(f{1}));
    end
    s.model{m} = q;
end
end

% =============================================================================
% Work package M1-S1 of the Python port (search basics): dd_precheck, dd_initial, dd_kick,
% dd_searchmodel. Run alone with dce_dev_reference('Only', '^#s1$', 'Out', <a scratch folder>)
% and copy <Out>/s1 to tests/reference/s1.
function refS1(p, cases)
% Reference numbers for python/tests/test_s1.py, written to <Out>/s1:
%   formats.json  how the messages print a share of 4000 random tasks (every possible share)
%   built.json    what dd_precheck, dd_initial and dd_identify say about the constructed
%                 specifications of tests/reference/s1/specs.json (written by hand, the input)
%   cases.json    per efficient case of the corpus: dd_searchmodel, starts of dd_initial and
%                 the changes that dd_kick makes
% The random numbers of dd_initial and dd_kick are MATLAB's own (mrg32k3a with substreams,
% randperm), so the tests compare properties and distributions, not designs.
here = fileparts(mfilename('fullpath'));
out = fullfile(p.Out, 's1');
if ~isfolder(out), mkdir(out); end

f = struct('n', 4000);
f.percent0 = cell(1, 4001);
f.percent1 = cell(1, 4001);
for k = 0:4000
    x = [true(k, 1); false(4000 - k, 1)];
    f.percent0{k + 1} = sprintf('%.0f%%', 100 * mean(x));       % dd_precheck, dd_initial: share of a rule
    f.percent1{k + 1} = sprintf('%.1f%%', 100 * mean(x));       % dd_initial: share of feasible tasks
end
writeJson(fullfile(out, 'formats.json'), f, false);

doc = jsondecode(fileread(fullfile(here, 'tests', 'reference', 's1', 'specs.json')));
list = aslist(doc.specs);
recs = cell(1, numel(list));
for i = 1:numel(list)
    e = list{i};
    t0 = tic;
    rec = struct('id', e.id, 'group', e.group, 'about', e.about);
    rec.spec = e.spec;
    try
        C = dd_compile(e.spec);
    catch err
        rec.error = errOut(err);
        recs{i} = rec;
        continue
    end
    rec.K = C.K;
    rec.S = C.S;
    rec.L = arr(C.L);
    rec.unique = C.unique;
    rec.mirrorPairs = numel(C.mirrorPairs);
    rec.precheck = struct('noStart', s1Precheck(C, false), 'withStart', s1Precheck(C, true));
    if strcmp(e.group, 'initial')
        rec.initial = cell(1, 3);
        for r = 1:3
            rec.initial{r} = s1Start(C, r);
        end
    end
    if strcmp(e.group, 'onecolumn')
        g = cell(1, C.K);
        for k = 1:C.K
            g{k} = 1:C.L(k);
        end
        [g{:}] = ndgrid(g{:});                  % the lines of dd_precheck and dd_identify
        Dall = cell2mat(cellfun(@(v) v(:), g, 'UniformOutput', false));
        rec.ndgridSize = arr(size(g{1}));
        rec.listed = arr(Dall);
        s = struct();
        try
            [msg, stop] = dd_identify(C);
            s.msg = msg(:)';
            s.stop = stop(:)';
        catch err
            s.error = errOut(err);
        end
        rec.identify = s;
        s = struct();
        try
            info = dce_check(e.spec);
            s.feasibleShare = info.feasibleShare;
            s.advice = adviceOut(info.advice);
        catch err
            s.error = errOut(err);
        end
        rec.check = s;
        [w, D] = s1Start(C, 1);
        if ~isempty(D), w.design = arr(D); end
        rec.start = w;
        s = struct();
        try
            r = dce_design(e.spec, 'Verbose', 0, 'Restarts', 2, 'Kicks', 4);
            s.objective = r.objective;
            s.values = arr(r.design{:, 3:end});
            if isstruct(r.search) && isfield(r.search, 'method'), s.method = r.search.method; end
            s.notes = r.notes(:)';
        catch err
            s.error = errOut(err);
        end
        rec.design = s;
    end
    recs{i} = rec;
    fprintf('REF s1 %-28s %6.1f s\n', e.id, toc(t0));
end
writeJson(fullfile(out, 'built.json'), recs, true);

recs = {};
for i = 1:numel(cases)
    c = cases{i};
    kind = 'efficient';
    if isfield(c.spec, 'type') && ~isempty(c.spec.type)
        kind = lower(char(c.spec.type));
    end
    if ~strcmp(kind, 'efficient')
        continue
    end
    t0 = tic;
    rec = struct('id', c.id);
    try
        C = dd_compile(c.spec);
    catch err
        rec.error = errOut(err);
        recs{end + 1} = rec; %#ok<AGROW>
        continue
    end
    rec.searchmodel = s1SearchModel(C, c.spec);
    [rec.starts, D] = s1Starts(C, 3, 200);
    if ~isempty(D)
        rec.kicks = s1Kicks(C, D, [1 2 5], 300);
    end
    recs{end + 1} = rec; %#ok<AGROW>
    fprintf('REF s1 %-28s %6.1f s\n', c.id, toc(t0));
end
writeJson(fullfile(out, 'cases.json'), recs, true);
fprintf('REF s1 written to %s\n', out);
end

function s = s1Precheck(C, hasStart)
s = struct();
t0 = tic;
try
    s.rare = dd_precheck(C, hasStart);
catch err
    s.error = errOut(err);
end
s.seconds = toc(t0);
end

function [s, D] = s1Start(C, r)
% One start as dd_search makes it: stream mrg32k3a, seed 1, substream r.
rs = RandStream('mrg32k3a', 'Seed', 1);
rs.Substream = r;
s = struct();
D = [];
t0 = tic;
try
    D = dd_initial(C, rs);
catch err
    s.error = errOut(err);
end
s.seconds = toc(t0);
end

function s = s1SearchModel(C, spec)
% dd_searchmodel with the default options: type and stat of every model, and whether
% anything else changed.
s = struct();
s.typeBefore = {C.model.type};
s.statBefore = {C.model.stat};
try
    Cs = dd_searchmodel(C, dd_options(spec));
    s.type = {Cs.model.type};
    s.stat = {Cs.model.stat};
    same = false(1, C.M);
    for m = 1:C.M
        a = Cs.model(m);
        a.stat = C.model(m).stat;
        same(m) = isequaln(a, C.model(m));
    end
    s.modelSameButStat = arr(same);
    Cr = Cs;
    Cr.model = C.model;
    s.restSame = isequaln(Cr, C);
catch err
    s.error = errOut(err);
end
end

function [s, D1] = s1Starts(C, nFull, n)
% n starts of dd_initial: the first nFull designs, and the mean and standard deviation over
% the starts of the level counts of every column and of the joint counts of every pair of
% columns. D1 is the first design. When the first three starts fail, their messages.
K = C.K;
D1 = [];
s = struct('n', 0, 'failed', 0);
s.designs = {};
s.errors = {};
s.failSeconds = [];
pr = zeros(0, 2);
if K > 1
    pr = nchoosek(1:K, 2);
end
c1 = cell(1, K);
c2 = cell(1, K);
for k = 1:K
    c1{k} = zeros(C.L(k), 1);
    c2{k} = c1{k};
end
p1 = cell(1, size(pr, 1));
p2 = p1;
for q = 1:size(pr, 1)
    p1{q} = zeros(C.L(pr(q, 1)), C.L(pr(q, 2)));
    p2{q} = p1{q};
end
t0 = tic;
for r = 1:n
    [w, D] = s1Start(C, r);
    if isempty(D)
        s.failed = s.failed + 1;
        s.errors{end + 1} = w.error;
        s.failSeconds(end + 1) = w.seconds;
        if s.failed >= 3 && s.n == 0
            break
        end
        continue
    end
    s.n = s.n + 1;
    if s.n == 1, D1 = D; end
    if s.n <= nFull, s.designs{end + 1} = arr(D); end
    for k = 1:K
        a = accumarray(D(:, k), 1, [C.L(k) 1]);
        c1{k} = c1{k} + a;
        c2{k} = c2{k} + a .^ 2;
    end
    for q = 1:size(pr, 1)
        a = accumarray(D(:, pr(q, :)), 1, [C.L(pr(q, 1)) C.L(pr(q, 2))]);
        p1{q} = p1{q} + a;
        p2{q} = p2{q} + a .^ 2;
    end
end
s.seconds = toc(t0);
s.failSeconds = arr(s.failSeconds);
s.pairs = arr(pr);
m = max(s.n, 1);
sd = @(a, b) arr(sqrt(max(0, b - a .^ 2 / m) / max(m - 1, 1)));
s.countMean = cellfun(@(a) arr(a / m), c1, 'UniformOutput', false);
s.countSd = cellfun(sd, c1, c2, 'UniformOutput', false);
s.pairMean = cellfun(@(a) arr(a / m), p1, 'UniformOutput', false);
s.pairSd = cellfun(sd, p1, p2, 'UniformOutput', false);
end

function s = s1Kicks(C, D, sizes, n)
% dd_kick applied n times to the same design, for every number of swaps: how many cells of
% the design differ afterwards (changed{q}: counts for 0, 1, ..., 2 * sizes(q) cells) and in
% which columns (columns{q}: number of kicks that changed the column); whether level counts
% and feasibility were kept. Streams as in dd_search: mrg32k3a, seed 1, substream 1e6 * q + i.
s = struct('from', arr(D), 'sizes', arr(sizes), 'n', n);
s.changed = cell(1, numel(sizes));
s.columns = cell(1, numel(sizes));
kept = true;
feasible = true;
t0 = tic;
for q = 1:numel(sizes)
    h = zeros(1, 2 * sizes(q) + 1);
    hc = zeros(1, C.K);
    for i = 1:n
        rs = RandStream('mrg32k3a', 'Seed', 1);
        rs.Substream = 1e6 * q + i;
        Dk = dd_kick(C, D, rs, sizes(q));
        ch = Dk ~= D;
        h(nnz(ch) + 1) = h(nnz(ch) + 1) + 1;
        hc = hc + any(ch, 1);
        kept = kept && isequal(sort(Dk, 1), sort(D, 1));
        feasible = feasible && all(dd_rowok(C, Dk)) && ~any(dd_dups(C, Dk));
    end
    s.changed{q} = arr(h);
    s.columns{q} = arr(hc);
end
s.seconds = toc(t0);
s.countsKept = kept;
s.feasible = feasible;
end

% =============================================================================
function refR1(p)
% Work package M3-R1 of the Python port (cross-sectional mixed logit). Reads
% tests/reference/r1/specs.json (written by make_specs.py in that folder) and writes
%   <Out>/r1/cases/<id>.json   what oneCase writes for a case of the corpus, for specifications
%                              that the corpus does not hold (a positive lognormal coefficient,
%                              Bayesian spreads with the median, the mixed logit as first or
%                              second model, no random coefficient, probabilities that underflow)
%   <Out>/r1/direct.json       dd_betas, dd_rowinfo, dd_designinfo and dd_crit called directly
%   <Out>/r1/manydraws.json    dce_evaluate with very many random-coefficient draws
% It runs with the whole dump, and alone with
%   dce_dev_reference('Only', '^section_r1$', 'Search', false, 'Out', folder)
% (no case of the corpus matches; errors.json and INDEX.json are still written, so give a
% folder outside the repository and copy r1 from it).
if ~isempty(p.Only) && isempty(regexp('section_r1', p.Only, 'once'))
    return
end
here = fileparts(mfilename('fullpath'));
in = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'r1', 'specs.json')));
q = p;
q.Out = fullfile(p.Out, 'r1');
q.Search = false;
q.Fresh = true;
if ~isfolder(fullfile(q.Out, 'cases')), mkdir(fullfile(q.Out, 'cases')); end
cases = aslist(in.cases);
for i = 1:numel(cases)
    c = cases{i};
    c.origin = 'tests/reference/r1/specs.json';
    t0 = tic;
    oneCase(c, q);
    fprintf('REF %-28s ok      %6.1f s\n', c.id, toc(t0));
end

% ---- the functions called directly, on random tasks ----
items = aslist(in.direct);
recs = cell(1, numel(items));
for i = 1:numel(items)
    it = items{i};
    C = dd_compile(it.spec);
    m = it.model;
    Mm = C.model(m);
    DR = dd_draws(C, it.nBayes, it.nRand, it.seed, 'halton', 0, 0);
    d = DR(m);
    rs = RandStream('mt19937ar', 'Seed', it.seed);
    D = zeros(it.tasks, C.K);
    for k = 1:C.K
        D(:, k) = randi(rs, C.L(k), it.tasks, 1);
    end
    X = dd_X(Mm, D);
    o = dd_options(C.spec, 'Verbose', 0);
    w = struct('id', it.id, 'about', it.about, 'model', m);
    w.spec = it.spec;
    w.type = Mm.type;
    w.draws = drawOut(d);
    w.levels = arr(D);
    if isfield(it, 'slim') && it.slim
        % more tasks than dd_designinfo takes at a time: only its result, in short
        w.chunk = max(1, floor(2e7 / (d.R * Mm.Pt^2)));
        if it.tasks <= w.chunk
            error('dce:dev:chunk', 'The entry %s of section_r1 has %d tasks, which dd_designinfo sums in one chunk (%d).', it.id, it.tasks, w.chunk);
        end
        [It, how] = dd_designinfo(C, m, D, [], d, o);
        s = struct('method', how);
        s.informationSum = arr(sum(It, 4));
        s.informationLast = arr(It(:, :, 1, end));
        [f, fr] = dd_crit(It, Mm, 'd');
        s.Derror = f;
        s.DerrorByDraw = arr(fr);
        [f, fr] = dd_crit(It, Mm, 'a');
        s.Aerror = f;
        s.AerrorByDraw = arr(fr);
        w.designinfoShort = s;
        recs{i} = w;
        continue
    end
    w.X = arr(X);
    w.betas = cell(1, d.R);
    for r = 1:d.R
        [Beta, dmu, dsig] = dd_betas(Mm, d.B(:, r), d.Sg(:, r), d.eta);
        if ~isequaln(Beta, d.Beta{r}) || ~isequaln(dmu, d.dmu{r}) || ~isequaln(dsig, d.dsig{r})
            error('dce:dev:betas', 'dd_draws does not hold the coefficients of dd_betas; bring the function refR1 up to date.');
        end
        w.betas{r} = struct('Beta', arr(Beta), 'dmu', arr(dmu), 'dsig', arr(dsig));
    end
    w.rowinfo = arr(dd_rowinfo(Mm, X, d));
    w.rowinfoOneAlternative = arr(dd_rowinfo(Mm, X(1, :, :), d));
    w.scale = it.scale;
    w.rowinfoScaled = arr(dd_rowinfo(Mm, it.scale * X, d));     % utilities that underflow: NaN where an alternative has probability 0 in every draw
    if strcmp(Mm.type, 'rp')
        [It, how, pdg] = dd_designinfo(C, m, D, [], d, o);
        s = struct('method', how, 'pdgEmpty', isempty(pdg));
        s.information = arr(It);
        [f, fr] = dd_crit(It, Mm, 'd');
        s.Derror = f;
        s.DerrorByDraw = arr(fr);
        [f, fr] = dd_crit(It, Mm, 'a');
        s.Aerror = f;
        s.AerrorByDraw = arr(fr);
        w.designinfo = s;
        if isfield(it, 'rsub')
            rsub = reshape(it.rsub, 1, []);
            [It, how] = dd_designinfo(C, m, D, [], d, o, rsub);
            s = struct('method', how);
            s.rsub = arr(rsub);
            s.information = arr(It);
            w.designinfoSub = s;
        end
    end
    recs{i} = w;
end
writeJson(fullfile(q.Out, 'direct.json'), struct('toolbox', dd_version(), 'matlab', version, 'items', {recs}), true);
fprintf('REF %d direct entries of section_r1 written\n', numel(recs));

% ---- very many draws: what an evaluation with other draws must come close to ----
it = in.manydraws;
C = dd_compile(it.spec);
rs = RandStream('mt19937ar', 'Seed', it.seed);
D = zeros(C.S, C.K);
for k = 1:C.K
    D(:, k) = randi(rs, C.L(k), C.S, 1);
end
[V, y] = valuesOf(C, D);
r = dce_evaluate(it.spec, V, 'Verbose', 0, 'Blocks', y, 'EvalRandomDraws', it.EvalRandomDraws);
if ~r.models(1).identified
    error('dce:dev:manydraws', 'The design of the entry manydraws of section_r1 does not identify the model; choose another seed.');
end
w = struct('id', it.id, 'toolbox', dd_version(), 'matlab', version, 'EvalRandomDraws', it.EvalRandomDraws, 'DrawType', 'sobol');
w.spec = it.spec;
w.values = arr(V);
w.blocks = arr(y);
w.method = r.models(1).method;
w.DerrorFixed = r.models(1).DerrorFixed;
w.AerrorFixed = r.models(1).AerrorFixed;
w.information = arr(r.models(1).information);
w.se = arr(r.models(1).se);
w.probabilities = arr(r.probabilities);
writeJson(fullfile(q.Out, 'manydraws.json'), w, true);
fprintf('REF manydraws of section_r1 written\n');
end

% =============================================================================
% Work package M6-S1 of the Python port (python/dcedesign/simulate.py): dce_simulate.
function simReference(cases, p)
% Reference numbers of dce_simulate in tests/reference/sim: one file per run
% with the whole output, the text it prints and what happened in every
% replication (choice counts, estimates, standard errors, log-likelihood,
% Newton steps, why a fit failed); errors.json with the calls that must fail;
% INDEX.json with the list of runs and probes of MATLAB's own behaviour.
%
% The estimator and the generation of the choices are local functions of
% dce_simulate.m and cannot be called from here. simCopy, simChoices, simDraws
% and simMnl below are copies that also keep what the originals do not
% return. Every run is compared with dce_simulate itself (same seed, same
% stream, so the same numbers to the last bit); copies that no longer follow
% the original stop the dump.
%
% Runs when 'Only' is empty or matches the word sim:
%     dce_dev_reference('Only', '^sim$')
if ~isempty(p.Only) && isempty(regexp('sim', p.Only, 'once'))
    return
end
folder = fullfile(p.Out, 'sim');
if ~isfolder(folder), mkdir(folder); end
runs = simRuns(cases, p);
ids = cell(1, numel(runs));
failed = {};
for i = 1:numel(runs)
    t0 = tic;
    w = simOne(runs{i});
    writeJson(fullfile(folder, [runs{i}.id '.json']), w, true);
    ids{i} = runs{i}.id;
    bad = (isfield(w, 'error') && ~runs{i}.stops) || (~isfield(w, 'error') && runs{i}.stops) || isfield(w, 'copyError');
    if bad
        failed{end + 1} = runs{i}.id; %#ok<AGROW>
    end
    fprintf('REF sim %-26s %-7s %6.1f s\n', runs{i}.id, ternarySim(bad, 'FAILED', 'ok'), toc(t0));
end
recs = simErrors(cases, p);
writeJson(fullfile(folder, 'errors.json'), recs, true);
fprintf('REF sim %d error cases written\n', numel(recs));
recs = simCrafted();
writeJson(fullfile(folder, 'estimator.json'), recs, true);
fprintf('REF sim %d inputs of the estimator written\n', numel(recs));
idx = struct('toolbox', dd_version(), 'matlab', version);
idx.runs = ids;
idx.probes = simProbes(cases, p);
writeJson(fullfile(folder, 'INDEX.json'), idx, true);
if ~isempty(failed)
    error('dce:dev:simulate', ['Runs that failed (or no longer fail: see the runs marked stops in simRuns), or in which the copies of ' ...
        'dce_simulate in dce_dev_reference (simCopy, simChoices, simDraws, simMnl) do not reproduce its output (bring them up to date): %s.'], ...
        strjoin(failed, ', '));
end
end

function v = ternarySim(c, a, b)
if c, v = a; else, v = b; end
end

function runs = simRuns(cases, p)
% The runs: specification, design, options of dce_evaluate and of dce_simulate.
runs = {};
% ---- the specification of dce_selftest, section 7, and the design the self-test makes for it
g = struct();
g.alternatives = {'a', 'b', 'sq'};
g.rows = 24;
g.blocks = 3;
g.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
g.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
g.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
ug = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
g.model.utility = struct('a', ug, 'b', ug, 'sq', 'asc_sq');
g.model.priors = struct('b_q', [0.35 0.6], 'b_acc', 0.3, 'b_cost', -0.03, 'asc_sq', 0.2);
rg = dce_design(g, 'Verbose', 0, 'Restarts', 2, 'Kicks', 12);
Vg = rg.design{:, 3:end};
yg = rg.blocks(:);
runs{end + 1} = simRun('selftest_g', 'dce_selftest, section 7: the estimates centre on the priors and spread as the design predicts; power and WTP', ...
    g, Vg, yg, {}, {'Respondents', 600, 'Replications', 200, 'Cost', 'b_cost'});
gt = g;
gt.model.priors.b_acc = 0.6;
runs{end + 1} = simRun('selftest_g_truth', 'dce_selftest, section 7: Truth with another coefficient, Data', ...
    g, Vg, yg, {}, {'Respondents', 600, 'Replications', 60, 'Truth', gt, 'Data', true});
% ---- the hotel example of dce_selftest (sections 2 and 3): Monte Carlo against the predicted standard errors
h = struct();
h.name = 'hotel';
h.alternatives = {'hotel1', 'hotel2'};
h.rows = 18;
h.attributes.purpose = [0 1];
h.attributes.price = [240 180 120];
h.attributes.stars = [1 3 5];
h.attributes.meals = [0 1 2];
h.attributes.pool = [0 1];
h.scenario = {'purpose'};
uh = 'b_price*price + b_stars.dummy*stars + b_meals.dummy*meals + b_pool.dummy*pool + b_pp*price*purpose';
h.model.utility.hotel1 = uh;
h.model.utility.hotel2 = uh;
h.model.priors.b_price = -0.02;
h.model.priors.b_stars = [0.4 0.7];
h.model.priors.b_meals = [0.3 0.8];
h.model.priors.b_pool = 0.3;
T2 = [1 0 1 2 0 1 2 1 1; 0 1 1 2 0 0 2 1 1; 1 1 1 2 1 2 0 0 0; 1 0 2 0 1 1 0 2 0; 1 0 0 1 1 1 1 0 0; 1 0 1 1 1 2 0 0 0
    0 2 0 0 1 1 1 1 0; 0 2 0 0 1 2 2 1 0; 0 1 2 0 0 0 1 2 1; 1 2 1 1 1 1 2 2 0; 1 2 0 0 0 0 2 2 1; 0 2 1 0 0 0 2 2 1
    0 1 2 1 0 0 0 2 1; 0 1 2 2 1 2 0 1 0; 1 0 2 2 0 1 1 1 1; 0 0 2 2 0 2 0 0 1; 0 1 0 1 1 0 1 0 0; 1 2 0 1 0 2 1 0 1];
price = [240 180 120];
stars = [1 3 5];
Vh = T2;
Vh(:, [2 6]) = price(T2(:, [2 6]) + 1);
Vh(:, [3 7]) = stars(T2(:, [3 7]) + 1);
ht = h;
ht.model.priors.b_pp = 0.004;
runs{end + 1} = simRun('hotel_mc', 'dce_selftest, section 3, with dce_simulate: 300 respondents, 300 replications, the interaction at 0.004', ...
    h, Vh, [], {}, {'Respondents', 300, 'Replications', 300, 'Truth', ht, 'Cost', 'b_price'});
runs{end + 1} = simRun('hotel_zero_prior', 'a coefficient whose true value is zero: no relative bias', ...
    h, Vh, [], {}, {'Respondents', 200, 'Replications', 30, 'Seed', 12});
% ---- cases of the corpus with their search designs: multinomial logit
[sw, Vw, yw, ew] = simCase(cases, p, 'water_main_fixed');
runs{end + 1} = simRun('water_default_n', 'the default number of respondents (result.sampleSize), unequal blocks, Cost', ...
    sw, Vw, yw, ew, {'Replications', 50, 'Cost', 'b_cost', 'Seed', 5});
runs{end + 1} = simRun('water_tiny', 'one respondent per block: fits that fail, WTP of the fits that succeed', ...
    sw, Vw, yw, ew, {'Respondents', 3, 'Replications', 60, 'Cost', 'b_cost', 'Seed', 2});
% Data with a block that has one respondent, or one task: dce_simulate 0.5.0 stopped in longData (repelem of a scalar
% gives a row); since 0.6.0 it returns the table.
runs{end + 1} = simRun('one_respondent_data', 'Data with one respondent per block (dce_simulate 0.5.0 stopped with MATLAB:table:UnequalVarLengths)', ...
    sw, Vw, yw, ew, {'Respondents', 3, 'Replications', 2, 'Seed', 2, 'Data', true});
runs{end + 1} = simRun('water_uneven', '100 respondents in 3 blocks, Data', ...
    sw, Vw, yw, ew, {'Respondents', 100, 'Replications', 30, 'Seed', 9, 'Data', true});
runs{end + 1} = simRun('seed_zero', 'seed 0', sw, Vw, yw, ew, {'Respondents', 30, 'Replications', 4, 'Seed', 0});
[s2, V2, y2, e2] = simCase(cases, p, 'base2');
runs{end + 1} = simRun('base2_tiny', 'two respondents: separation in many replications', ...
    s2, V2, y2, e2, {'Respondents', 2, 'Replications', 80, 'Seed', 3, 'Cost', 'b_cost'});
runs{end + 1} = simRun('base2_one', 'one respondent', s2, V2, y2, e2, {'Respondents', 1, 'Replications', 40, 'Seed', 7});
runs{end + 1} = simRun('one_task_blocks', 'every task a block of its own', s2, V2, (1:size(V2, 1))', e2, {'Respondents', 30, 'Replications', 10, 'Seed', 6});
runs{end + 1} = simRun('one_task_data', 'Data with one task per block (dce_simulate 0.5.0 stopped with MATLAB:table:UnequalVarLengths)', ...
    s2, V2, (1:size(V2, 1))', e2, {'Respondents', 30, 'Replications', 2, 'Seed', 6, 'Data', true});
% estimates that converge beyond 1e3 * (1 + |true value|) are refused: an attribute in units of 0.0001, a true value of 0
tiny = struct('alternatives', {{'a', 'b'}}, 'rows', 6, 'dominance', false, 'balance', 'none');
tiny.attributes.x = [0 0.0001 0.0002];
tiny.model.utility = struct('a', 'bx*x', 'b', 'bx*x');
tiny.model.priors.bx = 0;
runs{end + 1} = simRun('refused', 'fits that converge far outside the bounds are not counted', ...
    tiny, [0 1; 2 0; 1 2; 0 2; 2 1; 1 0] * 1e-4, [], {}, {'Respondents', 4, 'Replications', 60, 'Seed', 1});
sc = s2;
sc.model.priors.b_tr = -0.002;
runs{end + 1} = simRun('capped', 'a prior near zero: the default number of respondents is capped at 100000', ...
    sc, V2, y2, e2, {'Replications', 2});
[sm, Vm, ym, em] = simCase(cases, p, 'two_models');
runs{end + 1} = simRun('two_models_second', 'the second model by its number; an interaction: both notes of Cost', ...
    sm, Vm, ym, em, {'Model', 2, 'Respondents', 400, 'Replications', 40, 'Cost', 'b_cost'});
runs{end + 1} = simRun('two_models_name', 'a model by its name; the default respondents come from all models', ...
    sm, Vm, ym, em, {'Model', 'main', 'Replications', 20});
[sx, Vx, yx, ex] = simCase(cases, p, 'coding_mix');
runs{end + 1} = simRun('coding_mix', 'effects coding, dummy interaction, quadratic term, alternative without utility', ...
    sx, Vx, yx, ex, {'Respondents', 2000, 'Replications', 30, 'Cost', 'b_p'});
[sx, Vx, yx, ex] = simCase(cases, p, 'task_t15_effects_coding');
runs{end + 1} = simRun('effects', 'effects coding, default respondents, Cost', sx, Vx, yx, ex, {'Replications', 30, 'Cost', 'b_price'});
[sx, Vx, yx, ex] = simCase(cases, p, 'scenario');
runs{end + 1} = simRun('scenario_data', 'scenario variables in the data', ...
    sx, Vx, yx, ex, {'Respondents', 6, 'Replications', 4, 'Data', true, 'Seed', 4}, 0, true);
[sx, Vx, yx, ex] = simCase(cases, p, 'three_factors');
runs{end + 1} = simRun('three_factors', 'four alternatives, four blocks, a term with three factors', ...
    sx, Vx, yx, ex, {'Respondents', 400, 'Replications', 30});
[sx, Vx, yx, ex] = simCase(cases, p, 'task_t23_large');
runs{end + 1} = simRun('large', '60 rows in 10 blocks, four alternatives, default respondents', sx, Vx, yx, ex, {'Replications', 20, 'Cost', 'b_c'});
[sb, Vb, yb, eb] = simCase(cases, p, 'water_main_bayes');
runs{end + 1} = simRun('bayes_priors', 'Bayesian priors: the true values are the prior means', sb, Vb, yb, eb, {'Respondents', 300, 'Replications', 20});
runs{end + 1} = simRun('truth_bayes', 'Truth with Bayesian priors for a design with fixed ones', ...
    sw, Vw, yw, ew, {'Respondents', 150, 'Replications', 10, 'Truth', sb});
[sx, Vx, yx, ex] = simCase(cases, p, 'exclude_nuisance');
runs{end + 1} = simRun('nuisance', 'a nuisance parameter is estimated like the others', sx, Vx, yx, ex, {'Respondents', 200, 'Replications', 20});
[sx, Vx, yx, ex] = simCase(cases, p, 'labels_notes_search');
runs{end + 1} = simRun('unit_design_mnl', 'panelUnit design has no effect on a multinomial logit', sx, Vx, yx, ex, {'Respondents', 101, 'Replications', 10});
[sx, Vx, yx, ex] = simCase(cases, p, 'single_level');
runs{end + 1} = simRun('single_level_data', 'an attribute fixed in two alternatives: its values in the data', ...
    sx, Vx, yx, ex, {'Respondents', 5, 'Replications', 3, 'Data', true, 'Cost', 'b_cost'}, 0, true);
% the separated sample of dce_selftest: one respondent, both differences equal to one, a large coefficient
sep = struct('alternatives', {{'a', 'b'}}, 'rows', 2, 'dominance', false, 'balance', 'none');
sep.attributes.x = [0 1 2];
sep.model.utility = struct('a', 'bx*x', 'b', 'bx*x');
sep.model.priors.bx = 20;
runs{end + 1} = simRun('separated', 'dce_selftest: separated samples have no finite MLE', sep, [1 0; 2 1], [], {}, {'Replications', 2, 'Respondents', 1, 'Seed', 1});
[cm, V6] = simCostSpec('M');
runs{end + 1} = simRun('multi_note', 'a coefficient in two terms of an alternative: the second note of Cost', ...
    cm, V6, [], {}, {'Respondents', 50, 'Replications', 20, 'Cost', 'b_c'});
% ---- mixed logit respondents
[sr, Vr, yr, er] = simCase(cases, p, 'rp_four_distributions');
runs{end + 1} = simRun('rp_four', 'cross-sectional mixed logit, four distributions, lognormal cost coefficient, Data', ...
    sr, Vr, yr, er, {'Respondents', 40, 'Replications', 6, 'Cost', 'b_cost', 'Data', true}, 2, true);
src = sr;
src.model.random.b_t = 'triangular(0.01)';
runs{end + 1} = simRun('rp_capped', 'mixed logit with a small spread: the note on the model, then the note on the cap', src, Vr, yr, er, {'Replications', 2});
srt = sr;
srt.model.priors.b_cost = -0.03;
srt.model.random = struct('b_q', 'uniform(0.4)', 'b_acc', 'uniform(0.3)', 'b_cost', 'triangular(0.01)', 'b_t', 'triangular(0.15)', 'b_c', 'fixed');
runs{end + 1} = simRun('rp_truth_uniform', 'Truth with uniform and triangular coefficients only (no normal draws)', ...
    sr, Vr, yr, er, {'Respondents', 50, 'Replications', 10, 'Truth', srt, 'Cost', 'b_cost', 'Seed', 3});
[sp, Vp, yp, ep] = simCase(cases, p, 'panel_blocks_exact');
runs{end + 1} = simRun('panel_block', 'panel mixed logit, one block per respondent, Data', ...
    sp, Vp, yp, ep, {'Respondents', 30, 'Replications', 6, 'Data', true, 'Seed', 2}, 2, true);
spd = sp;
spd.panelUnit = 'design';
runs{end + 1} = simRun('panel_design_unit', 'panel mixed logit, panelUnit design: a respondent answers every row, the block labels stay', ...
    spd, Vp, yp, ep, {'Respondents', 20, 'Replications', 3, 'Data', true}, 1, true);
spt = sp;
spt.model.priors.b_q = 0.7;
spt.model.priors.b_acc = 0.2;
spt.model.random = struct('b_q', 'uniform(0.8)', 'b_acc', 'triangular(0.5)');
runs{end + 1} = simRun('panel_truth_uniform', 'panel mixed logit, Truth with a uniform and a triangular coefficient (no normal draws), Data', ...
    sp, Vp, yp, ep, {'Respondents', 60, 'Replications', 10, 'Truth', spt, 'Seed', 8, 'Data', true}, 0, true);
[sx, Vx, yx, ex] = simCase(cases, p, 'task_t18_lognormal_cost');
runs{end + 1} = simRun('panel_lognormal_cost', 'panel mixed logit with a lognormal cost coefficient: WTP against its median', ...
    sx, Vx, yx, ex, {'Respondents', 200, 'Replications', 20, 'Cost', 'b_cost'});
[sx, Vx, yx, ex] = simCase(cases, p, 'mnl_plus_panel');
runs{end + 1} = simRun('mnl_plus_panel_mxl', 'two models: the panel mixed logit by its name', sx, Vx, yx, ex, {'Model', 'MXL', 'Respondents', 150, 'Replications', 10});
runs{end + 1} = simRun('mnl_plus_panel_mnl', 'two models: the multinomial logit, default respondents from both', sx, Vx, yx, ex, {'Replications', 10});
% enough replications for a statistical comparison of mixed logit respondents
runs{end + 1} = simRun('rp_four_stat', 'cross-sectional mixed logit: 300 respondents, 200 replications', ...
    sr, Vr, yr, er, {'Respondents', 300, 'Replications', 200, 'Cost', 'b_cost', 'Seed', 21});
runs{end + 1} = simRun('panel_block_stat', 'panel mixed logit: 300 respondents, 200 replications', ...
    sp, Vp, yp, ep, {'Respondents', 300, 'Replications', 200, 'Seed', 22});
[sx, Vx, yx, ex] = simCase(cases, p, 'task_t18_lognormal_cost');
runs{end + 1} = simRun('panel_lognormal_stat', 'panel mixed logit with a lognormal cost coefficient: 400 respondents, 200 replications', ...
    sx, Vx, yx, ex, {'Respondents', 400, 'Replications', 200, 'Cost', 'b_cost', 'Seed', 23});
end

function run = simRun(id, about, spec, V, y, evalArgs, args, nRaw, fullData)
% nRaw: replications whose random numbers are written; fullData: write the table out.data.
if nargin < 8, nRaw = 0; end
if nargin < 9, fullData = false; end
run = struct('id', id, 'about', about, 'spec', spec, 'V', V, 'y', y(:), 'nRaw', nRaw, 'fullData', fullData);
run.stops = false;              % true: dce_simulate is known to stop with an error in this run (the file records it)
run.evalArgs = evalArgs;
run.args = args;
end

function [spec, V, y, ea] = simCase(cases, p, id)
% Specification, search design (tests/reference/designs) and evaluation options of a case of the corpus.
k = find(cellfun(@(c) strcmp(c.id, id), cases), 1);
c = cases{k};
spec = c.spec;
file = fullfile(p.Out, 'designs', [id '.json']);
if ~isfile(file)
    file = fullfile(fileparts(mfilename('fullpath')), 'tests', 'reference', 'designs', [id '.json']);
end
g = jsondecode(fileread(file));
V = unarr(g.values);
y = unarr(g.blocks);
y = y(:);
if max(y) < 2, y = []; end
ea = {'EvalBayesDraws', 64, 'EvalRandomDraws', 64, 'EvalPanelRespondents', 100, 'PanelIntegration', 'prior'};
if isfield(c, 'evaluate'), ea = nv(c.evaluate); end
end

function [spec, V] = simCostSpec(kind)
% Small specifications for the checks of Cost. E: the coefficient on two attributes; F: with a fixed factor;
% D: also in an interaction; M: valid, another coefficient in two terms of an alternative.
V = [0 1 0 1 2 1; 1 2 1 0 3 0; 0 3 1 1 4 0; 1 4 0 0 1 1; 0 2 0 1 1 1; 1 1 1 0 4 0; 0 4 1 1 3 0; 1 3 0 0 2 1];
spec = struct('alternatives', {{'a', 'b'}}, 'rows', 8, 'dominance', false);
switch kind
    case 'E'
        spec.attributes = struct('x', [0 1], 'cost', [1 2 3 4], 'fee', [0 1]);
        u = 'b_x*x + b_e*cost + b_e*fee';
        spec.model.priors = struct('b_x', 0.3, 'b_e', -0.2);
    case 'F'
        spec.attributes = struct('x', [0 1], 'cost', [1 2 3 4], 'size', 2);
        u = 'b_x*x + b_f*cost*size';
        spec.model.priors = struct('b_x', 0.3, 'b_f', -0.2);
        V = V(:, [1 2 4 5]);
    case 'D'
        spec.attributes = struct('x', [0 1], 'cost', [1 2 3 4]);
        u = 'b_x*x + b_d*cost + b_d*cost*x';
        spec.model.priors = struct('b_x', 0.3, 'b_d', -0.2);
        V = V(:, [1 2 4 5]);
    case 'M'
        spec.attributes = struct('x', [0 1], 'cost', [1 2 3 4], 'fee', [0 1]);
        u = 'b_c*cost + b_x*x + b_x*fee';
        spec.model.priors = struct('b_x', 0.3, 'b_c', -0.2);
end
spec.model.utility = struct('a', u, 'b', u);
end

function w = simOne(run)
w = struct('id', run.id, 'about', run.about, 'toolbox', dd_version(), 'matlab', version);
w.spec = run.spec;
w.values = arr(run.V);
w.blocks = arr(run.y);
w.evaluate = simPairs(run.evalArgs);
w.options = simPairs(run.args);
ea = run.evalArgs;
if ~isempty(run.y), ea = [{'Blocks', run.y} ea]; end
args = run.args; %#ok<NASGU>
try
    r = dce_evaluate(run.spec, run.V, 'Verbose', 0, ea{:});
    w.result = simResult(r);
    out = [];
    txt = evalc('out = dce_simulate(r, args{:}, ''Verbose'', 1);');
catch err
    w.error = errOut(err);
    return
end
w.printed = txt;
w.out = simOut(out, run.fullData);
try
    k = simCopy(r, run.args, run.nRaw);
catch err
    w.copyError = [err.identifier ': ' err.message];
    return
end
% the copies must be dce_simulate itself: same stream, same numbers
if ~isequaln(k.table, out.parameters{:, 2:end})
    w.copyError = 'the table of parameters of the copies is not that of dce_simulate';
end
if istable(out.data)
    [~, ja] = ismember(out.data.Alternative, r.alternatives);
    c1 = accumarray([ja out.data.Task], out.data.Chosen, [numel(r.alternatives) r.rows]);
    if ~isequal(c1, k.cnt1)
        w.copyError = 'the choices of the copies are not those of out.data';
    end
end
w.setup = k.setup;
w.reps = k.reps;
w.raw = k.raw;
if run.fullData
    w.chosen = k.chosen;
end
end

function s = simPairs(a)
% Name-value arguments as a struct.
s = struct();
for i = 1:2:numel(a)
    s.(a{i}) = a{i + 1};
end
end

function q = simResult(r)
% What dce_simulate reads of a result.
q = struct('name', r.name, 'rows', r.rows);
q.blocks = arr(r.blocks);
q.levels = arr(r.levels);
q.alternatives = reshape(r.alternatives, 1, []);
q.spec = r.spec;
q.sampleSize = {};
if isstruct(r.sampleSize)
    q.sampleSize = reshape(num2cell(r.sampleSize), 1, []);
end
end

function s = simOut(out, fullData)
s = struct('model', out.model, 'respondents', out.respondents, 'replications', out.replications, 'converged', out.converged, ...
    'successfulFits', out.successfulFits, 'seed', out.seed);
s.respondentsPerBlock = arr(out.respondentsPerBlock);
s.parameters = simTable(out.parameters);
s.wtp = simTable(out.wtp);
s.hasCostNotNegative = isfield(out, 'costNotNegative');
if isfield(out, 'costNotNegative')
    s.costNotNegative = out.costNotNegative;
end
s.notes = reshape(out.notes, 1, []);
s.fields = reshape(fieldnames(out), 1, []);
s.hasData = istable(out.data);
if istable(out.data)
    d = struct('height', height(out.data), 'sumChosen', sum(out.data.Chosen));
    d.names = out.data.Properties.VariableNames;
    if fullData
        d.table = simTable(out.data);
    end
    s.data = d;
end
end

function s = simTable(T)
% A table as a struct of columns: numbers as arrays, text as a list.
s = struct('height', height(T));
s.names = reshape(T.Properties.VariableNames, 1, []);
s.columns = struct();
for i = 1:width(T)
    v = T{:, i};
    if iscell(v)
        s.columns.(s.names{i}) = reshape(v, 1, []);
    else
        s.columns.(s.names{i}) = arr(v);
    end
end
end

function k = simCopy(result, args, nRaw)
% dce_simulate.m from the set-up to the table of parameters, with every replication kept.
q = struct('Respondents', [], 'Replications', 300, 'Model', 1, 'Truth', [], 'Cost', '', 'Seed', 1, 'Data', false);
for i = 1:2:numel(args)
    q.(args{i}) = args{i + 1};
end
blocks = result.blocks(:);
S = result.rows;
B = max(blocks);
es = result.spec;
es.rows = S;
es.balance = 'none';
if isfield(es, 'frequency'), es = rmfield(es, 'frequency'); end
if B > 1, es.blocks = B; elseif isfield(es, 'blocks'), es = rmfield(es, 'blocks'); end
sizes = accumarray(blocks, 1);
C = dd_compile(es, true, sizes);
D = result.levels;
if ischar(q.Model)
    m = find(strcmp(q.Model, {C.model.name}), 1);
else
    m = q.Model;
end
Mm = C.model(m);
Mt = Mm;
if ~isempty(q.Truth)
    ts = dd_readspec(q.Truth);
    ts.rows = S;
    ts.balance = 'none';
    if isfield(ts, 'frequency'), ts = rmfield(ts, 'frequency'); end
    if B > 1, ts.blocks = B; elseif isfield(ts, 'blocks'), ts = rmfield(ts, 'blocks'); end
    Ct = dd_compile(ts, true, sizes);
    Mt = Ct.model(m);
end
allRows = strcmp(Mt.type, 'rppanel') && strcmp(C.panelUnit, 'design');
if allRows
    blocks(:) = 1;
    B = 1;
end
N = q.Respondents;
if isempty(N)
    N = max(100, B);
    if isfield(result, 'sampleSize') && ~isempty(result.sampleSize)
        N = max(N, min(max([result.sampleSize.respondents]), 1e5));
    end
end
R = q.Replications;
P = Mm.P;
J = Mm.J;
X = dd_X(Mm, D);                               % J-by-P-by-S
Xt = permute(X, [2 1 3]);                       % P-by-J-by-S
nPer = floor(N / B) + ((1:B)' <= mod(N, B));    % respondents of every block
nTask = nPer(blocks);                           % respondents who answer every task
rs = RandStream('mt19937ar', 'Seed', q.Seed);
truth = dd_beta0(Mt);
mixed = ~strcmp(Mt.type, 'mnl');
est = nan(P, R);
se = nan(P, R);
conv = false(1, R);
cntAll = zeros(J, S, R);
bAll = nan(P, R);
its = zeros(1, R);
lls = nan(1, R);
why = zeros(1, R);
halvings = zeros(1, R);
raw = cell(1, min(nRaw, R));
chosen1 = {};
for r = 1:R
    [cnt, chosen, rawr] = simChoices(Mt, X, blocks, nPer, rs, r <= nRaw);
    if r == 1
        chosen1 = cellfun(@arr, chosen, 'UniformOutput', false);
    end
    if r <= nRaw
        raw{r} = rawr;
    end
    [bh, V, ok, f] = simMnl(Xt, cnt, nTask, truth);
    conv(r) = ok;
    if ok
        est(:, r) = bh;
        se(:, r) = sqrt(max(diag(V), 0));
    end
    cntAll(:, :, r) = cnt;
    bAll(:, r) = bh;
    its(r) = f.it;
    lls(r) = f.ll;
    why(r) = f.why;
    halvings(r) = f.nh;
end
% the precision the design promises at the true values (multinomial logit)
pT = simProbs(Xt, truth);
[~, Hs] = simDerivatives(Xt, pT, zeros(J, S), nTask);
pred = nan(P, 1);
if rcond(Hs) > 1e-14
    pred = sqrt(diag(inv(Hs)));
end
okc = conv & all(isfinite(est) & isfinite(se) & se > 0, 1);
E = est(:, okc);
SEs = se(:, okc);
tr = E ./ SEs;
cover = mean(abs(E - truth) <= 1.96 * SEs, 2);
if mixed
    cover(:) = NaN;
end
bias = 100 * (mean(E, 2) - truth) ./ abs(truth);
bias(truth == 0) = NaN;
if mixed, bias(:) = NaN; pred(:) = NaN; end
sd = std(E, 0, 2);
if nnz(okc) < 2, sd = nan(P, 1); end
k = struct();
k.table = [truth, mean(E, 2), bias, sd, mean(SEs, 2), pred, mean(abs(tr) > 1.96, 2), cover];
k.cnt1 = cntAll(:, :, 1);
s = struct('respondents', N, 'model', m, 'allRows', allRows, 'mixed', mixed, 'type', Mt.type);
s.respondentsPerBlock = arr(nPer);
s.respondentsPerTask = arr(nTask);
s.blocksUsed = arr(blocks);
s.truth = arr(truth);
s.information = arr(Hs);
k.setup = s;
w = struct();
w.cnt = arr(cntAll);            % J-by-S-by-R choice counts
w.b = arr(bAll);                % P-by-R: where the iterations stopped, also of fits that failed
w.se = arr(se);                 % P-by-R: NaN where the fit was not accepted
w.ok = arr(conv);
w.counted = arr(okc);
w.iterations = arr(its);
w.loglik = arr(lls);
w.why = arr(why);
w.halvings = arr(halvings);
k.reps = w;
k.raw = raw;
k.chosen = chosen1;
end

function [cnt, chosen, raw] = simChoices(Mt, X, blocks, nPer, rs, rec)
% simulate in dce_simulate.m. raw (with rec): the random numbers in the order in which they were
% drawn, one entry per call of rand or randn.
[J, P, S] = size(X);
cnt = zeros(J, S);
chosen = {};
raw = {};
b0 = dd_beta0(Mt);
for b = 1:numel(nPer)
    rows = find(blocks == b);
    n = nPer(b);
    T = numel(rows);
    if strcmp(Mt.type, 'mnl')
        beta = repmat(b0, 1, n * T);
    else
        if strcmp(Mt.type, 'rppanel')
            [eta, rw] = simDraws(Mt, n, rs, rec);
            eta = repelem(eta, 1, T);          % one set of coefficients per respondent
        else
            [eta, rw] = simDraws(Mt, n * T, rs, rec);
        end
        raw = [raw rw]; %#ok<AGROW>
        beta = dd_betas(Mt, Mt.b0, Mt.s0(Mt.ridx), eta);
    end
    Xb = repmat(X(:, :, rows), 1, 1, n);                    % respondents in turn, tasks within them
    V = reshape(pagemtimes(Xb, reshape(beta, P, 1, n * T)), J, n * T);
    V = V - max(V, [], 1);
    pr = exp(V);
    pr = cumsum(pr ./ sum(pr, 1), 1);
    u = rand(rs, 1, n * T);
    if rec
        raw{end + 1} = struct('kind', 'rand', 'values', arr(u)); %#ok<AGROW>
    end
    y = 1 + sum(u > pr(1:J - 1, :), 1);
    y = reshape(y, T, n);
    for t = 1:T
        cnt(:, rows(t)) = accumarray(y(t, :)', 1, [J 1]);
    end
    chosen{b} = y; %#ok<AGROW>
end
end

function [eta, raw] = simDraws(Mt, n, rs, rec)
% draws in dce_simulate.m: standardised random coefficients, Pr-by-n.
eta = zeros(Mt.Pr, n);
raw = {};
for i = 1:Mt.Pr
    switch Mt.rdist(Mt.ridx(i))
        case {1, 2}
            z = randn(rs, 1, n);
            eta(i, :) = z;
            if rec, raw{end + 1} = struct('kind', 'randn', 'values', arr(z)); end %#ok<AGROW>
        case 3
            u = rand(rs, 1, n);
            eta(i, :) = 2 * u - 1;
            if rec, raw{end + 1} = struct('kind', 'rand', 'values', arr(u)); end %#ok<AGROW>
        case 4
            u1 = rand(rs, 1, n);
            u2 = rand(rs, 1, n);
            eta(i, :) = u1 - u2;
            if rec
                raw{end + 1} = struct('kind', 'rand', 'values', arr(u1)); %#ok<AGROW>
                raw{end + 1} = struct('kind', 'rand', 'values', arr(u2)); %#ok<AGROW>
            end
    end
end
end

function p = simProbs(Xt, b)
% probs in dce_simulate.m
V = reshape(pagemtimes(b', Xt), size(Xt, 2), size(Xt, 3));
V = V - max(V, [], 1);
p = exp(V);
p = p ./ sum(p, 1);
end

function [g, H] = simDerivatives(Xt, p, cnt, nTask)
% derivatives in dce_simulate.m
[P, J, S] = size(Xt);
n = reshape(nTask, 1, 1, S);
p3 = reshape(p, 1, J, S);
xbar = sum(Xt .* p3, 2);
g = sum(sum(Xt .* (reshape(cnt, 1, J, S) - n .* p3), 2), 3);
Z = (Xt - xbar) .* sqrt(p3 .* n);
Z = reshape(Z, P, J * S);
H = Z * Z';
end

function ll = simLoglik(Xt, b, cnt)
% loglik in dce_simulate.m
p = simProbs(Xt, b);
ll = sum(cnt(:) .* log(max(p(:), realmin)));
end

function [b, V, ok, f] = simMnl(Xt, cnt, nTask, start)
% mnl in dce_simulate.m. f.it: Newton steps taken (or tried); f.ll: log-likelihood at b; f.nh: step
% halvings in all; f.why: 0 converged and accepted, 1 singular information, 2 no acceptable step,
% 3 no convergence in 60 steps, 4 converged but refused (a coefficient beyond 1e3 * (1 + |start|),
% or no valid covariance).
b = start;
ok = false;
V = nan(numel(b));
ll = simLoglik(Xt, b, cnt);
f = struct('it', 0, 'll', ll, 'nh', 0, 'why', 3);
for it = 1:60
    f.it = it;
    p = simProbs(Xt, b);
    [g, H] = simDerivatives(Xt, p, cnt, nTask);
    if any(~isfinite(H(:))) || rcond(H) < 1e-13
        f.why = 1;
        return
    end
    step = H \ g;
    accepted = false;
    t = 1;
    for h = 1:25
        bn = b + t * step;
        ln = simLoglik(Xt, bn, cnt);
        if isfinite(ln) && ln >= ll - 1e-12 * (1 + abs(ll))
            accepted = true;
            break
        end
        t = t / 2;
        f.nh = f.nh + 1;
    end
    if ~accepted
        f.why = 2;
        return
    end
    % In separation the decrement vanishes but the Newton step persists.
    done = abs(g' * step) < 1e-8 && all(abs(step) <= 1e-6 * (1 + abs(b)));
    b = bn;
    ll = ln;
    f.ll = ll;
    if done
        ok = all(abs(b) < 1e3 * (1 + abs(start)));
        p = simProbs(Xt, b);
        [~, H] = simDerivatives(Xt, p, cnt, nTask);
        if any(~isfinite(H(:))) || rcond(H) < 1e-13
            ok = false;
            f.why = 1;
            return
        end
        V = inv(H);
        ok = ok && all(isfinite(V(:))) && all(diag(V) > 0);
        f.why = 4 * ~ok;
        return
    end
end
end

function recs = simErrors(cases, p)
% Calls of dce_simulate that must fail: identifier and message. Every record holds the
% specification, the design, the options and what dce_simulate reads of the result.
list = {};
[sw, Vw, yw, ew] = simCase(cases, p, 'water_main_fixed');
bad = {'respondents_zero', {'Respondents', 0}; 'respondents_fraction', {'Respondents', 100.5}; 'respondents_below_blocks', {'Respondents', 2}; ...
    'respondents_text', {'Respondents', '600'}; 'respondents_nan', {'Respondents', NaN}; 'respondents_inf', {'Respondents', Inf}; ...
    'respondents_vector', {'Respondents', [300 300]}; 'respondents_logical', {'Respondents', true}; 'respondents_negative', {'Respondents', -5}; ...
    'replications_one', {'Replications', 1}; 'replications_fraction', {'Replications', 2.5}; 'replications_text', {'Replications', '10'}; ...
    'replications_nan', {'Replications', NaN}; 'replications_vector', {'Replications', [10 20]}; ...
    'model_name', {'Model', 'nope'}; 'model_zero', {'Model', 0}; 'model_two_of_one', {'Model', 2}; 'model_logical', {'Model', true}; ...
    'model_empty_text', {'Model', ''}; 'model_nan', {'Model', NaN}; ...
    'cost_unknown', {'Cost', 'b_price'}; 'cost_constant', {'Cost', 'asc_sq'}; 'cost_dummy', {'Cost', 'b_q[1]'}; 'cost_positive', {'Cost', 'b_acc'}; ...
    'order_respondents_replications', {'Respondents', 0, 'Replications', 1}; 'order_replications_cost', {'Replications', 1, 'Cost', 'nope'}; ...
    'truth_file_missing', {'Truth', 'no_such_truth_file.json'}};
for i = 1:size(bad, 1)
    list{end + 1} = simRun(bad{i, 1}, '', sw, Vw, yw, ew, bad{i, 2}); %#ok<AGROW>
end
% Truth: what must be the same
gs = struct('alternatives', {{'a', 'b'}}, 'rows', 12, 'scenario', {{'season'}});
gs.attributes = struct('x', [0 1 2], 'p', [1 2 3], 'season', [0 1]);
gs.model.utility = struct('a', 'b_x*x + b_p*p + b_s*season', 'b', 'b_x*x + b_p*p + b_s*season');
gs.model.priors = struct('b_x', 0.4, 'b_p', -0.3, 'b_s', 0.2);
list{end + 1} = simRun('truth_other_attributes', '', sw, Vw, yw, ew, {'Truth', gs});
t = sw;
t.model.utility.a = [t.model.utility.a ' + b_acc*quality'];
list{end + 1} = simRun('truth_other_regressor', '', sw, Vw, yw, ew, {'Truth', t});
t = sw;
t.model.type = 'rppanel';
t.model.random = struct('b_acc', 'normal(0.3)');
list{end + 1} = simRun('truth_type', '', sw, Vw, yw, ew, {'Truth', t});
t = sw;
t.attributes.cost = [0 20 40 80 100];
t.altLevels.a.cost = [20 40 80 100];
t.altLevels.b.cost = [20 40 80 100];
list{end + 1} = simRun('truth_levels', '', sw, Vw, yw, ew, {'Truth', t});
t = sw;
t.panelUnit = 'design';
list{end + 1} = simRun('truth_panel_unit', '', sw, Vw, yw, ew, {'Truth', t});
t = sw;
t.base = struct('quality', 1);
list{end + 1} = simRun('truth_base', '', sw, Vw, yw, ew, {'Truth', t});
t = sw;
t.fixed.sq.cost = 20;
list{end + 1} = simRun('truth_fixed', '', sw, Vw, yw, ew, {'Truth', t});
t = sw;
for f = {'sq', 'a', 'b'}
    t.model.utility.(f{1}) = strrep(t.model.utility.(f{1}), 'b_acc', 'b_access');
end
t.model.priors = struct('asc_sq', 0.2, 'b_q', [0.35 0.6], 'b_access', 0.3, 'b_cost', -0.012);
list{end + 1} = simRun('truth_names', '', sw, Vw, yw, ew, {'Truth', t});
t = sw;
t.colour = 1;
list{end + 1} = simRun('truth_unknown_field', '', sw, Vw, yw, ew, {'Truth', t});
t = sw;
t.model.priors.b_cost = 0.012;
list{end + 1} = simRun('cost_truth_positive', '', sw, Vw, yw, ew, {'Cost', 'b_cost', 'Truth', t});
list{end + 1} = simRun('order_truth_respondents', '', sw, Vw, yw, ew, {'Truth', gs, 'Respondents', 0});
% two models
[sm, Vm, ym, em] = simCase(cases, p, 'two_models');
ms = aslist(sm.models);
t = rmfield(sm, intersect(fieldnames(sm), {'models', 'weights'}));
t.model = ms{1};
list{end + 1} = simRun('truth_fewer_models', '', sm, Vm, ym, em, {'Model', 2, 'Truth', t});
list{end + 1} = simRun('model_fraction', '', sm, Vm, ym, em, {'Model', 1.5});
list{end + 1} = simRun('model_three_of_two', '', sm, Vm, ym, em, {'Model', 3});
list{end + 1} = simRun('model_other_case', '', sm, Vm, ym, em, {'Model', 'MAIN'});
list{end + 1} = simRun('model_empty', '', sm, Vm, ym, em, {'Model', []});
list{end + 1} = simRun('order_model_truth', '', sm, Vm, ym, em, {'Model', 3, 'Truth', gs});
list{end + 1} = simRun('cost_interaction_only_positive', '', sm, Vm, ym, em, {'Model', 2, 'Cost', 'b_qa'});
% coefficients taken as known
[sk, Vk, yk, ek] = simCase(cases, p, 'exclude_known');
list{end + 1} = simRun('known', '', sk, Vk, yk, ek, {});
list{end + 1} = simRun('order_known_respondents', '', sk, Vk, yk, ek, {'Respondents', 0});
[sn, Vn, yn, en] = simCase(cases, p, 'exclude_nuisance');
list{end + 1} = simRun('known_truth', '', sn, Vn, yn, en, {'Truth', sk});
% Cost: one condition at a time
[sx, Vx, yx, ex] = simCase(cases, p, 'coding_mix');
list{end + 1} = simRun('cost_effects_negative', '', sx, Vx, yx, ex, {'Cost', 'b_brand[3]'});
[sx, Vx, yx, ex] = simCase(cases, p, 'scenario');
list{end + 1} = simRun('cost_interaction_only', '', sx, Vx, yx, ex, {'Cost', 'b_tb'});
[sx, Vx, yx, ex] = simCase(cases, p, 'three_factors');
list{end + 1} = simRun('cost_three_factors', '', sx, Vx, yx, ex, {'Cost', 'b_x'});
list{end + 1} = simRun('cost_constant_negative', '', sx, Vx, yx, ex, {'Cost', 'asc_d'});
[sx, Vx, yx, ex] = simCase(cases, p, 'single_level');
list{end + 1} = simRun('cost_fixed_and_free_positive', '', sx, Vx, yx, ex, {'Cost', 'b_w'});
[ce, Ve] = simCostSpec('E');
list{end + 1} = simRun('cost_two_attributes', '', ce, Ve, [], {}, {'Cost', 'b_e'});
[ce, Ve] = simCostSpec('F');
list{end + 1} = simRun('cost_fixed_factor', '', ce, Ve, [], {}, {'Cost', 'b_f'});
[ce, Ve] = simCostSpec('D');
list{end + 1} = simRun('cost_main_and_interaction', '', ce, Ve, [], {}, {'Cost', 'b_d'});
recs = cell(1, numel(list));
for i = 1:numel(list)
    run = list{i};
    rec = struct('id', run.id, 'identifier', '', 'message', '');
    rec.spec = run.spec;
    rec.values = arr(run.V);
    rec.blocks = arr(run.y);
    rec.options = simPairs(run.args);
    ea = run.evalArgs;
    if ~isempty(run.y), ea = [{'Blocks', run.y} ea]; end %#ok<AGROW>
    args = run.args;
    try
        r = dce_evaluate(run.spec, run.V, 'Verbose', 0, ea{:});
        rec.result = simResult(r);
    catch err
        rec.evaluateError = errOut(err);
        recs{i} = rec;
        continue
    end
    try
        dce_simulate(r, args{:}, 'Verbose', 0);
    catch err
        rec.identifier = err.identifier;
        rec.message = err.message;
    end
    recs{i} = rec;
end
end

function pr = simProbes(cases, p)
% MATLAB's own behaviour that the port has to know: how sprintf rounds, how inputParser reads names.
vals = [0.5 1.5 2.5 3.5 4.5 0.25 0.35 0.45 0.05 0.15 12.5 97.5 99.5 2.675 1.005 0.125 0.375 62.5 87.5 37.5 100 0 1e-9 99.99 0.049999 5 95 -0.5 -2.5];
pr = struct();
pr.values = arr(vals);
pr.sprintf0 = arrayfun(@(v) sprintf('%.0f', v), vals, 'UniformOutput', false);
pr.sprintf1 = arrayfun(@(v) sprintf('%.1f', v), vals, 'UniformOutput', false);
pr.sprintfNaN = {sprintf('%.0f', NaN), sprintf('%.1f', NaN), sprintf('%.0f', Inf), sprintf('%d', 600), sprintf('%d', 1e5)};
[sw, Vw, yw, ew] = simCase(cases, p, 'water_main_fixed');
rw = dce_evaluate(sw, Vw, 'Verbose', 0, 'Blocks', yw, ew{:});
pr.partialNames = [];
try
    o = dce_simulate(rw, 'resp', 30, 'REPLICATIONS', 2, 'verb', 0);
    pr.partialNames = arr([o.respondents o.replications]);
catch err
    pr.partialNamesError = errOut(err);
end
pr.unknownOption = simTry(@() dce_simulate(rw, 'Nope', 1, 'Verbose', 0));
pr.ambiguousOption = simTry(@() dce_simulate(rw, 'Re', 5, 'Verbose', 0));
pr.secondPositional = simTry(@() dce_simulate(rw, Vw, 'Verbose', 0));
pr.negativeSeed = simTry(@() dce_simulate(rw, 'Seed', -1, 'Replications', 2, 'Verbose', 0));
pr.fractionalSeed = simTry(@() dce_simulate(rw, 'Seed', 1.5, 'Replications', 2, 'Verbose', 0));
end

function e = simTry(f)
e = struct('identifier', '', 'message', '');
try
    f();
catch err
    e = errOut(err);
end
end

function recs = simCrafted()
% Inputs written for the estimator alone (simMnl, the copy of mnl in dce_simulate.m that the runs
% above check): starts far from the maximum, where steps are halved or no step is acceptable; a fit
% that converges outside the bounds; inputs without a likelihood or without information.
P = 2;
J = 3;
S = 8;
Xt = reshape(mod((1:P * J * S) * 7, 11) - 5, P, J, S) / 3;
cnt = reshape(mod((1:J * S) * 5, 7), J, S);
nTask = sum(cnt, 1)';
list = {};
starts = [0 0; 3 -3; 10 10; -20 5; 50 -50; 1 1; 2 0; 0 4; -4 -4; 6 -1; 0.5 8];
for i = 1:size(starts, 1)
    list{end + 1} = struct('id', sprintf('start_%d', i), 'Xt', Xt, 'cnt', cnt, 'nTask', nTask, 'start', starts(i, :)'); %#ok<AGROW>
end
list{end + 1} = struct('id', 'scaled_regressors', 'Xt', Xt * 1e-4, 'cnt', cnt, 'nTask', nTask, 'start', [0; 0]);
c2 = cnt;
c2(1, 1) = NaN;
list{end + 1} = struct('id', 'count_not_a_number', 'Xt', Xt, 'cnt', c2, 'nTask', nTask, 'start', [0; 0]);
X2 = Xt;
X2(1, 1, 1) = Inf;
list{end + 1} = struct('id', 'infinite_regressor', 'Xt', X2, 'cnt', cnt, 'nTask', nTask, 'start', [0.5; -0.5]);
X3 = Xt;
X3(2, :, :) = 0;
list{end + 1} = struct('id', 'regressor_without_variation', 'Xt', X3, 'cnt', cnt, 'nTask', nTask, 'start', [0; 0]);
recs = cell(1, numel(list));
for i = 1:numel(list)
    q = list{i};
    [b, V, ok, f] = simMnl(q.Xt, q.cnt, q.nTask, q.start);
    rec = struct('id', q.id, 'ok', ok, 'iterations', f.it, 'loglik', f.ll, 'halvings', f.nh, 'why', f.why);
    rec.Xt = arr(q.Xt);         % P-by-J-by-S
    rec.cnt = arr(q.cnt);       % J-by-S
    rec.nTask = arr(q.nTask);
    rec.start = arr(q.start);
    rec.b = arr(b);
    rec.V = arr(V);
    recs{i} = rec;
end
end

% =============================================================================
% Work package M1-S3 of the Python port: candidate pools (dd_candidates), the exhaustive
% search (dd_exhaustive) and row exchange (dd_rowexchange). Files in tests/reference/s3.
function refS3(p)
out = fullfile(p.Out, 's3');
if ~isfolder(out), mkdir(out); end
t0 = tic;

% ---- randperm of an mt19937ar stream, which dd_candidates uses for its sample (Python reproduces it)
sizes = [1 1; 2 1; 2 2; 3 2; 4 1; 5 1; 7 7; 8 2; 9 2; 9 3; 12 3; 13 3; 20 5; 21 5; 20 19; 20 20; 50 12; 50 13; 100 24; 100 25; ...
    100 26; 300 300; 1152 200; 1152 287; 1152 288; 1152 289; 1152 1000; 3001 750; 3001 751; 3001 3000; 5000 4999; ...
    12000 3000; 12001 3000; 60000 3000; 60000 20000];
rp = {};
for i = 1:size(sizes, 1)
    for seed = [0 1 7002 99991]
        rs = RandStream('mt19937ar', 'Seed', seed);
        q = randperm(rs, sizes(i, 1), sizes(i, 2));
        rp{end + 1} = s3Perm(sizes(i, 1), sizes(i, 2), seed, q, rand(rs)); %#ok<AGROW>
    end
end
for n = [1 2 5 24 60 1000]
    for seed = [0 3 12345]
        rs = RandStream('mt19937ar', 'Seed', seed);
        q = randperm(rs, n);
        rp{end + 1} = s3Perm(n, -1, seed, q, rand(rs)); %#ok<AGROW>
    end
end
writeJson(fullfile(out, 'randperm.json'), rp, false);

% ---- candidate pools
bayes23 = s3Case('task_t23_large');
bayes23.model.priors.b_f = 'N(0.2, 0.08)';
bayes23.model.priors.b_w = 'N(0.35, 0.1)';
bayes23.model.priors.b_c = 'N(-0.015, 0.004)';
bayes23.model.priors.asc_sq = 'U(0, 0.6)';
one = struct();                         % a single design column
one.alternatives = {'a', 'sq'};
one.attributes = struct('price', [0 1 2 3]);
one.altLevels = struct('a', struct('price', [1 2 3]));
one.fixed = struct('sq', struct('price', 0));
one.model = struct('type', 'mnl', 'utility', struct('a', 'b_p*price', 'sq', 'asc_sq'), 'priors', struct('b_p', -0.4, 'asc_sq', 0.1));
one.rows = 3;
w01 = s3Case('two_models');
w01.weights = [0; 1];
pc = {};
pc{end + 1} = s3Pool('base3', s3Case('base3'), struct(), 12);
pc{end + 1} = s3Pool('constraint_operators', s3Case('constraint_operators'), struct(), 12);
pc{end + 1} = s3Pool('two_models', s3Case('two_models'), struct(), 12);
pc{end + 1} = s3Pool('two_models_w01', w01, struct(), 12);
pc{end + 1} = s3Pool('three_factors', s3Case('three_factors'), struct(), 12);
pc{end + 1} = s3Pool('one_column', one, struct(), 12);
pc{end + 1} = s3Pool('base2_sampled_tasks', s3Case('base2'), struct('CandidateMax', 100), 12);
pc{end + 1} = s3Pool('base2_sampled_tasks_seed5', s3Case('base2'), struct('CandidateMax', 100, 'Seed', 5), 12);
pc{end + 1} = s3Pool('base2_subset_200', s3Case('base2'), struct('CandidateMax', 200), 12);
pc{end + 1} = s3Pool('base2_subset_400', s3Case('base2'), struct('CandidateMax', 400, 'Seed', 3), 12);
pc{end + 1} = s3Pool('dominance_off_subset_2000', s3Case('dominance_off'), struct('CandidateMax', 2000), 12);
pc{end + 1} = s3Pool('t23_large', s3Case('task_t23_large'), struct(), 12);
pc{end + 1} = s3Pool('water_main_bayes', s3Case('water_main_bayes'), struct('BayesDraws', 16), 6);
pc{end + 1} = s3Pool('bayes_median_uniform', s3Case('bayes_median_uniform'), struct('BayesDraws', 16), 6);
pc{end + 1} = s3Pool('t23_bayes_screen', bayes23, struct('BayesDraws', 256), 2);
writeJson(fullfile(out, 'candidates.json'), pc, true);

% ---- exhaustive search of tiny problems
tiny = struct();
tiny.alternatives = {'a', 'b'};
tiny.attributes = struct('q', [0 1 2], 'p', [1 2 3]);
tiny.model = struct('type', 'mnl', 'utility', struct('a', 'b_q*q + b_p*p', 'b', 'b_q*q + b_p*p'), 'priors', struct('b_q', 0.4, 'b_p', -0.5));
tiny.rows = 4;
ex = {};
ex{end + 1} = s3Exhaustive('tiny_strict', tiny, struct());
s = tiny; s.reject = {'a.q == 2 & b.p == 3', 'abs(a.p - b.p) > 1'};
ex{end + 1} = s3Exhaustive('tiny_constraints', s, struct());
s = tiny; s.rows = 6; s.reject = {'a.q == 2 & b.p == 3'};
ex{end + 1} = s3Exhaustive('tiny_constraints_6', s, struct());
s.frequency = struct('q', struct('min', 1, 'max', 3));
ex{end + 1} = s3Exhaustive('tiny_constraints_bounds', s, struct());
s = tiny; s.rows = 6; s.frequency = struct('q', struct('min', [1 1 1], 'max', [3 3 2]), 'p', struct('a', struct('exact', [2 2 2])));
ex{end + 1} = s3Exhaustive('tiny_frequency', s, struct());
s = tiny; s.rows = 3; s.balance = 'none';
ex{end + 1} = s3Exhaustive('tiny_none', s, struct());
s.unique = false; s.mirror = false;
ex{end + 1} = s3Exhaustive('tiny_multiset', s, struct());
s = tiny; s.rows = 3; s.balance = 'none'; s.mirror = false;
ex{end + 1} = s3Exhaustive('tiny_no_mirror', s, struct());
s = tiny; s.model.priors = struct('b_q', 'N(0.4, 0.2)', 'b_p', 'N(-0.5, 0.2)');
ex{end + 1} = s3Exhaustive('tiny_bayes', s, struct('BayesDraws', 8));
s.model.stat = 'median'; s.criterion = 'a';
ex{end + 1} = s3Exhaustive('tiny_bayes_median_a', s, struct('BayesDraws', 8));
s = s3Case('two_models'); s.rows = 3; s = rmfield(s, 'blocks'); s.balance = 'none'; s.reject = {'a.cost > 20', 'b.cost < 30'};
ex{end + 1} = s3Exhaustive('two_models_small', s, struct());
s.criterion = 'a';
ex{end + 1} = s3Exhaustive('two_models_small_a', s, struct());
s = s3Case('exclude_known'); s.rows = 3; s = rmfield(s, 'blocks'); s.balance = 'none'; s.reject = {'a.cost > 20', 'b.cost < 30'};
ex{end + 1} = s3Exhaustive('exclude_known_small', s, struct());
s.excludeMode = 'nuisance';
ex{end + 1} = s3Exhaustive('exclude_nuisance_small', s, struct());
ex{end + 1} = s3Exhaustive('one_column', one, struct());
% the errors
ex{end + 1} = s3Exhaustive('err_too_large', s3Case('base3'), struct());
s = tiny; s.rows = 3; s.balance = 'none';
ex{end + 1} = s3Exhaustive('err_limit', s, struct('ExhaustiveMax', 100));
ex{end + 1} = s3Exhaustive('err_few_tasks', s3Case('task_t22_infeasible'), struct());
ex{end + 1} = s3Exhaustive('err_pool', s3Case('base2'), struct('CandidateMax', 200));
s = tiny; s.reject = {'a.q ~= 2'};
ex{end + 1} = s3Exhaustive('err_frequencies', s, struct());
s = tiny; s.rows = 5; s.reject = {'a.q == 2 & b.p == 3', 'abs(a.p - b.p) > 1'};
ex{end + 1} = s3Exhaustive('err_frequencies_5', s, struct());
s = tiny; s.rows = 3; s.balance = 'none'; s.dominance = false; s.require = {'a.q == b.q'};
ex{end + 1} = s3Exhaustive('err_not_identified', s, struct());
s = tiny; s.rows = 3; s.balance = 'none';
ex{end + 1} = s3Exhaustive('err_maxtime', s, struct(), 0);
writeJson(fullfile(out, 'exhaustive.json'), ex, true);

% ---- row exchange from given starts, with the order in which it visited the rows
freq23 = struct('forest', struct('min', 12, 'max', 18), 'water', struct('min', 16, 'max', 24), 'paths', struct('min', 25, 'max', 35), ...
    'jobs', struct('min', 16, 'max', 24), 'cost', struct('min', 7, 'max', 13));
t23 = s3Case('task_t23_large');
t23.frequency = freq23;
bayes23.frequency = freq23;
rx = {};
rx{end + 1} = s3Exchange('water_none', s3None('water_main_fixed'), struct(), 3, '');
rx{end + 1} = s3Exchange('water_none_one_pass', s3None('water_main_fixed'), struct('MaxPasses', 1), 1, '');
rx{end + 1} = s3Exchange('water_none_not_identified', s3None('water_main_fixed'), struct(), 1, 'singular');
rx{end + 1} = s3Exchange('frequency_rules', s3Case('frequency_rules'), struct(), 3, '');
s = s3Case('frequency_rules'); s.mirror = false;
rx{end + 1} = s3Exchange('frequency_rules_no_mirror', s, struct(), 2, '');
rx{end + 1} = s3Exchange('balance_none_maxprob', s3Case('balance_none_maxprob'), struct(), 3, '');
rx{end + 1} = s3Exchange('constraint_operators', s3Case('constraint_operators'), struct(), 2, '');
rx{end + 1} = s3Exchange('decimal_levels', s3Case('decimal_levels'), struct(), 2, '');
rx{end + 1} = s3Exchange('dominance_list_sq', s3Case('dominance_list_sq'), struct(), 2, '');
rx{end + 1} = s3Exchange('criterion_a_none', s3None('criterion_a'), struct(), 2, '');
rx{end + 1} = s3Exchange('two_models_none', s3None('two_models'), struct(), 2, '');
s = s3None('two_models'); s.weights = [0; 1];
rx{end + 1} = s3Exchange('two_models_w01_none', s, struct(), 2, '');
rx{end + 1} = s3Exchange('exclude_known_none', s3None('exclude_known'), struct(), 2, '');
s = s3None('exclude_known'); s.criterion = 'a';
rx{end + 1} = s3Exchange('exclude_known_a_none', s, struct(), 2, '');
rx{end + 1} = s3Exchange('exclude_nuisance_none', s3None('exclude_nuisance'), struct(), 2, '');
rx{end + 1} = s3Exchange('three_factors', s3Case('three_factors'), struct(), 2, '');
rx{end + 1} = s3Exchange('repeats_allowed_none', s3None('dominance_text_on'), struct(), 2, '');
rx{end + 1} = s3Exchange('water_bayes_none', s3None('water_main_bayes'), struct('BayesDraws', 32), 2, '');
rx{end + 1} = s3Exchange('bayes_median_a_none', s3None('bayes_median_uniform'), struct('BayesDraws', 8), 2, '');
rx{end + 1} = s3Exchange('bayes_median_d_none', s3Stat(s3None('water_main_bayes'), 'median'), struct('BayesDraws', 32), 2, '');
rx{end + 1} = s3Exchange('bayes_median_d_none_top2', s3Stat(s3None('water_main_bayes'), 'median'), struct('BayesDraws', 32, 'ScreenTop', 2), 2, '');
rx{end + 1} = s3Exchange('t23_bounds', t23, struct(), 2, '');
rx{end + 1} = s3Exchange('t23_bounds_small_pool', t23, struct('CandidateMax', 400), 2, '');
rx{end + 1} = s3Exchange('t23_bayes_screen', bayes23, struct('BayesDraws', 256), 1, '');
small23 = rmfield(bayes23, 'blocks');       % 12 rows: the same pool, a seventh of the work
small23.rows = 12;
small23.frequency = struct('forest', struct('min', 2, 'max', 4), 'water', struct('min', 3, 'max', 5), 'paths', struct('min', 4, 'max', 8), ...
    'jobs', struct('min', 3, 'max', 5), 'cost', struct('min', 1, 'max', 3));
rx{end + 1} = s3Exchange('t23_bayes_screen_small', small23, struct('BayesDraws', 256), 2, '');
hdr = struct('threads', maxNumCompThreads, 'matlab', version);
hdr.cases = rx;
writeJson(fullfile(out, 'rowexchange.json'), hdr, true);
fprintf('REF s3: %d permutations, %d pools, %d exhaustive searches, %d row-exchange cases  %6.1f s\n', numel(rp), numel(pc), numel(ex), numel(rx), toc(t0));
end

function r = s3Perm(n, k, seed, q, nxt)
% One call of randperm: the first values, a checksum of all, and the next uniform number of the stream.
r = struct('n', n, 'k', k, 'seed', seed, 'next', nxt, 'sum', sum(q .* (1:numel(q))));
r.first = arr(q(1:min(end, 200)));
end

function spec = s3Case(id)
% The specification of a case of the main dump: corpus.json, or a gold specification of tests/ai_tasks/tasks.json.
persistent byId
if isempty(byId)
    here = fileparts(mfilename('fullpath'));
    byId = struct();
    corpus = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'corpus.json')));
    cs = aslist(corpus.cases);
    for i = 1:numel(cs)
        byId.(cs{i}.id) = cs{i}.spec;
    end
    ts = aslist(jsondecode(fileread(fullfile(here, 'tests', 'ai_tasks', 'tasks.json'))));
    for i = 1:numel(ts)
        if isfield(ts{i}, 'gold') && isstruct(ts{i}.gold)
            byId.(['task_' ts{i}.id]) = ts{i}.gold;
        end
    end
end
spec = byId.(id);
end

function spec = s3None(id)
% A case without level balance, so that whole tasks can be exchanged.
spec = s3Case(id);
spec.balance = 'none';
end

function spec = s3Stat(spec, stat)
spec.model.stat = stat;
end

function [C, Cs, DR, o, pool] = s3Setup(spec, opts)
% What dce_design prepares before the search (dce_design.m, lines 93, 143, 144, 188).
a = nv(opts);
C = dd_compile(spec);
o = dd_options(C.spec, 'Verbose', 0, a{:});
Cs = dd_searchmodel(C, o);
[DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0);
pool = dd_candidates(Cs, DR, o);
end

function rec = s3Head(id, spec, opts, Cs, DR, pool)
rec = struct('id', id, 'options', opts);
rec.spec = spec;
rec.n = size(pool.D, 1);
rec.all = pool.all;
rec.full = arr(pool.full);
rec.rsubN = arr(cellfun(@numel, pool.rsub));
rec.stat = {Cs.model.stat};
rec.R = arr([DR.R]);
rec.B = cell(1, Cs.M);
for m = 1:Cs.M
    rec.B{m} = arr(DR(m).B);
end
rec.D = arr(pool.D);
end

function rec = s3Pool(id, spec, opts, nShow)
% The candidate pool of dd_candidates; regressors and informations of its first nShow tasks.
[~, Cs, DR, ~, pool] = s3Setup(spec, opts);
rec = s3Head(id, spec, opts, Cs, DR, pool);
ns = min(nShow, rec.n);
rec.X = cell(1, Cs.M);
rec.I = cell(1, Cs.M);
for m = 1:Cs.M
    if isempty(pool.X{m}), continue; end
    rec.X{m} = arr(pool.X{m}(:, :, 1:ns));
    rec.I{m} = arr(pool.I{m}(:, :, 1:ns, :));
end
end

function rec = s3Exhaustive(id, spec, opts, deadline)
% dd_exhaustive as dce_design calls it; with deadline, the options say that MaxTime has passed.
rec = struct('id', id, 'options', opts);
rec.spec = spec;
try
    [~, Cs, DR, o, pool] = s3Setup(spec, opts);
    rec = s3Head(id, spec, opts, Cs, DR, pool);
    if nargin > 3
        o.deadline = deadline;
        rec.deadline = deadline;
    end
    t = tic;
    [D, f, nTried, nValid] = dd_exhaustive(Cs, DR, o, pool);
    rec.seconds = toc(t);
    rec.design = arr(D);
    rec.objective = f;
    rec.nTried = nTried;
    rec.nValid = nValid;
catch err
    if ~strncmp(err.identifier, 'dce:', 4), rethrow(err); end
    rec.error = errOut(err);
end
end

function rec = s3Exchange(id, spec, opts, nStart, kind)
% dd_rowexchange from nStart designs of dd_initial (kind 'singular': from a design that does not
% identify the model). The stream is an mt19937ar one, and the order in which it made the search
% visit the rows is written out, so that another implementation can make the same moves.
[C, Cs, DR, o, pool] = s3Setup(spec, opts);
rec = s3Head(id, spec, opts, Cs, DR, pool);
act = find(Cs.w > 0)';
rec.runs = {};
for i = 1:nStart
    if strcmp(kind, 'singular')
        % no task shows the last level of the first attribute in either alternative: its dummy is always 0
        ii = find(pool.D(:, 1) ~= C.L(1) & pool.D(:, 4) ~= C.L(4));
        D0 = pool.D(ii(round(linspace(1, numel(ii), C.S))), :);
    else
        D0 = dd_initial(Cs, RandStream('mt19937ar', 'Seed', 1000 + i));
    end
    seed = 2000 + i;
    secs = zeros(1, 4);
    for rep = 1:numel(secs)                 % the first call of a session is slow; the shortest time counts
        rs = RandStream('mt19937ar', 'Seed', seed);
        t = tic;
        [D1, obj, st] = dd_rowexchange(Cs, D0, DR, o, rs, pool);
        secs(rep) = toc(t);
        if secs(rep) > 1, secs = secs(1:rep); break; end
    end
    rs = RandStream('mt19937ar', 'Seed', seed);
    orders = zeros(st.passes, C.S);
    for q = 1:st.passes
        orders(q, :) = randperm(rs, C.S);
    end
    run = struct('seed', seed, 'objective', obj, 'passes', st.passes, 'evaluations', st.evaluations, 'moves', st.moves, ...
        'timedOut', st.timedOut, 'seconds', min(secs));
    run.start = arr(D0);
    run.design = arr(D1);
    run.orders = arr(orders);
    f0 = 0;
    run.G = cell(1, Cs.M);
    for m = act
        It = sum(dd_rowinfo(Cs.model(m), dd_X(Cs.model(m), D0), DR(m)), 3);
        f0 = f0 + Cs.w(m) * dd_crit(It, Cs.model(m), Cs.criterion);
        g = dd_critgrad(It, Cs.model(m), Cs.criterion);
        if numel(g) <= 20000
            run.G{m} = arr(g);
        end
    end
    run.objective0 = f0;
    [~, ~, st2] = dd_rowexchange(Cs, D1, DR, o, RandStream('mt19937ar', 'Seed', seed + 1), pool);
    run.movesAgain = st2.moves;
    % the design after every pass (one pass per call on the same stream visits the rows in the same order); with the
    % orders this tells every replacement that was made, because a pass visits a row once
    rs = RandStream('mt19937ar', 'Seed', seed);
    o1 = o;
    o1.MaxPasses = 1;
    Dp = D0;
    after = zeros(C.S, C.K, st.passes);
    made = 0;
    for q = 1:st.passes
        [Dp, ~, stq] = dd_rowexchange(Cs, Dp, DR, o1, rs, pool);
        after(:, :, q) = Dp;
        made = made + stq.moves;
    end
    if ~isequal(Dp, D1) || made ~= st.moves
        error('dce:dev:passes', 'dd_rowexchange pass by pass does not make the replacements of one call (%s).', id);
    end
    run.after = arr(after);
    rec.runs{end + 1} = run;
end
end

% =============================================================================
% Work package M1-S2 of the Python port (python/PLAN.md, section 6.1): tests/reference/s2
function refS2(p)
% Reference numbers for crit.critgrad and search.localsearch of the Python package:
%   s2/critgrad.json     dd_critgrad for designs of several cases (D- and A-error, the prior
%                        means and draws, mean, median and midmean over the draws)
%   s2/localsearch.json  dd_localsearch from the random design of a case and from a start of
%                        dd_initial: the design reached, its objective, the counts, the order
%                        of the columns in every pass (so that Python can follow the same
%                        path), the time of two runs (the second one is warm); the last
%                        jobs make the search rank moves on a few prior draws first
%   s2/kicks.json        rounds of dd_kick and dd_localsearch with the column cache, as in
%                        dd_search: the start of every round, the counts, the time
% Runs when 'Only' is empty or matches 's2': dce_dev_reference('Only', '^s2$', 'Out', folder)
% writes these files only (besides errors.json and INDEX.json).
if ~isempty(p.Only) && isempty(regexp('s2', p.Only, 'once'))
    return
end
here = fileparts(mfilename('fullpath'));
out = fullfile(p.Out, 's2');
if ~isfolder(out), mkdir(out); end
head = struct('toolbox', dd_version(), 'matlab', version);

% ---- gradient of the criterion
ids = {'base3', 'exclude_known', 'exclude_nuisance', 'coding_mix', 'units', 'two_models', 'decimal_levels', ...
    'water_main_bayes', 'task_t24_constant_out', 'task_t23_large'};
recs = {};
for i = 1:numel(ids)
    C = dd_compile(s2Spec(here, ids{i}));
    Ds = {s2Random(C)};
    tags = {'random'};
    try
        Ds{2} = dd_initial(C, RandStream('mt19937ar', 'Seed', 21));
        tags{2} = 'initial';
    catch
    end
    if i == 1
        Ds{end + 1} = repmat(Ds{1}(1, :), C.S, 1); %#ok<AGROW>   every task the same: nothing is identified
        tags{end + 1} = 'singular'; %#ok<AGROW>
    end
    for q = 1:numel(Ds)
        for m = 1:C.M
            Mm = C.model(m);
            if ~strcmp(Mm.type, 'mnl'), continue; end
            X = dd_X(Mm, Ds{q});
            rb = RandStream('mt19937ar', 'Seed', 300 + m);
            Bs = {Mm.b0, Mm.b0 + (0.2 * abs(Mm.b0) + 0.05) .* randn(rb, Mm.P, 5)};
            for b = 1:2
                d = struct('R', size(Bs{b}, 2), 'B', Bs{b});
                It = sum(dd_rowinfo(Mm, X, d), 3);
                rec = struct('id', ids{i}, 'hash', C.hash, 'design', tags{q}, 'model', m, 'exMode', Mm.exMode);
                rec.D = arr(Ds{q});
                rec.B = arr(Bs{b});
                rec.It = arr(It);
                stats = {'mean'};
                if b == 2, stats = {'mean', 'median', 'midmean'}; end
                rec.variants = {};
                for cr = {'d', 'a'}
                    for st = stats
                        M2 = Mm;
                        M2.stat = st{1};
                        [G, exact] = dd_critgrad(It, M2, cr{1});
                        v = struct('criterion', cr{1}, 'stat', st{1}, 'exact', exact, 'f', dd_crit(It, M2, cr{1}));
                        v.G = arr(G);
                        rec.variants{end + 1} = v;
                    end
                end
                recs{end + 1} = rec; %#ok<AGROW>
            end
        end
    end
    fprintf('REF s2 critgrad %-28s ok\n', ids{i});
end
w = head;
w.records = recs;
writeJson(fullfile(out, 'critgrad.json'), w, true);

% ---- local search: case, prior draws, options, quick
jobs = {
    'base3', 1, {}, false
    'base2', 1, {}, false
    'water_main_fixed', 1, {}, false
    'coding_mix', 1, {}, false
    'scenario', 1, {}, false
    'labelled_dominance_list', 1, {}, false
    'dominance_list_sq', 1, {}, false
    'dominance_text_on', 1, {}, false
    'dominance_off', 1, {}, false
    'frequency_rules', 1, {}, false
    'balance_none_maxprob', 1, {}, false
    'constraint_operators', 1, {}, false
    'decimal_levels', 1, {}, false
    'units', 1, {}, false
    'exclude_nuisance', 1, {}, false
    'exclude_known', 1, {}, false
    'constants_false', 1, {}, false
    'criterion_a', 1, {}, false
    'two_models', 1, {}, false
    'single_level', 1, {}, false
    'three_factors', 1, {}, false
    'example_pilot', 1, {}, false
    'water_main_bayes', 32, {}, false
    'water_main_bayes', 32, {'FullCheck', true}, false
    'water_main_bayes', 128, {}, true
    'bayes_median_uniform', 32, {}, false
    'bayes_median_uniform', 32, {'FullCheck', true}, false
    'task_t01_basic_sq', 1, {}, false
    'task_t01_basic_sq', 1, {}, true
    'task_t02_dummy_base', 1, {}, false
    'task_t05_bayes_from_se', 128, {}, false
    'task_t05_bayes_from_se', 128, {'ScreenTop', 2, 'ScreenDraws', 4}, false
    'task_t06_constraints', 1, {}, false
    'task_t07_sq_own_level', 1, {}, false
    'task_t08_labelled', 1, {}, false
    'task_t14_scenario_interaction', 1, {}, false
    'task_t19_maxprob', 1, {}, false
    'task_t20_choose_rows', 1, {}, false
    'task_t21_no_priors', 1, {}, false
    'task_t23_large', 1, {}, false
    'task_t23_large', 1, {}, true
    'task_t24_constant_out', 1, {}, false
    'task_t25_wrong_sign', 1, {}, false
    'task_t05_bayes_from_se', 128, {'ScreenTop', 16}, false
    'bayes_median_uniform', 128, {'ScreenTop', 16, 'FullCheck', true}, false
    'water_main_bayes', 128, {'ScreenTop', 12, 'ScreenDraws', 4, 'FullCheck', true}, false
    'bayes_median_uniform', 64, {'ScreenTop', 20}, true};
recs = {};
for i = 1:size(jobs, 1)
    [C, Cs, DR, o] = s2Setup(here, jobs{i, 1}, jobs{i, 2}, jobs{i, 3});
    starts = {s2Random(C)};
    tags = {'random'};
    try
        starts{2} = dd_initial(Cs, RandStream('mt19937ar', 'Seed', 21));
        tags{2} = 'initial';
    catch
    end
    for q = 1:numel(starts)
        seed = 1000 + 10 * i + q;
        sec = zeros(1, 2);
        for rep = 1:2
            rs = RandStream('mt19937ar', 'Seed', seed);
            t0 = tic;
            [D1, obj, st] = dd_localsearch(Cs, starts{q}, DR, o, rs, {}, jobs{i, 4});
            sec(rep) = toc(t0);
        end
        rec = s2Record(jobs{i, 1}, C, Cs, DR, o);
        rec.start = tags{q};
        rec.quick = jobs{i, 4};
        rec.D0 = arr(starts{q});
        rec.f0 = s2Objective(Cs, starts{q}, DR);
        rec.D1 = arr(D1);
        rec.objective = obj;
        rec.fresh = s2Objective(Cs, D1, DR);
        rec.passes = st.passes;
        rec.evaluations = st.evaluations;
        rec.moves = st.moves;
        rec.timedOut = st.timedOut;
        rec.perms = arr(s2Perms(seed, C.K, st.passes + 4));
        rec.seconds = arr(sec);
        rec.rowsOK = all(dd_rowok(Cs, D1));
        rec.duplicates = nnz(dd_dups(Cs, D1));
        recs{end + 1} = rec; %#ok<AGROW>
        fprintf('REF s2 localsearch %-28s %-8s %8.3f s %8.3f s  %6d evaluations %5d moves\n', jobs{i, 1}, tags{q}, sec, st.evaluations, st.moves);
    end
end
w = head;
w.records = recs;
writeJson(fullfile(out, 'localsearch.json'), w, true);

% ---- rounds of perturbation and re-optimisation: case, prior draws, rounds
kjobs = {'task_t01_basic_sq', 1, 60; 'task_t05_bayes_from_se', 128, 24; 'task_t23_large', 1, 40; ...
    'frequency_rules', 1, 40; 'bayes_median_uniform', 32, 16};
recs = {};
for i = 1:size(kjobs, 1)
    [C, Cs, DR, o] = s2Setup(here, kjobs{i, 1}, kjobs{i, 2}, {});
    n = kjobs{i, 3};
    try
        Dinit = dd_initial(Cs, RandStream('mt19937ar', 'Seed', 21));
    catch
        Dinit = s2Random(C);
    end
    sec = zeros(1, 2);
    secKick = zeros(1, 2);
    for rep = 1:2
        rk = RandStream('mt19937ar', 'Seed', 400 + i);
        [D, f, st0] = dd_localsearch(Cs, Dinit, DR, o, RandStream('mt19937ar', 'Seed', 5000), {}, true);
        f0 = f;
        cache = {};
        Dk = zeros(C.S, C.K, n);
        Dend = zeros(C.S, C.K, n);
        fk = zeros(1, n);
        pk = zeros(1, n);
        ek = zeros(1, n);
        mk = zeros(1, n);
        acc = false(1, n);
        for q = 1:n
            t0 = tic;
            Dq = dd_kick(Cs, D, rk, o.KickSize);
            secKick(rep) = secKick(rep) + toc(t0);
            rs = RandStream('mt19937ar', 'Seed', 5000 + q);
            t0 = tic;
            [D2, f2, s2, cache] = dd_localsearch(Cs, Dq, DR, o, rs, cache, true);
            sec(rep) = sec(rep) + toc(t0);
            Dk(:, :, q) = Dq;
            Dend(:, :, q) = D2;
            fk(q) = f2;
            pk(q) = s2.passes;
            ek(q) = s2.evaluations;
            mk(q) = s2.moves;
            if f2 < f * (1 - o.Tol)
                D = D2;
                f = f2;
                acc(q) = true;
            end
        end
    end
    rec = s2Record(kjobs{i, 1}, C, Cs, DR, o);
    rec.Dinit = arr(Dinit);
    rec.startPerms = arr(s2Perms(5000, C.K, st0.passes + 4));
    rec.startObjective = f0;
    rec.startPasses = st0.passes;
    rec.startEvaluations = st0.evaluations;
    rec.startMoves = st0.moves;
    rec.rounds = n;
    rec.Dk = arr(Dk);
    rec.Dend = arr(Dend);
    rec.f = arr(fk);
    rec.passes = arr(pk);
    rec.evaluations = arr(ek);
    rec.moves = arr(mk);
    rec.accepted = arr(acc);
    rec.perms = cell(1, n);
    for q = 1:n
        rec.perms{q} = arr(s2Perms(5000 + q, C.K, pk(q) + 4));
    end
    rec.best = f;
    rec.seconds = arr(sec);
    rec.kickSeconds = arr(secKick);
    recs{end + 1} = rec; %#ok<AGROW>
    fprintf('REF s2 kicks %-28s %8.3f s %8.3f s  %6d evaluations %5d moves\n', kjobs{i, 1}, sec, sum(ek), sum(mk));
end
w = head;
w.records = recs;
writeJson(fullfile(out, 'kicks.json'), w, true);
end

function [C, Cs, DR, o] = s2Setup(here, id, nBayes, extra)
% The compiled case as the search sees it, with its draws (as in dce_design).
C = dd_compile(s2Spec(here, id));
o = dd_options(C.spec, 'Verbose', 0, extra{:});
Cs = dd_searchmodel(C, o);
[DR, Cs] = dd_draws(Cs, nBayes, o.RandomDraws, o.Seed, o.DrawType, 0);
end

function rec = s2Record(id, C, Cs, DR, o)
rec = struct('id', id, 'hash', C.hash, 'criterion', Cs.criterion);
rec.options = struct('ScreenTop', o.ScreenTop, 'ScreenDraws', o.ScreenDraws, 'FullCheck', logical(o.FullCheck), ...
    'MaxPasses', o.MaxPasses, 'Tol', o.Tol, 'KickSize', o.KickSize);
rec.w = arr(Cs.w);
rec.stat = {Cs.model.stat};
rec.R = arr([DR.R]);
rec.B = cell(1, C.M);
for m = 1:C.M
    rec.B{m} = arr(DR(m).B);
end
end

function f = s2Objective(Cs, D, DR)
f = 0;
for m = find(Cs.w > 0)'
    Mm = Cs.model(m);
    f = f + Cs.w(m) * dd_crit(sum(dd_rowinfo(Mm, dd_X(Mm, D), DR(m)), 3), Mm, Cs.criterion);
end
end

function P = s2Perms(seed, K, n)
% The column orders that dd_localsearch draws from a stream with this seed, pass by pass.
rs = RandStream('mt19937ar', 'Seed', seed);
P = zeros(n, K);
for q = 1:n
    P(q, :) = randperm(rs, K);
end
end

function D = s2Random(C)
% The design with the tag 'random' of the case files (see oneCase): feasible tasks drawn with seed 7.
K = C.K;
if K == 1
    Dt = (1:C.L(1))';
elseif prod(C.L) <= 2500
    g = cell(1, K);
    for k = 1:K
        g{k} = 1:C.L(k);
    end
    [g{:}] = ndgrid(g{:});
    Dt = cell2mat(cellfun(@(v) v(:), g, 'UniformOutput', false));
else
    rs = RandStream('mt19937ar', 'Seed', 20261231);
    Dt = zeros(600, K);
    for k = 1:K
        Dt(:, k) = randi(rs, C.L(k), 600, 1);
    end
end
good = find(dd_rowok(C, Dt) & ~dd_dups(C, Dt));
rs = RandStream('mt19937ar', 'Seed', 7);
pick = good(randperm(rs, numel(good), min(C.S, numel(good))));
pick = pick(mod(0:C.S - 1, numel(pick)) + 1);
D = Dt(pick, :);
end

function spec = s2Spec(here, id)
% The specification of a case, from where dce_dev_reference takes it.
if strcmp(id, 'example_pilot')
    spec = jsondecode(fileread(fullfile(here, 'examples', 'pilot.json')));
    return
end
if strncmp(id, 'task_', 5)
    t = aslist(jsondecode(fileread(fullfile(here, 'tests', 'ai_tasks', 'tasks.json'))));
    for i = 1:numel(t)
        if strcmp(['task_' t{i}.id], id)
            spec = t{i}.gold;
            return
        end
    end
end
c = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'corpus.json')));
c = aslist(c.cases);
for i = 1:numel(c)
    if strcmp(c{i}.id, id)
        spec = c{i}.spec;
        return
    end
end
error('dce:dev:case', 'No case %s.', id);
end

% =============================================================================
% Work package M4-O1 of the Python port: orthogonal designs (dce_orthogonal, private/dd_oa.m).
function refOrth(p)
% What dce_orthogonal returns for the calls of tests/reference/orth/calls.json (written by
% make_calls.py in that folder): the whole result with its report, or the error, written to
% <Out>/orth/orthogonal.json; and the arrays that dd_oa finds for the sequences of calls of that
% file, written to <Out>/orth/oa.json. Runs in a full dump, or alone with
%   dce_dev_reference('Only', '^orth$', 'Search', false, 'Out', folder)
here = fileparts(mfilename('fullpath'));
in = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'orth', 'calls.json')));
calls = aslist(in.calls);
folder = fullfile(p.Out, 'orth');
if ~isfolder(folder), mkdir(folder); end
recs = cell(1, numel(calls));
for i = 1:numel(calls)
    c = calls{i};
    rec = struct('id', c.id, 'about', c.about, 'via', c.via);
    rec.spec = c.spec;
    rec.options = c.options;
    if isfield(c, 'plain'), rec.plain = c.plain; end
    a = nv(c.options);
    t0 = tic;
    try
        if strcmp(c.via, 'design')
            r = dce_design(c.spec, 'Verbose', 0, a{:});
        else
            r = dce_orthogonal(c.spec, 'Verbose', 0, a{:});
        end
        s = resultOut(r);
        s.task = arr(r.design.Task);
        s.values = arr(r.design{:, 3:end});
        s.search = r.search;
        s.blocking = r.blocking;
        if ~isempty(r.blocking)
            s.blocking.blockSizes = arr(r.blocking.blockSizes);
        end
        s.report = dce_report(r);
        rec.result = s;
        rec.seconds = toc(t0);
        what = sprintf('%d rows', r.rows);
    catch err
        rec.error = errOut(err);
        what = err.identifier;
    end
    if isfield(c, 'cli') && isequal(c.cli, true)
        % the command line for a specification with type = 'orthogonal': check mode, then the files
        w = struct();
        [w.checkLine, ~, e] = fullCli(c.spec, '', 'Check', true);
        if ~isempty(e), w.checkError = errOut(e); end
        tmp = fullfile(folder, ['cli_' c.id]);
        if isfolder(tmp), rmdir(tmp, 's'); end      % left by a run that was stopped: dce_cli does not replace files
        [w.line, sm, e] = fullCli(c.spec, tmp);
        if isfolder(tmp), rmdir(tmp, 's'); end
        if isempty(e)
            w.fileKeys = reshape(fieldnames(sm.files), 1, []);
            w.summaryFields = reshape(fieldnames(sm), 1, []);
            w.summary = rmfield(sm, 'files');           % the paths are those of this computer
            w = rmfield(w, 'line');
        else
            w.error = errOut(e);
        end
        rec.cli = w;
    end
    recs{i} = rec;
    fprintf('REF orth %-28s %s\n', c.id, what);
end
out = struct('toolbox', dd_version(), 'matlab', version);
out.calls = recs;
writeJson(fullfile(folder, 'orthogonal.json'), out, true);
fprintf('REF orth: %d calls written\n', numel(recs));

% dd_oa itself: every sequence is a stream of its own, its calls follow each other on it
seqs = aslist(in.arrays);
recs = cell(1, numel(seqs));
for i = 1:numel(seqs)
    q = seqs{i};
    rec = struct('id', q.id, 'about', q.about, 'seed', q.seed);
    rs = RandStream('mt19937ar', 'Seed', q.seed);
    cl = aslist(q.calls);
    res = cell(1, numel(cl));
    for k = 1:numel(cl)
        Lv = reshape(cl{k}.levels, 1, []);
        w = struct('rows', cl{k}.rows, 'tries', cl{k}.tries);
        w.levels = arr(Lv);
        t0 = tic;
        try
            [A, isOA, dev] = dd_oa(cl{k}.rows, Lv, cl{k}.tries, rs);
            w.A = arr(A);
            w.isOA = isOA;
            w.maxDev = dev;
        catch err
            w.error = errOut(err);
        end
        w.seconds = toc(t0);
        res{k} = w;
    end
    rec.calls = res;
    rec.next = rand(rs);            % the next number of the stream: a reader that took the same numbers is at the same place
    recs{i} = rec;
    fprintf('REF orth arrays %-22s %d calls\n', q.id, numel(cl));
end
out = struct('toolbox', dd_version(), 'matlab', version);
out.sequences = recs;
writeJson(fullfile(folder, 'oa.json'), out, true);
fprintf('REF orth: %d sequences of arrays written\n', numel(recs));
end

% =============================================================================
% Work package M5-N2 of the Python port: the reader of Ngene design files (dce_readngd).
function refNgd(here, p)
% Writes <Out>/ngd/ngd.json: for every file of tests/reference/ngd/files.json (written
% by make_files.py there: synthetic .ngd files with invented content, none of a real
% study) the text as fileread decodes it, what dce_readngd returns for each of the calls
% listed and, where the entry asks for it, what dce_ngene and dce_evaluate make of the
% file. With probes.json: sscanf('%f'), the pattern of the line of bars and strcmpi on
% the texts of files.json. Runs when 'Only' is empty or matches 'ngd_reader':
%     dce_dev_reference('Only', '^ngd_reader$', 'Search', false, 'Out', folder)
if ~isempty(p.Only) && isempty(regexp('ngd_reader', p.Only, 'once'))
    return
end
src = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'ngd', 'files.json')));
list = aslist(src.files);
out = fullfile(p.Out, 'ngd');
if ~isfolder(out), mkdir(out); end
tmp = 'ngd_reader_files';       % relative to the current folder, so that no path of this computer gets into a message
if isfolder(tmp), rmdir(tmp, 's'); end
mkdir(tmp);
recs = cell(1, numel(list));
for i = 1:numel(list)
    s = list{i};
    folder = fullfile(tmp, s.id);
    mkdir(folder);
    file = fullfile(folder, s.name);
    bytes = uint8([]);
    if ~isempty(s.bytes)
        bytes = matlab.net.base64decode(s.bytes);
    end
    fid = fopen(file, 'w');
    if fid < 0
        error('dce:dev:write', 'Cannot write %s.', file);
    end
    fwrite(fid, bytes, 'uint8');
    fclose(fid);
    rec = struct('id', s.id, 'about', s.about, 'name', s.name, 'folder', folder);
    rec.text = arr(double(fileread(file)));
    second = aslist(s.which);       % the second argument of each call as MATLAB code; '' = no second argument
    rec.calls = cell(1, numel(second));
    for q = 1:numel(second)
        call = struct('which', second{q});
        args = {};
        if ~isempty(second{q})
            args = {eval(second{q})};
        end
        try
            [d, sc, al] = dce_readngd(file, args{:});
            call.design = ngdTable(d);
            call.script = arr(double(sc));
            call.all = ngdTable(al);
        catch err
            call.error = errOut(err);
        end
        rec.calls{q} = call;
    end
    if ~isempty(s.chain)
        rec.ngene = cell(1, 2);
        for em = [false true]
            tr = struct('emulate', em);
            try
                [spec, notes] = dce_ngene(file, 'Emulate', em);
                tr.spec = spec;
                tr.notes = reshape(notes, 1, []);
                tr.hash = dd_spechash(spec);
            catch err
                tr.error = errOut(err);
            end
            rec.ngene{em + 1} = tr;
        end
    end
    if strcmp(s.chain, 'evaluate')
        try
            rec.evaluate = ngdResult(dce_evaluate(file, file, 'Verbose', 0));
        catch err
            rec.evaluate = struct('error', errOut(err));
        end
    end
    recs{i} = rec;
end
rmdir(tmp, 's');
writeJson(fullfile(out, 'ngd.json'), recs, true);
writeJson(fullfile(out, 'probes.json'), ngdProbes(src), true);
fprintf('REF %d .ngd files written\n', numel(recs));
end

function s = ngdTable(t)
% A table of dce_readngd: the names of its variables and its numbers.
s = struct();
s.names = reshape(t.Properties.VariableNames, 1, []);
s.data = arr(table2array(t));
end

function s = ngdResult(r)
% What dce_evaluate made of the design in an .ngd file under the script of the same file.
s = struct('specHash', r.specHash, 'rows', r.rows, 'objective', r.objective);
s.columns = reshape(r.columns, 1, []);
s.blocks = arr(r.blocks);
s.table = ngdTable(r.design);
s.notes = reshape(r.notes, 1, []);
s.constraintsOK = r.checks.constraintsOK;
s.frequenciesOK = r.checks.frequenciesOK;
s.models = cell(1, numel(r.models));
for m = 1:numel(r.models)
    q = r.models(m);
    s.models{m} = struct('name', q.name, 'type', q.type, 'Derror', q.Derror, 'DerrorFixed', q.DerrorFixed, ...
        'AerrorFixed', q.AerrorFixed, 'se', arr(q.se));
end
end

function pr = ngdProbes(src)
% MATLAB functions that dce_readngd relies on and Python has to copy: input and result.
% Texts are echoed as character codes, numbers are written as the 16 hexadecimal digits
% of num2hex, so that nothing depends on how a number or a control character is printed.
pr = struct();
S = aslist(src.sscanf);
q = cell(1, numel(S));
for i = 1:numel(S)
    v = sscanf(S{i}, '%f');
    h = {};
    if ~isempty(v)
        h = reshape(cellstr(num2hex(v(:))), 1, []);
    end
    one = struct('text', arr(double(S{i})), 'count', numel(v));
    one.hex = h;
    q{i} = one;
end
pr.sscanf = q;
S = aslist(src.bars);
q = cell(1, numel(S));
for i = 1:numel(S)
    q{i} = struct('text', arr(double(S{i})), 'bars', ~isempty(regexp(S{i}, '^\|+\s*$', 'once')), 'blank', isempty(strtrim(S{i})));
end
pr.bars = q;
S = aslist(src.names);
q = cell(1, numel(S));
for i = 1:numel(S)
    q{i} = struct('text', arr(double(S{i})), 'design', strcmpi(S{i}, 'Design'), 'situation', strcmpi(S{i}, 'Choice situation'));
end
pr.names = q;
pr.system = struct('pc', ispc, 'matlab', version, 'encoding', feature('DefaultCharacterSet'));
end

% Work package M3-L1 of the Python port (python/PLAN.md, section 7): tests/reference/l1
function refL1(p)
% Reference numbers for the Laplace surrogate of panel mixed logit models (laplace.py,
% search/model.py, the Laplace parts of draws.py and crit.py of the Python package):
%   l1/cases.json     per panel specification: the models that dd_searchmodel builds for the
%                     three surrogates, the draws of dd_draws for them (with the uniform
%                     points behind them, Sobol and Halton), and for given designs and blocks
%                     dd_lapinfo (all outputs, subsets of the draws, several designs at once),
%                     dd_lapdesign, dd_crit and dd_critgrad with the surrogate
%   l1/searches.json  dd_localsearch with the surrogate from the random design of dce_dev_reference
%                     and from a start of dd_initial (end design, counts, column orders, time), the
%                     last four jobs with the surrogates 'mnl' and 'rp';
%                     rounds of dd_kick and dd_localsearch with the column cache; dd_rowexchange
%                     from starts of dd_initial with the order of the rows in every pass
%   l1/ranking.json   designs of one specification: the criterion of the surrogate as the search
%                     sees it, the Laplace criterion block by block (dd_lapdesign, 256 draws),
%                     and the panel D-error of dce_evaluate
%   l1/speed.json     seconds per call of dd_lapinfo and dd_crit for stacks of several sizes
% Runs when 'Only' is empty or matches 'l1': dce_dev_reference('Only', '^l1$', 'Out', folder)
% writes these files only (besides errors.json and INDEX.json). 'Only', '^l1_cases$' (or
% _searches, _ranking, _speed) writes one of them.
part = '';
if ~isempty(p.Only)
    tok = regexp(p.Only, 'l1(_[a-z]+)?', 'match', 'once');
    if isempty(tok) || isempty(regexp(tok, p.Only, 'once'))
        return
    end
    part = strrep(tok, 'l1', '');
end
out = fullfile(p.Out, 'l1');
if ~isfolder(out), mkdir(out); end
head = struct('toolbox', dd_version(), 'matlab', version, 'threads', maxNumCompThreads);
t0 = tic;

% ---- specifications
panel = s3Case('panel_blocks_exact');
logn = s3Case('panel_bayes_lognormal');
four = s3Case('rp_four_distributions');
four.model.type = 'rppanel';
bfour = s3Case('rp_bayes');
bfour.model.type = 'rppanel';
bmed = bfour;
bmed.model.stat = 'median';
bmed.criterion = 'a';
unit2 = panel;
unit2.panelUnit = 'design';
uneq = panel;
uneq.rows = 11;
known = panel;
known.exclude = {'b_acc'};
known.excludeMode = 'known';
nuis = panel;
nuis.exclude = {'b_q'};
noconst = panel;
noconst.constants = false;
noconst.model.random = struct('b_q', 'lognormal(0.3)', 'b_acc', 'uniform(0.6)');
noconst.model.priors.b_q = -0.7;
norand = panel;
norand.model.random = struct('b_q', 'fixed', 'b_acc', 'fixed');
small = struct('LaplaceDraws', 8, 'RandomDraws', 16);
bsmall = struct('LaplaceDraws', 8, 'PanelBayesDraws', 3, 'BayesDraws', 8, 'RandomDraws', 16);

if isempty(part) || strcmp(part, '_cases')
    cs = {};
    cs{end + 1} = l1Case('panel_blocks_exact', 'two blocks of six tasks, two normal coefficients; default options (32 coefficient draws)', panel, struct());
    cs{end + 1} = l1Case('panel_simulated', 'the same model; an odd number of coefficient draws (7 becomes 8), another seed', s3Case('panel_simulated'), struct('LaplaceDraws', 7, 'Seed', 5, 'RandomDraws', 16));
    cs{end + 1} = l1Case('panel_unit_design', 'panelUnit = design, 8 rows: one respondent answers every row', s3Case('panel_unit_design'), small);
    cs{end + 1} = l1Case('panel_bayes_lognormal', 'a negative lognormal coefficient, Bayesian mean and Bayesian spread: 3 prior draws times 8 coefficient draws', logn, bsmall);
    cs{end + 1} = l1Case('mnl_plus_panel', 'a multinomial logit and a panel mixed logit', s3Case('mnl_plus_panel'), small);
    cs{end + 1} = l1Case('task_t09', 'gold specification t09: 24 rows in 4 blocks', s3Case('task_t09_panel_mxl'), small);
    cs{end + 1} = l1Case('task_t10', 'gold specification t10: multinomial logit and panel mixed logit, 24 rows in 4 blocks', s3Case('task_t10_mnl_plus_panel'), small);
    cs{end + 1} = l1Case('task_t18', 'gold specification t18: a negative lognormal cost coefficient, 16 rows in 4 blocks', s3Case('task_t18_lognormal_cost'), small);
    cs{end + 1} = l1Case('l1_four_distributions', 'normal, uniform, negative lognormal and triangular coefficients, one coefficient and the constant not random', four, small);
    cs{end + 1} = l1Case('l1_bayes_four', 'the four distributions with a Bayesian mean and a Bayesian spread; Halton draws', bfour, struct('LaplaceDraws', 6, 'PanelBayesDraws', 4, 'BayesDraws', 8, 'RandomDraws', 16, 'DrawType', 'halton'));
    cs{end + 1} = l1Case('l1_bayes_median_a', 'the same with the median over the prior draws (searched as midmean) and the A-error', bmed, bsmall);
    cs{end + 1} = l1Case('l1_bayes_few_prior_draws', 'BayesDraws below PanelBayesDraws: 2 prior draws', logn, struct('LaplaceDraws', 4, 'BayesDraws', 2, 'RandomDraws', 16));
    cs{end + 1} = l1Case('l1_blocks_unit_design', 'two blocks, but panelUnit = design: the units of the surrogate are 1', unit2, small);
    cs{end + 1} = l1Case('l1_unequal_blocks', '11 rows in 2 blocks (6 and 5 tasks)', uneq, small);
    cs{end + 1} = l1Case('l1_exclude_known', 'a random coefficient (mean and spread) left out of the criterion and taken as known', known, small);
    cs{end + 1} = l1Case('l1_exclude_nuisance', 'a random coefficient left out of the criterion as a nuisance parameter', nuis, small);
    cs{end + 1} = l1Case('l1_constants_false', 'a uniform and a positive lognormal coefficient; the constant is left out of the criterion', noconst, small);
    cs{end + 1} = l1Case('l1_no_random', 'a panel model in which no coefficient is random', norand, small);
    w = head;
    w.cases = cs;
    writeJson(fullfile(out, 'cases.json'), w, true);
    fprintf('REF l1: %d cases  %6.1f s\n', numel(cs), toc(t0));
end

if isempty(part) || strcmp(part, '_searches')
    % ---- local search: id, specification, options, quick
    t10 = s3Case('task_t10_mnl_plus_panel');
    jobs = {
        'panel_blocks_exact', panel, struct(), false
        'panel_blocks_exact_quick', panel, struct(), true
        'panel_unit_design', s3Case('panel_unit_design'), struct(), false
        'task_t09', s3Case('task_t09_panel_mxl'), struct(), false
        'task_t09_fullcheck', s3Case('task_t09_panel_mxl'), struct('FullCheck', true), false
        'task_t10', t10, struct(), false
        'mnl_plus_panel', s3Case('mnl_plus_panel'), struct(), false
        'task_t18', s3Case('task_t18_lognormal_cost'), struct(), false
        'l1_four_distributions', four, struct(), false
        'l1_unequal_blocks', uneq, struct(), false
        'l1_exclude_known', known, struct(), false
        'l1_exclude_nuisance', nuis, struct(), false
        'l1_constants_false', noconst, struct(), false
        'l1_criterion_a', setfield(panel, 'criterion', 'a'), struct(), false %#ok<SFLD>
        'panel_bayes_lognormal', logn, struct(), false
        'panel_bayes_lognormal_4x16', logn, struct('PanelBayesDraws', 4, 'LaplaceDraws', 16), false
        'panel_bayes_lognormal_screen3', logn, struct('PanelBayesDraws', 4, 'LaplaceDraws', 16, 'ScreenDraws', 3, 'ScreenTop', 8), true
        'l1_bayes_four', bfour, struct('PanelBayesDraws', 4), false
        'l1_bayes_median_a', bmed, struct('PanelBayesDraws', 4, 'LaplaceDraws', 16), false
        'task_t18_mnl', s3Case('task_t18_lognormal_cost'), struct('PanelSurrogate', 'mnl'), false
        'panel_bayes_lognormal_mnl', logn, struct('PanelSurrogate', 'mnl', 'BayesDraws', 32), false
        'panel_blocks_exact_rp', panel, struct('PanelSurrogate', 'rp', 'RandomDraws', 32), false
        'l1_four_distributions_rp', four, struct('PanelSurrogate', 'rp', 'RandomDraws', 32), false};
    recs = {};
    for i = 1:size(jobs, 1)
        recs{end + 1} = l1Search(jobs{i, 1}, jobs{i, 2}, jobs{i, 3}, jobs{i, 4}, 3000 + 10 * i); %#ok<AGROW>
    end
    % ---- rounds of perturbation and re-optimisation: id, specification, options, rounds
    kjobs = {'task_t09', s3Case('task_t09_panel_mxl'), struct(), 24
        'task_t10', t10, struct(), 24
        'task_t18', s3Case('task_t18_lognormal_cost'), struct(), 24
        'panel_bayes_lognormal', logn, struct(), 8};
    krecs = {};
    for i = 1:size(kjobs, 1)
        krecs{end + 1} = l1Kicks(kjobs{i, 1}, kjobs{i, 2}, kjobs{i, 3}, kjobs{i, 4}, 400 + i); %#ok<AGROW>
    end
    % ---- row exchange (level frequencies with room): the function of package M1-S3, with the surrogate
    none = @(s) setfield(s, 'balance', 'none'); %#ok<SFLD>
    xjobs = {'panel_blocks_exact_none', none(panel), struct(), 2
        'task_t18_none', none(s3Case('task_t18_lognormal_cost')), struct(), 2
        'task_t10_none', none(t10), struct(), 2
        'l1_unequal_blocks_none', none(uneq), struct(), 1
        'panel_bayes_lognormal_none', none(logn), struct('PanelBayesDraws', 4), 2
        'l1_four_distributions_none', none(four), struct('CandidateMax', 500), 1
        'l1_bayes_four_screen', none(bfour), struct('CandidateMax', 700), 1};
    xrecs = {};
    for i = 1:size(xjobs, 1)
        t1 = tic;
        rec = s3Exchange(xjobs{i, 1}, xjobs{i, 2}, xjobs{i, 3}, xjobs{i, 4}, '');
        [~, Cs] = l1Setup(xjobs{i, 2}, xjobs{i, 3});
        rec.lap = l1Laps(Cs);
        rec.w = arr(Cs.w);
        rec.criterion = Cs.criterion;
        xrecs{end + 1} = rec; %#ok<AGROW>
        fprintf('REF l1 rowexchange %-28s %6.1f s\n', xjobs{i, 1}, toc(t1));
    end
    w = head;
    w.localsearch = recs;
    w.kicks = krecs;
    w.rowexchange = xrecs;
    writeJson(fullfile(out, 'searches.json'), w, true);
    fprintf('REF l1: %d local searches, %d chains of rounds, %d row exchanges  %6.1f s\n', numel(recs), numel(krecs), numel(xrecs), toc(t0));
end

if isempty(part) || strcmp(part, '_ranking')
    w = head;
    w.records = {l1Ranking('panel_blocks_exact', panel, 12, 6), l1Ranking('task_t18', s3Case('task_t18_lognormal_cost'), 8, 4)};
    writeJson(fullfile(out, 'ranking.json'), w, true);
    fprintf('REF l1: ranking  %6.1f s\n', toc(t0));
end

if isempty(part) || strcmp(part, '_speed')
    w = head;
    w.records = [l1Speed('task_t09', s3Case('task_t09_panel_mxl'), struct()), l1Speed('l1_four_distributions', four, struct()), ...
        l1Speed('panel_bayes_lognormal', logn, struct())];
    writeJson(fullfile(out, 'speed.json'), w, true);
    fprintf('REF l1: speed  %6.1f s\n', toc(t0));
end
end

function [C, Cs, DR, o] = l1Setup(spec, opts)
% The compiled specification as the search sees it, with its draws (dce_design.m, lines 93, 143, 144).
a = nv(opts);
C = dd_compile(spec);
o = dd_options(C.spec, 'Verbose', 0, a{:});
Cs = dd_searchmodel(C, o);
[DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0);
end

function s = l1Lap(L)
s = [];
if isempty(L), return; end
s = struct('units', L.units, 'nOut', L.nOut, 'nIn', L.nIn, 'nOutMax', L.nOutMax);
s.c = arr(L.c);
s.t = arr(L.t);
end

function c = l1Laps(Cs)
c = cell(1, Cs.M);
for m = 1:Cs.M
    c{m} = l1Lap(Cs.model(m).lap);
end
end

function s = l1Draws(Cs, o, method)
% The draws of dd_draws for the search models Cs, and the uniform points behind them (d1Points:
% the points of uniformPoints inside dd_draws for a seed), so that the transformations can be
% repeated number for number.
[DR, Cd] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, method, 0);
s = struct('method', method, 'seed', o.Seed, 'nBayes', o.BayesDraws, 'nRand', o.RandomDraws);
s.models = cell(1, Cs.M);
for m = 1:Cs.M
    Mm = Cs.model(m);
    d = DR(m);
    q = struct('R', d.R);
    q.B = arr(d.B);
    q.Sg = arr(d.Sg);
    q.eta = arr(d.eta);
    q.lap = l1Lap(Cd.model(m).lap);
    nd = nnz(Mm.bdist > 0) + nnz(Mm.sdist(Mm.ridx) > 0);
    nP = 0;
    if nd > 0 && ~strcmp(Mm.stat, 'fixed')
        nP = o.BayesDraws;
        if ~isempty(Mm.lap), nP = min(nP, Mm.lap.nOutMax); end
    end
    q.uPrior = arr(d1Points(nP, nd, o.Seed + 7919 * m, method));
    nC = 0;
    if ~isempty(Mm.lap)
        nC = ceil(Mm.lap.nIn / 2);
    elseif ~strcmp(Mm.type, 'mnl')
        nC = o.RandomDraws;
    end
    q.uCoef = arr(d1Points(nC, Mm.Pr, o.Seed + 104729 * m + 1, method));
    s.models{m} = q;
end
end

function g = l1Groups(y)
g = arrayfun(@(b) find(y == b), unique(y(:))', 'UniformOutput', false);
end

function rec = l1Case(id, about, spec, opts)
% One specification: the surrogates of dd_searchmodel with their draws, and the Laplace
% approximation for three designs (the random design of the case files, two starts of dd_initial).
t0 = tic;
rec = struct('id', id, 'about', about, 'options', opts);
rec.spec = spec;
a = nv(opts);
C = dd_compile(spec);
o = dd_options(C.spec, 'Verbose', 0, a{:});
rec.hash = C.hash;
rec.surrogates = struct();
for sur = {'laplace', 'mnl', 'rp'}
    os = o;
    os.PanelSurrogate = sur{1};
    Cs = dd_searchmodel(C, os);
    q = compiledOut(Cs);
    w = struct();
    w.model = q.model;
    w.lap = l1Laps(Cs);
    w.draws = {l1Draws(Cs, os, 'sobol'), l1Draws(Cs, os, 'halton')};
    rec.surrogates.(sur{1}) = w;
end
% ---- the Laplace approximation with the draws of the search
o.PanelSurrogate = 'laplace';
Cs = dd_searchmodel(C, o);
[DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0);
rec.drawType = o.DrawType;
rec.criterion = Cs.criterion;
S = C.S;
Ds = {s2Random(C)};
tags = {'random'};
for sd = [21 22]
    try
        Ds{end + 1} = dd_initial(Cs, RandStream('mt19937ar', 'Seed', sd)); %#ok<AGROW>
        tags{end + 1} = sprintf('initial%d', sd); %#ok<AGROW>
    catch
    end
end
nD = numel(Ds);
rec.designs = cellfun(@arr, Ds, 'UniformOutput', false);
rec.tags = tags;
T = floor(S / C.B) + ((1:C.B) <= mod(S, C.B));
yE = repelem((1:C.B)', T');
yU = 1 + (mod((1:S)', 5) < 2);
names = {'blocks', 'unequal', 'design'};
ys = {yE, yU, ones(S, 1)};
rec.groupings = struct('name', names, 'y', cellfun(@arr, ys, 'UniformOutput', false));
rec.models = cell(1, C.M);
for m = 1:C.M
    Mm = Cs.model(m);
    if isempty(Mm.lap), continue; end
    d = DR(m);
    q = struct('R', d.R, 'P', Mm.P, 'Pr', Mm.Pr, 'stat', Mm.stat);
    q.B = arr(d.B);
    q.lap = l1Lap(Mm.lap);
    stats = {Mm.stat};
    if Mm.lap.nOut > 1, stats = {'mean', 'median', 'midmean'}; end
    Hall = zeros(Mm.P, Mm.P, nD, d.R);
    q.designs = cell(1, nD);
    for i = 1:nD
        X = dd_X(Mm, Ds{i});
        H = sum(dd_rowinfo(Mm, X, d), 3);
        Hall(:, :, i, :) = H;
        z = struct('tag', tags{i});
        [I, W, K, t, ct] = dd_lapinfo(H, Mm);
        z.I = arr(I);
        z.W = arr(W);
        z.K = arr(K);
        if i == 1
            z.H = arr(H);
            z.t = arr(t);
            z.ct = arr(ct);
        end
        ks = unique([1, 3, min(d.R, o.ScreenDraws), Mm.lap.nOut, 2 * Mm.lap.nOut, d.R - 1, d.R]);
        ks = ks(ks >= 1 & ks <= d.R);
        z.subsets = cell(1, numel(ks));
        for j = 1:numel(ks)
            Hk = H(:, :, :, 1:ks(j));
            [f, fr] = dd_crit(Hk, Mm, Cs.criterion);
            z.subsets{j} = struct('k', ks(j), 'I', arr(dd_lapinfo(Hk, Mm)), 'f', f, 'fr', arr(fr));
        end
        z.crit = {};
        for cr = {'d', 'a'}
            for st = stats
                M2 = Mm;
                M2.stat = st{1};
                [f, fr] = dd_crit(H, M2, cr{1});
                [G, exact] = dd_critgrad(H, M2, cr{1});
                v = struct('criterion', cr{1}, 'stat', st{1}, 'f', f, 'exact', exact);
                v.fr = arr(fr);
                if i <= 2, v.G = arr(G); end            % the third design: values only (the file stays small)
                z.crit{end + 1} = v;
            end
        end
        z.lapdesign = cell(1, numel(ys));
        for j = 1:numel(ys)
            Il = dd_lapdesign(Mm, X, d, l1Groups(ys{j}));
            Mc = Mm;
            Mc.lap = [];
            [f, fr] = dd_crit(Il, Mc, Cs.criterion);
            z.lapdesign{j} = struct('name', names{j}, 'I', arr(Il), 'f', f, 'fr', arr(fr));
        end
        q.designs{i} = z;
    end
    q.batchI = arr(dd_lapinfo(Hall, Mm));
    [f, fr] = dd_crit(Hall, Mm, Cs.criterion);
    q.batchF = arr(f);
    q.batchFr = arr(fr);
    rec.models{m} = q;
end
fprintf('REF l1 case %-28s %6.1f s\n', id, toc(t0));
end

function rec = l1Head(id, spec, opts, C, Cs, DR, o)
rec = struct('id', id, 'options', opts);
rec.spec = spec;
rec.hash = C.hash;
rec.criterion = Cs.criterion;
rec.search = struct('ScreenTop', o.ScreenTop, 'ScreenDraws', o.ScreenDraws, 'FullCheck', logical(o.FullCheck), ...
    'MaxPasses', o.MaxPasses, 'Tol', o.Tol, 'KickSize', o.KickSize);
rec.w = arr(Cs.w);
rec.type = {Cs.model.type};
rec.stat = {Cs.model.stat};
rec.R = arr([DR.R]);
rec.B = cell(1, C.M);
rec.Sg = cell(1, C.M);
rec.eta = cell(1, C.M);
for m = 1:C.M
    rec.B{m} = arr(DR(m).B);
    rec.Sg{m} = arr(DR(m).Sg);
    rec.eta{m} = arr(DR(m).eta);
end
rec.lap = l1Laps(Cs);
end

function rec = l1Search(id, spec, opts, quick, seed0)
% dd_localsearch with the Laplace surrogate from two starts; the second of two runs is timed warm.
[C, Cs, DR, o] = l1Setup(spec, opts);
rec = l1Head(id, spec, opts, C, Cs, DR, o);
rec.quick = quick;
starts = {s2Random(C)};
tags = {'random'};
try
    starts{2} = dd_initial(Cs, RandStream('mt19937ar', 'Seed', 21));
    tags{2} = 'initial';
catch
end
rec.runs = cell(1, numel(starts));
for q = 1:numel(starts)
    seed = seed0 + q;
    sec = zeros(1, 2);
    for rep = 1:2
        rs = RandStream('mt19937ar', 'Seed', seed);
        t0 = tic;
        [D1, obj, st] = dd_localsearch(Cs, starts{q}, DR, o, rs, {}, quick);
        sec(rep) = toc(t0);
    end
    run = struct('start', tags{q}, 'seed', seed, 'f0', s2Objective(Cs, starts{q}, DR), 'objective', obj, ...
        'fresh', s2Objective(Cs, D1, DR), 'passes', st.passes, 'evaluations', st.evaluations, 'moves', st.moves, 'timedOut', st.timedOut);
    run.D0 = arr(starts{q});
    run.D1 = arr(D1);
    run.perms = arr(s2Perms(seed, C.K, st.passes + 4));
    run.seconds = arr(sec);
    run.rowsOK = all(dd_rowok(Cs, D1));
    run.duplicates = nnz(dd_dups(Cs, D1));
    rec.runs{q} = run;
    fprintf('REF l1 localsearch %-30s %-8s %8.3f s %8.3f s  %6d evaluations %5d moves\n', id, tags{q}, sec, st.evaluations, st.moves);
end
end

function rec = l1Kicks(id, spec, opts, n, seedK)
% Rounds of dd_kick and dd_localsearch with the column cache, as in dd_search (the loop of refS2).
[C, Cs, DR, o] = l1Setup(spec, opts);
rec = l1Head(id, spec, opts, C, Cs, DR, o);
Dinit = dd_initial(Cs, RandStream('mt19937ar', 'Seed', 21));
sec = zeros(1, 2);
secKick = zeros(1, 2);
for rep = 1:2
    rk = RandStream('mt19937ar', 'Seed', seedK);
    [D, f, st0] = dd_localsearch(Cs, Dinit, DR, o, RandStream('mt19937ar', 'Seed', 5000), {}, true);
    f0 = f;
    cache = {};
    Dk = zeros(C.S, C.K, n);
    Dend = zeros(C.S, C.K, n);
    fk = zeros(1, n);
    pk = zeros(1, n);
    ek = zeros(1, n);
    mk = zeros(1, n);
    acc = false(1, n);
    for q = 1:n
        t0 = tic;
        Dq = dd_kick(Cs, D, rk, o.KickSize);
        secKick(rep) = secKick(rep) + toc(t0);
        rs = RandStream('mt19937ar', 'Seed', 5000 + q);
        t0 = tic;
        [D2, f2, s2, cache] = dd_localsearch(Cs, Dq, DR, o, rs, cache, true);
        sec(rep) = sec(rep) + toc(t0);
        Dk(:, :, q) = Dq;
        Dend(:, :, q) = D2;
        fk(q) = f2;
        pk(q) = s2.passes;
        ek(q) = s2.evaluations;
        mk(q) = s2.moves;
        if f2 < f * (1 - o.Tol)
            D = D2;
            f = f2;
            acc(q) = true;
        end
    end
end
rec.Dinit = arr(Dinit);
rec.startPerms = arr(s2Perms(5000, C.K, st0.passes + 4));
rec.startObjective = f0;
rec.startPasses = st0.passes;
rec.startEvaluations = st0.evaluations;
rec.startMoves = st0.moves;
rec.rounds = n;
rec.Dk = arr(Dk);
rec.Dend = arr(Dend);
rec.f = arr(fk);
rec.passes = arr(pk);
rec.evaluations = arr(ek);
rec.moves = arr(mk);
rec.accepted = arr(acc);
rec.perms = cell(1, n);
for q = 1:n
    rec.perms{q} = arr(s2Perms(5000 + q, C.K, pk(q) + 4));
end
rec.best = f;
rec.seconds = arr(sec);
rec.kickSeconds = arr(secKick);
fprintf('REF l1 kicks %-28s %8.3f s %8.3f s  %6d evaluations %5d moves\n', id, sec, sum(ek), sum(mk));
end

function rec = l1Ranking(id, spec, nStart, nOpt)
% What the surrogate is for. Designs: nStart starts of dd_initial, and for the first nOpt of them the
% design that dd_localsearch reaches with the surrogate. For each: the criterion of the surrogate as
% the search sees it, the Laplace criterion of dce_design's last stage (dd_lapdesign block by block,
% eight times the coefficient draws, another seed) and the panel D-error that dce_evaluate reports.
t0 = tic;
[C, Cs, DR, o] = l1Setup(spec, struct());
rec = l1Head(id, spec, struct(), C, Cs, DR, o);
oL = o;
oL.LaplaceDraws = 8 * o.LaplaceDraws;
oL.Seed = o.Seed + 7331;
CL = dd_searchmodel(C, oL);
[DRL, CL] = dd_draws(CL, o.BayesDraws, o.RandomDraws, oL.Seed, o.DrawType, 0);
rec.lapL = l1Laps(CL);
rec.BL = arr(DRL(1).B);
rs = RandStream('mt19937ar', 'Seed', 11);
Ds = cell(1, nStart);
kind = repmat({'start'}, 1, nStart);
for i = 1:nStart
    Ds{i} = dd_initial(Cs, rs);
end
for i = 1:nOpt
    Ds{end + 1} = dd_localsearch(Cs, Ds{i}, DR, o, RandStream('mt19937ar', 'Seed', 600 + i), {}, false); %#ok<AGROW>
    kind{end + 1} = 'searched'; %#ok<AGROW>
end
T = floor(C.S / C.B) + ((1:C.B) <= mod(C.S, C.B));
y = repelem((1:C.B)', T');
n = numel(Ds);
rec.y = arr(y);
rec.kind = kind;
rec.designs = cellfun(@arr, Ds, 'UniformOutput', false);
fs = zeros(1, n);
fl = zeros(1, n);
fp = zeros(1, n);
se = nan(1, n);
method = cell(1, n);
secs = zeros(1, n);
Mm = Cs.model(1);
ML = CL.model(1);
for i = 1:n
    X = dd_X(Mm, Ds{i});
    fs(i) = dd_crit(sum(dd_rowinfo(Mm, X, DR(1)), 3), Mm, 'd');
    Il = dd_lapdesign(ML, X, DRL(1), l1Groups(y));
    Mc = ML;
    Mc.lap = [];
    fl(i) = dd_crit(Il, Mc, 'd');
    V = valuesOf(C, Ds{i});
    t1 = tic;
    r = dce_evaluate(spec, V, 'Blocks', y, 'Verbose', 0);
    secs(i) = toc(t1);
    fp(i) = r.models(1).Derror;
    method{i} = r.models(1).method;
    if isstruct(r.models(1).panelIntegration) && isfield(r.models(1).panelIntegration, 'se')
        se(i) = r.models(1).panelIntegration.se;
    end
end
rec.surrogate = arr(fs);
rec.laplaceByBlock = arr(fl);
rec.panel = arr(fp);
rec.panelSE = arr(se);
rec.method = method;
rec.evaluateSeconds = arr(secs);
fprintf('REF l1 ranking %-28s %6.1f s\n', id, toc(t0));
end

function recs = l1Speed(id, spec, opts)
% Seconds per call of dd_lapinfo and of dd_crit with the surrogate for stacks of n designs (the
% design of dd_initial repeated with small changes): the best of five batches.
[C, Cs, DR, o] = l1Setup(spec, opts);
m = find(arrayfun(@(k) ~isempty(Cs.model(k).lap), 1:C.M), 1);
Mm = Cs.model(m);
d = DR(m);
D = dd_initial(Cs, RandStream('mt19937ar', 'Seed', 21));
Is = dd_rowinfo(Mm, dd_X(Mm, D), d);
H = sum(Is, 3);
recs = [];
for n = [1 16 64 max(8, floor(4000 / d.R))]
    Hn = H + 0.01 * Is(:, :, mod(0:n - 1, C.S) + 1, :);
    r = struct('id', id, 'n', n, 'R', d.R, 'P', Mm.P, 'Pr', Mm.Pr, 'nOut', Mm.lap.nOut, 'ScreenDraws', o.ScreenDraws);
    r.lapinfo = l1Time(@() dd_lapinfo(Hn, Mm));
    r.crit = l1Time(@() dd_crit(Hn, Mm, 'd'));
    if n == 1
        r.critgrad = l1Time(@() dd_critgrad(Hn, Mm, 'd'));
        r.D = arr(D);
        r.B = arr(d.B);
        r.lap = l1Lap(Mm.lap);
        r.spec = spec;
        r.options = opts;
    end
    recs = [recs, {r}]; %#ok<AGROW>
    fprintf('REF l1 speed %-24s n = %4d R = %4d  lapinfo %9.1f us  crit %9.1f us\n', id, n, d.R, 1e6 * r.lapinfo, 1e6 * r.crit);
end
end

function s = l1Time(f)
% Seconds per call of f: the best of five batches of about 50 ms.
x = f(); %#ok<NASGU>
t = tic;
x = f(); %#ok<NASGU>
t1 = toc(t);
n = max(1, ceil(0.05 / max(t1, 1e-7)));
s = Inf;
for b = 1:5
    t = tic;
    for i = 1:n
        x = f(); %#ok<NASGU>
    end
    s = min(s, toc(t) / n);
end
end

% =============================================================================
% Work package M1-S4 of the Python port: the multistart search (dd_search) and dce_design.
function refS4(p)
% Reference numbers for search.multistart and design of the Python package, in tests/reference/s4:
%   mrg.json      RandStream('mrg32k3a'), the generator of dd_search: its state for seeds and
%                 substreams, rand, randi, randperm (Python reproduces them, dcedesign/_mrg.py)
%   starts.json   the designs of dd_initial on the substreams of the starts, and rounds of
%                 dd_kick on the substreams of the first stage
%   design.json   dce_design at small effort for the specifications with a multinomial logit
%                 and fixed priors, three seeds each: design, search record, notes, advice
%   search.json   dd_search called as dce_design calls it: every distinct design, the log of
%                 every start, the schedule
%   options.json  dce_design with single options of the search (schedules, methods, a
%                 starting design, ...)
%   bayes.json    Bayesian priors and several models (Halton draws, which Python reproduces,
%                 and Sobol draws)
%   errors.json   errors of dce_design
%   schedule.json the whole numbers of the schedules (rounds per stage, batches, reference searches)
% Runs when 'Only' is empty or matches 's4:<part>' for one of the parts mrg, starts, design,
% search, options, bayes, errors, schedule: dce_dev_reference('Only', '^s4', 'Out', folder) writes
% all of them, 'Only', 's4:mrg' one (besides errors.json and INDEX.json of the main function).
parts = {'mrg', 'starts', 'design', 'search', 'options', 'bayes', 'errors', 'schedule'};
on = cellfun(@(q) isempty(p.Only) || ~isempty(regexp(['s4:' q], p.Only, 'once')), parts);
if ~any(on)
    return
end
want = cell2struct(num2cell(on(:)), parts(:), 1);
here = fileparts(mfilename('fullpath'));
out = fullfile(p.Out, 's4');
if ~isfolder(out), mkdir(out); end
head = struct('toolbox', dd_version(), 'matlab', version, 'threads', maxNumCompThreads);
% efficient designs for a multinomial logit with fixed priors (one model)
fixedIds = {'balance_none_maxprob', 'base2', 'base3', 'bayes_stat_fixed', 'coding_mix', 'constants_false', 'constraint_operators', ...
    'criterion_a', 'decimal_levels', 'dominance_list_sq', 'dominance_off', 'dominance_text_on', 'dominance_zero_prior', ...
    'example_pilot', 'exclude_known', 'exclude_nuisance', 'frequency_rules', 'inline_priors', 'labelled_dominance_list', ...
    'labels_notes_search', 'scenario', 'single_level', 'three_factors', 'units', 'water_main_fixed', ...
    'task_t01_basic_sq', 'task_t02_dummy_base', 'task_t03_prior_scale', 'task_t04_wtp_priors', 'task_t06_constraints', ...
    'task_t07_sq_own_level', 'task_t08_labelled', 'task_t12_evaluate_old', 'task_t13_sample_size', 'task_t14_scenario_interaction', ...
    'task_t15_effects_coding', 'task_t19_maxprob', 'task_t20_choose_rows', 'task_t21_no_priors', 'task_t23_large', ...
    'task_t24_constant_out', 'task_t25_wrong_sign', 'task_t26_unidentified'};

% ---- the generator of the search
if want.mrg
    t0 = tic;
    g = head;
    m1 = 4294967087;
    m2 = 4294944443;
    seeds = [0 1 2 3 7 100 5438 7332 12345 65536 2147483647 2147483648 3000000000 m2 - 2, m2 - 1, m2, m2 + 1, m1 - 2, m1 - 1, m1, m1 + 1, 2^32 - 3, 2^32 - 2, 2^32 - 1];
    g.seeds = cell(1, numel(seeds));
    for i = 1:numel(seeds)
        g.seeds{i} = s4State(seeds(i), 1, 6);
    end
    g.substreams = {};
    for seed = [1 5 2026]
        for sub = [1 2 3 4 12 13 1000001 1000004 2000002 3000001 4000001 4000003 5000000]
            g.substreams{end + 1} = s4State(seed, sub, 4);
        end
    end
    try
        rs = RandStream('mrg32k3a', 'Seed', 2^32); %#ok<NASGU>
        g.seedTooLarge = 'accepted';
    catch err
        g.seedTooLarge = errOut(err);
    end
    g.calls = {};
    where = [1 2; 3 1000002; 77 4000001];
    for w = 1:size(where, 1)
        mk = @() s4Stream(where(w, 1), where(w, 2));
        q = struct('seed', where(w, 1), 'substream', where(w, 2));
        rs = mk(); q.rand = arr(rand(rs, 1, 40));
        rs = mk(); q.rand32 = arr(rand(rs, 3, 2));
        q.randi = {};
        for n = [1 2 3 5 7 24 1000 4000 2^20]
            rs = mk(); v = randi(rs, n, 1, 12);
            q.randi{end + 1} = struct('n', n, 'values', arr(v), 'next', rand(rs));
        end
        rs = mk(); v = [randi(rs, 1), randi(rs, 1), randi(rs, 5), randi(rs, 5)];
        q.randiScalars = struct('n', arr([1 1 5 5]), 'values', arr(v), 'next', rand(rs));
        rs = mk(); v = randi(rs, 4, 6, 1);
        q.randiColumn = struct('n', 4, 'values', arr(v), 'next', rand(rs));
        q.randperm = {};
        for n = [1 2 3 5 6 8 9 12 15 24 60 200]
            rs = mk(); v = randperm(rs, n);
            q.randperm{end + 1} = struct('n', n, 'values', arr(v), 'next', rand(rs));
        end
        q.randperm2 = {};
        for n = [2 3 4 5 6 7 8 9 10 12 18 24 36 60]
            rs = mk(); v = [randperm(rs, n, 2); randperm(rs, n, 2); randperm(rs, n, 2)];
            q.randperm2{end + 1} = struct('n', n, 'values', arr(v), 'next', rand(rs));
        end
        rs = mk();          % the calls of dd_kick
        v = zeros(40, 3);
        for i = 1:40
            v(i, 1) = randi(rs, 6);
            v(i, 2:3) = randperm(rs, 24, 2);
        end
        q.kicks = struct('K', 6, 'S', 24, 'values', arr(v), 'next', rand(rs));
        g.calls{end + 1} = q;
    end
    writeJson(fullfile(out, 'mrg.json'), g, true);
    fprintf('REF s4 mrg: %d seeds, %d substreams  %6.1f s\n', numel(g.seeds), numel(g.substreams), toc(t0));
end

% ---- starts and perturbations on the substreams of dd_search
if want.starts
    t0 = tic;
    g = head;
    ids = [fixedIds, {'water_main_bayes', 'two_models', 'task_t05_bayes_from_se', 'task_t09_panel_mxl', 'task_t22_infeasible'}];
    g.cases = cell(1, numel(ids));
    for i = 1:numel(ids)
        C = dd_compile(s2Spec(here, ids{i}));
        q = struct('id', ids{i}, 'hash', C.hash, 'hashW', arr(C.hashW));
        q.starts = {};
        seeds = [1 2];
        nr = 3;
        if strcmp(ids{i}, 'task_t22_infeasible'), seeds = 1; nr = 2; end
        if strcmp(ids{i}, 'task_t14_scenario_interaction'), nr = 2; end
        for seed = seeds
            for r = 1:nr
                rs = s4Stream(seed, r);
                w = struct('seed', seed, 'substream', r);
                try
                    D = dd_initial(C, rs);
                    w.D = arr(D);
                catch err
                    if ~strncmp(err.identifier, 'dce:', 4), rethrow(err); end
                    w.error = errOut(err);
                    D = [];
                end
                w.next = rand(rs);
                if r == 1 && ~isempty(D)
                    % rounds of dd_kick alone, each from the design of the round before
                    for kickSize = [2 1 5]
                        rs = s4Stream(seed, 1e6 + kickSize);
                        Dk = D;
                        steps = cell(1, 8);
                        for j = 1:8
                            Dk = dd_kick(C, Dk, rs, kickSize);
                            steps{j} = arr(Dk);
                        end
                        w.(sprintf('kick%d', kickSize)) = struct('substream', 1e6 + kickSize, 'D', {steps}, 'next', rand(rs));
                    end
                end
                q.starts{end + 1} = w;
            end
        end
        g.cases{i} = q;
    end
    writeJson(fullfile(out, 'starts.json'), g, true);
    fprintf('REF s4 starts: %d cases  %6.1f s\n', numel(ids), toc(t0));
end

% ---- dce_design at small effort
if want.design
    t0 = tic;
    g = head;
    g.runs = {};
    for i = 1:numel(fixedIds)
        spec = s2Spec(here, fixedIds{i});
        for seed = [1 2 3]
            g.runs{end + 1} = s4Design(fixedIds{i}, spec, struct('Seed', seed, 'Restarts', 3, 'Kicks', 12), false);
        end
        fprintf('REF s4 design %-32s %6.1f s\n', fixedIds{i}, toc(t0));
    end
    writeJson(fullfile(out, 'design.json'), g, true);
    fprintf('REF s4 design: %d runs  %6.1f s\n', numel(g.runs), toc(t0));
end

% ---- dd_search as dce_design calls it
if want.search
    t0 = tic;
    g = head;
    g.runs = {};
    for i = 1:numel(fixedIds)
        spec = s2Spec(here, fixedIds{i});
        g.runs{end + 1} = s4Search(fixedIds{i}, spec, struct('Seed', 1, 'Restarts', 3, 'Kicks', 12), false);
        g.runs{end + 1} = s4Search(fixedIds{i}, spec, struct('Seed', 4, 'Restarts', 2, 'Kicks', 0), false);
    end
    writeJson(fullfile(out, 'search.json'), g, true);
    fprintf('REF s4 search: %d runs  %6.1f s\n', numel(g.runs), toc(t0));
end

% ---- single options
if want.options
    t0 = tic;
    g = head;
    g.runs = {};
    t01 = s2Spec(here, 'task_t01_basic_sq');
    fr = s2Spec(here, 'frequency_rules');
    b3 = s2Spec(here, 'base3');
    tf = s2Spec(here, 'three_factors');
    bn = s2Spec(here, 'balance_none_maxprob');
    co = s2Spec(here, 'constraint_operators');
    named = struct('task_t01_basic_sq', t01, 'frequency_rules', fr, 'base3', b3, 'three_factors', tf, 'balance_none_maxprob', bn, ...
        'constraint_operators', co);
    add = @(id, opts) s4Design(id, named.(id), opts, false);
    % schedules
    for id = {'task_t01_basic_sq', 'frequency_rules', 'base3', 'three_factors'}
        for seed = [1 2]
            g.runs{end + 1} = add(id{1}, struct('Seed', seed, 'Schedule', 'adaptive', 'Restarts', 5, 'Kicks', 24));
        end
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Schedule', 'adaptive', 'Restarts', 4, 'Kicks', 12, 'Extend', 0));
        g.runs{end + 1} = add(id{1}, struct('Seed', 4, 'Schedule', 'adaptive', 'Restarts', 6, 'Kicks', 36, 'Extend', 3));
        g.runs{end + 1} = add(id{1}, struct('Seed', 5, 'Schedule', 'adaptive', 'Restarts', 2, 'Kicks', 3));
        g.runs{end + 1} = add(id{1}, struct('Seed', 6, 'Schedule', 'adaptive', 'Restarts', 3, 'Kicks', 0));
        for kicks = [0 1 2 3 6 10 50]
            g.runs{end + 1} = add(id{1}, struct('Seed', 7, 'Restarts', 5, 'Kicks', kicks));
        end
    end
    % methods
    for id = {'frequency_rules', 'balance_none_maxprob', 'three_factors', 'constraint_operators', 'base3'}
        for method = {'swap', 'rowexchange', 'both', 'auto'}
            g.runs{end + 1} = add(id{1}, struct('Seed', 2, 'Method', method{1}, 'Restarts', 3, 'Kicks', 8));
        end
    end
    g.runs{end + 1} = add('frequency_rules', struct('Seed', 1, 'CandidateMax', 50, 'Restarts', 3, 'Kicks', 8));
    g.runs{end + 1} = add('three_factors', struct('Seed', 1, 'CandidateMax', 60, 'Method', 'rowexchange', 'Restarts', 2, 'Kicks', 6));
    % exhaustive search of tiny problems
    tiny = struct();
    tiny.alternatives = {'a', 'b'};
    tiny.attributes = struct('q', [0 1 2], 'p', [1 2 3]);
    tiny.model = struct('type', 'mnl', 'utility', struct('a', 'b_q*q + b_p*p', 'b', 'b_q*q + b_p*p'), 'priors', struct('b_q', 0.4, 'b_p', -0.5));
    tiny.rows = 4;
    g.runs{end + 1} = s4Design('tiny_strict', tiny, struct('Method', 'exhaustive'), true);
    s = tiny; s.rows = 6; s.reject = {'a.q == 2 & b.p == 3'}; s.blocks = 2;
    g.runs{end + 1} = s4Design('tiny_constraints_6', s, struct('Method', 'exhaustive'), true);
    g.runs{end + 1} = s4Design('tiny_constraints_6_search', s, struct('Restarts', 4, 'Kicks', 12), true);
    s = tiny; s.rows = 3; s.balance = 'none';
    g.runs{end + 1} = s4Design('tiny_none', s, struct('Method', 'exhaustive'), true);
    g.runs{end + 1} = s4Design('tiny_none_search', s, struct('Restarts', 4, 'Kicks', 12), true);
    g.runs{end + 1} = s4Design('err_exhaustive_large', b3, struct('Method', 'exhaustive'), true);
    % other options of the search
    for id = {'task_t01_basic_sq', 'frequency_rules'}
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 12, 'KickSize', 1));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 12, 'KickSize', 5));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 1, 'Kicks', 8));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 7, 'Kicks', 4));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 4, 'Kicks', 8, 'Candidates', 1));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 6, 'Kicks', 8, 'Candidates', 6));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 8, 'MaxPasses', 1));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 8, 'MaxPasses', 2));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 8, 'Tol', 1e-3));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 8, 'Block', false));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 8, 'Parallel', false));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 8, 'BlockRestarts', 3));
        g.runs{end + 1} = add(id{1}, struct('Seed', 4294967295, 'Restarts', 2, 'Kicks', 4));
        g.runs{end + 1} = add(id{1}, struct('Seed', 0, 'Restarts', 2, 'Kicks', 4));
        g.runs{end + 1} = add(id{1}, struct('Seed', 3, 'Restarts', 3, 'Kicks', 40, 'MaxTime', 0.001));
    end
    % a starting design: a valid one (the design of another seed), one that repeats a task, one with too few rows
    for id = {'task_t01_basic_sq', 'frequency_rules'}
        r0 = dce_design(named.(id{1}), 'Verbose', 0, 'Seed', 11, 'Restarts', 2, 'Kicks', 4);
        V = r0.design{:, 3:end};
        q = s4Design(id{1}, named.(id{1}), struct('Seed', 1, 'Restarts', 2, 'Kicks', 6, 'Start', V), false);
        q.options.Start = arr(V);
        g.runs{end + 1} = q;
        q = s4Design(id{1}, named.(id{1}), struct('Seed', 1, 'Restarts', 1, 'Kicks', 0, 'Start', V), false);
        q.options.Start = arr(V);
        g.runs{end + 1} = q;
        Vb = V;
        Vb(2, :) = Vb(1, :);
        q = s4Design(id{1}, named.(id{1}), struct('Seed', 1, 'Restarts', 2, 'Kicks', 4, 'Start', Vb), false);
        q.options.Start = arr(Vb);
        g.runs{end + 1} = q;
        Vs = V(1:end - 1, :);
        q = s4Design(id{1}, named.(id{1}), struct('Seed', 1, 'Restarts', 2, 'Kicks', 4, 'Start', Vs), false);
        q.options.Start = arr(Vs);
        g.runs{end + 1} = q;
        % the start in the specification
        s = named.(id{1});
        s.start = V;
        g.runs{end + 1} = s4Design([id{1} '_spec_start'], s, struct('Seed', 1, 'Restarts', 2, 'Kicks', 4), true);
    end
    writeJson(fullfile(out, 'options.json'), g, true);
    fprintf('REF s4 options: %d runs  %6.1f s\n', numel(g.runs), toc(t0));
end

% ---- Bayesian priors and several models
if want.bayes
    t0 = tic;
    g = head;
    g.runs = {};
    for id = {'water_main_bayes', 'bayes_median_uniform', 'task_t05_bayes_from_se', 'two_models'}
        spec = s2Spec(here, id{1});
        for seed = [1 2]
            g.runs{end + 1} = s4Design(id{1}, spec, struct('Seed', seed, 'Restarts', 2, 'Kicks', 6, 'BayesDraws', 32, 'EvalBayesDraws', 256, 'DrawType', 'halton'), false);
        end
        g.runs{end + 1} = s4Design(id{1}, spec, struct('Seed', 1, 'Restarts', 2, 'Kicks', 6, 'BayesDraws', 32, 'EvalBayesDraws', 256), false);
    end
    spec = s2Spec(here, 'two_models');
    g.runs{end + 1} = s4Design('two_models', spec, struct('Seed', 1, 'Restarts', 4, 'Kicks', 12, 'Normalize', false), false);
    g.runs{end + 1} = s4Design('two_models', spec, struct('Seed', 2, 'Restarts', 4, 'Kicks', 12), false);
    g.runs{end + 1} = s4Design('two_models', spec, struct('Seed', 3, 'Restarts', 1, 'Kicks', 4), false);
    s = spec; s.weights = [0; 1];
    g.runs{end + 1} = s4Design('two_models_w01', s, struct('Seed', 1, 'Restarts', 3, 'Kicks', 8), true);
    s = spec; s = rmfield(s, 'blocks'); s.rows = 3; s.balance = 'none'; s.reject = {'a.cost > 20', 'b.cost < 30'};
    g.runs{end + 1} = s4Design('two_models_small_exhaustive', s, struct('Method', 'exhaustive'), true);
    s = s2Spec(here, 'frequency_rules');
    s.models = [s.model, s.model];
    s.models(1).name = 'first';
    s.models(2).name = 'second';
    s.models(2).priors.b_cost = 2 * s.model.priors.b_cost;
    s = rmfield(s, 'model');
    g.runs{end + 1} = s4Design('frequency_rules_two_models', s, struct('Seed', 1, 'Restarts', 3, 'Kicks', 8), true);
    % wide priors: a few draws dominate the mean D-error, and the design is searched again on a larger sample
    s = s2Spec(here, 'water_main_bayes');
    g.runs{end + 1} = s4Design('water_main_bayes', s, struct('Seed', 3, 'Restarts', 2, 'Kicks', 6, 'BayesDraws', 8, 'EvalBayesDraws', 128, 'DrawType', 'halton'), false);
    for wide = [3 6]
        s = s2Spec(here, 'water_main_bayes');
        s.model.priors.asc_sq = sprintf('N(0.2, %g)', 0.25 * wide);
        s.model.priors.b_q = {sprintf('N(0.35, %g)', 0.15 * wide), sprintf('N(0.60, %g)', 0.15 * wide)};
        s.model.priors.b_cost = sprintf('N(-0.012, %g)', 0.004 * wide);
        g.runs{end + 1} = s4Design(sprintf('water_main_bayes_wide%d', wide), s, ...
            struct('Seed', 1, 'Restarts', 2, 'Kicks', 6, 'BayesDraws', 16, 'EvalBayesDraws', 128, 'DrawType', 'halton'), true);
    end
    writeJson(fullfile(out, 'bayes.json'), g, true);
    fprintf('REF s4 bayes: %d runs  %6.1f s\n', numel(g.runs), toc(t0));
end

% ---- errors of dce_design
if want.errors
    t0 = tic;
    g = head;
    g.runs = {};
    b3 = s2Spec(here, 'base3');
    g.runs{end + 1} = s4Design('task_t22_infeasible', s2Spec(here, 'task_t22_infeasible'), struct(), false);
    g.runs{end + 1} = s4Design('task_t22_infeasible', s2Spec(here, 'task_t22_infeasible'), struct('Seed', 5, 'Restarts', 2), false);
    s = b3; s.type = 'bogus';
    g.runs{end + 1} = s4Design('type_unknown', s, struct(), true);
    s = b3; s.type = 'Efficient';
    g.runs{end + 1} = s4Design('type_efficient', s, struct('Restarts', 1, 'Kicks', 0), true);
    g.runs{end + 1} = s4Design('base3', b3, struct('Start', 'no_such_file_s4.csv'), false);
    g.runs{end + 1} = s4Design('base3', b3, struct('Restarts', 0), false);
    g.runs{end + 1} = s4Design('base3', b3, struct('Nonsense', 1), false);
    a2 = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'a2', 'specs.json')));
    a2 = aslist(a2);
    for i = 1:numel(a2)
        if isfield(a2{i}, 'id') && any(strcmp(a2{i}.id, {'t26_as_requested', 'sq_constant_dummy', 'scenario_main'}))
            g.runs{end + 1} = s4Design(['a2_' a2{i}.id], a2{i}.spec, struct('Restarts', 1, 'Kicks', 0), true);
        end
    end
    % no start can be built: level counts that force a repeated task (the message of dd_initial)
    s1 = jsondecode(fileread(fullfile(here, 'tests', 'reference', 's1', 'specs.json')));
    s1 = aslist(s1.specs);
    for i = 1:numel(s1)
        if strcmp(s1{i}.id, 'initial_frequency')
            s = s1{i}.spec;
        end
    end
    g.runs{end + 1} = s4Design('no_start', s, struct('Restarts', 3, 'Kicks', 2), true);
    writeJson(fullfile(out, 'errors.json'), g, true);
    fprintf('REF s4 errors: %d runs  %6.1f s\n', numel(g.runs), toc(t0));
end

% ---- the whole numbers of the schedules, as dd_search and dce_design compute them
if want.schedule
    g = head;
    k = [0:60, 61:7:200, 239, 240, 241, 250, 479, 480, 481, 500, 959, 960, 961, 1000, 4000];
    g.Kicks = arr(k);
    st = zeros(numel(k), 3);
    for i = 1:numel(k)
        st(i, :) = diff(round(k(i) * [0 0.25 0.5 1]));          % dd_search.m, line 99
    end
    g.stage = arr(st);
    g.idleMax = arr(max(15, st / 2));                            % line 111
    g.batch = arr(max(4, ceil(k / 12)));                         % line 138
    g.referenceKicks = arr(ceil(k / 6));                         % dce_design.m, line 208
    g.heavyKicks = arr(ceil(k / 3));                             % line 293
    r = 1:60;
    g.Restarts = arr(r);
    g.referenceStarts = arr(max(2, ceil(r / 3)));                % line 220
    g.surrogateStarts = arr(max(1, ceil(r / 4)));                % line 239
    g.firstStarts = arr(min(r, max(4, ceil(r / 3))));            % dd_search.m, line 57
    writeJson(fullfile(out, 'schedule.json'), g, true);
    fprintf('REF s4 schedule: %d values of Kicks\n', numel(k));
end
end

function rs = s4Stream(seed, sub)
% The stream of dd_search for one start, chain or final look (dd_search.m, lines 109, 159, 201, 223).
rs = RandStream('mrg32k3a', 'Seed', seed);
rs.Substream = sub;
end

function q = s4State(seed, sub, n)
rs = s4Stream(seed, sub);
s0 = rs.State;
u = rand(rs, 1, n);
s1 = rs.State;
q = struct('seed', seed, 'substream', sub, 'state', arr(double(s0(1:6))'), 'rand', arr(u), 'stateAfter', arr(double(s1(1:6))'));
end

function rec = s4Design(id, spec, opts, keepSpec)
% One call of dce_design: the design with its search record, notes and advice, or the error.
rec = struct('id', id, 'options', opts);
if keepSpec
    rec.spec = spec;
end
a = nv(opts);
t = tic;
try
    r = dce_design(spec, 'Verbose', 0, a{:});
    rec.seconds = toc(t);
    rec.result = s4Result(r);
catch err
    if ~strncmp(err.identifier, 'dce:', 4), rethrow(err); end
    rec.seconds = toc(t);
    rec.error = errOut(err);
end
end

function s = s4Result(r)
s = struct('specHash', r.specHash, 'seed', r.seed, 'rows', r.rows, 'objective', r.objective);
s.values = arr(r.design{:, 3:end});
s.levels = arr(r.levels);
s.blocks = arr(r.blocks);
s.criterion = arr([r.models.criterion]);
s.Derror = arr([r.models.Derror]);
s.DerrorFixed = arr([r.models.DerrorFixed]);
s.stat = {r.models.stat};
s.notes = reshape(r.notes, 1, []);
s.advice = adviceOut(r.advice);
s.blocking = r.blocking;
if isstruct(r.blocking)
    for f = {'blockSizes', 'informationShare', 'leaveOneBlockOut'}
        s.blocking.(f{1}) = arr(r.blocking.(f{1}));
    end
    s.blocking.extremeColumns = reshape(r.blocking.extremeColumns, 1, []);
end
sr = r.search;
if isstruct(sr)
    for f = {'startObjectives', 'startKicks', 'reference', 'evaluationReference', 'surrogateScale'}
        if isfield(sr, f{1}), sr.(f{1}) = arr(sr.(f{1})); end
    end
    if isfield(sr, 'candidates')
        T = sr.candidates;
        sr.candidates = struct('Candidate', arr(T.Candidate), 'Method', {reshape(T.Method, 1, [])}, ...
            'SearchObjective', arr(T.SearchObjective), 'Score', arr(T.Score), 'Criterion', arr(T.Criterion), 'Chosen', arr(T.Chosen));
    end
    if isfield(sr, 'options')
        sr.optionNames = reshape(fieldnames(sr.options), 1, []);
    end
    sr.fieldNames = reshape(fieldnames(r.search), 1, []);
end
s.search = sr;
s.fieldNames = reshape(fieldnames(r), 1, []);
end

function [C, Cs, DR, o, pool, method, methodReason] = s4Setup(spec, opts)
% What dce_design does before it calls dd_search (dce_design.m, lines 92 to 190), for a
% specification without a starting design.
a = nv(opts);
C = dd_compile(spec);
o = dd_options(C.spec, 'Verbose', 0, a{:});
Cs = dd_searchmodel(C, o);
[DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0);
act = find(C.w > 0)';
costly = any([DR(act).R] > 1) || any(strcmp({Cs.model(act).type}, 'rp')) || max([Cs.model(act).Pt]) >= 25 || C.S * C.K >= 600;
if isempty(o.Restarts)
    if costly, o.Restarts = 4; else, o.Restarts = 12; end
end
if isempty(o.Kicks)
    noLap = act(arrayfun(@(m) isempty(Cs.model(m).lap), act));
    if any([DR(noLap).R] > 1) || any(strcmp({Cs.model(act).type}, 'rp'))
        o.Kicks = 24;
    elseif numel(noLap) < numel(act)
        o.Kicks = 60;
    else
        o.Kicks = 240;
    end
end
freedom = any(cellfun(@(a, b) any(b > a), C.lo, C.hi));
method = o.Method;
methodReason = 'as requested';
if strcmp(method, 'auto')
    if freedom, method = 'both'; else, method = 'swap'; end
    methodReason = 'auto';
elseif ~freedom && ~strcmp(method, 'swap') && ~strcmp(method, 'exhaustive')
    method = 'swap';
    methodReason = 'fixed frequencies';
end
o.method = method;
pool = [];
if ~strcmp(method, 'swap')
    pool = dd_candidates(Cs, DR, o);
end
end

function rec = s4Search(id, spec, opts, keepSpec)
% dd_search as dce_design calls it for the main search: the distinct designs, best first, the
% log of every start that was built, the schedule.
rec = struct('id', id, 'options', opts);
if keepSpec
    rec.spec = spec;
end
[C, Cs, DR, o, pool, method] = s4Setup(spec, opts);
rec.hash = C.hash;
rec.method = method;
rec.Restarts = o.Restarts;
rec.Kicks = o.Kicks;
rec.candidatePool = 0;
if ~isempty(pool)
    rec.candidatePool = size(pool.D, 1);
end
t = tic;
[cand, log, nLeftOut, info] = dd_search(Cs, DR, o, [], [], pool);
rec.seconds = toc(t);
rec.f = arr([cand.f]);
rec.D = cellfun(@arr, {cand.D}, 'UniformOutput', false);
rec.log = struct();
for f = {'passes', 'evaluations', 'moves', 'rowMoves', 'kicks', 'objective', 'timedOut', 'seconds'}
    rec.log.(f{1}) = arr([log.(f{1})]);
end
rec.nLeftOut = nLeftOut;
rec.info = info;
end

% =============================================================================
% Work package M1-O2 of the Python port: the command line (python/tests/test_o2_*.py)
function refO2(cases, p)
%REFO2 Runs of dce_cli for the Python port of the command line.
%   <Out>/o2/cli.json   one record per run: the arguments (file names with the tokens <in>,
%                       <out> and <root>), the input files as text, everything dce_cli printed,
%                       the DCE_RESULT line, the error, the names of the files in the output
%                       folder and the text of the csv, json and report files.
%   Every run has a folder of its own under tempdir: <work>/in for its input files and
%   <work>/out as the output folder. In everything that is recorded, that folder is written
%   <work> and the folder of the toolbox <root>, so that the file holds no path of this
%   computer. Alone: dce_dev_reference('Only', '^o2$', 'Out', folder) (about two minutes;
%   nothing else is searched).
here = fileparts(mfilename('fullpath'));
folder = fullfile(p.Out, 'o2');
if ~isfolder(folder), mkdir(folder); end
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
runs = o2Runs(cases, here);
recs = cell(1, numel(runs));
store = struct();
failed = 0;
for i = 1:numel(runs)
    r = runs{i};
    t0 = tic;
    try
        [recs{i}, csv] = o2Run(tmp, here, r, store);
        store.(r.id) = csv;
        state = 'ok';
        if ~isempty(recs{i}.error), state = recs{i}.error.identifier; end
        fprintf('REF o2 %-26s %-28s %6.1f s\n', r.id, state, toc(t0));
    catch err
        failed = failed + 1;
        recs{i} = struct('id', r.id, 'dumpFailed', err.message);
        fprintf('REF o2 %-26s FAILED  %s: %s\n', r.id, err.identifier, err.message);
    end
end
out = struct('toolbox', dd_version(), 'matlab', version);
out.written = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
out.runs = recs;
writeJson(fullfile(folder, 'cli.json'), out, true);
fprintf('REF o2: %d runs, %d failed\n', numel(recs), failed);
end

function runs = o2Runs(cases, here)
% The runs. Each: id, about, spec, folder, args and options (o2Add).
ids = cellfun(@(c) c.id, cases, 'UniformOutput', false);
sp = @(id) cases{find(strcmp(ids, id), 1)}.spec;
pilotFile = '<root>/examples/pilot.json';
pilot = jsondecode(fileread(fullfile(here, 'examples', 'pilot.json')));
G = {'Restarts', 2, 'Kicks', 6};
R = {};
% ---- generate ---------------------------------------------------------------------------
R = o2Add(R, 'gen_pilot', 'the example, seed from its search block', pilotFile, '<out>', G);
R = o2Add(R, 'gen_pilot_seed7', 'another seed', pilotFile, '<out>', [G {'Seed', 7}]);
R = o2Add(R, 'gen_base2', 'no blocks', sp('base2'), '<out>', [G {'Seed', 3}]);
R = o2Add(R, 'gen_water', '24 rows in 3 blocks, status quo', sp('water_main_fixed'), '<out>', G);
R = o2Add(R, 'gen_coding_mix', 'dummy and effects coding', sp('coding_mix'), '<out>', G);
R = o2Add(R, 'gen_units', 'units of the attributes', sp('units'), '<out>', [G {'Seed', 2}]);
R = o2Add(R, 'gen_dominance_list_sq', 'dominance list with the status quo', sp('dominance_list_sq'), '<out>', G);
R = o2Add(R, 'gen_constraint_operators', 'reject and require expressions', sp('constraint_operators'), '<out>', G);
R = o2Add(R, 'gen_exclude_known', 'a coefficient taken as known', sp('exclude_known'), '<out>', G);
R = o2Add(R, 'gen_criterion_a', 'A-error', sp('criterion_a'), '<out>', G);
R = o2Add(R, 'gen_two_models', 'two models with weights', sp('two_models'), '<out>', G);
R = o2Add(R, 'gen_labels_notes_search', 'labels, notes outside ASCII, a search block in the specification', sp('labels_notes_search'), '<out>', {});
R = o2Add(R, 'gen_bayes_halton', 'Bayesian priors on Halton draws', sp('bayes_halton'), '<out>', ...
    [G {'DrawType', 'halton', 'BayesDraws', 32, 'EvalBayesDraws', 256}]);
R = o2Add(R, 'gen_bayes_sobol', 'Bayesian priors on Sobol draws', sp('water_main_bayes'), '<out>', ...
    {'Restarts', 1, 'Kicks', 2, 'BayesDraws', 32, 'EvalBayesDraws', 256});
R = o2Add(R, 'gen_full_factorial', 'spec.type full', sp('full_factorial'), '<out>', {});
R = o2Add(R, 'gen_orthogonal', 'spec.type orthogonal', sp('orthogonal'), '<out>', {});
R = o2Add(R, 'gen_task_t01_default', 'a task specification at the default effort', sp('task_t01_basic_sq'), '<out>', {});
R = o2Add(R, 'gen_name', 'option Name', pilotFile, '<out>', [G {'Name', 'wave2'}]);
R = o2Add(R, 'gen_overwrite', 'option Overwrite with files that exist', pilotFile, '<out>', [G {'Overwrite', true}], ...
    'pre', {{'pilot_design.csv', 'old'}, {'pilot.json', 'old'}, {'other.txt', 'stays'}});
R = o2Add(R, 'gen_check_false', 'Check false is a normal run', pilotFile, '<out>', [{'Check', false} G]);
R = o2Add(R, 'gen_names_any_case', 'option names in any case; a name given twice: the later value counts', pilotFile, '<out>', ...
    {'restarts', 2, 'KICKS', 6, 'Seed', 5, 'seed', 7, 'name', 'first', 'NAME', 'second'});
R = o2Add(R, 'gen_empty_folder', 'an empty output folder is the current folder', pilotFile, '', G, 'cd', true);
R = o2Add(R, 'gen_verbose1', 'Verbose 1 prints the report', pilotFile, '<out>', [G {'Verbose', 1}]);
R = o2Add(R, 'gen_verbose2', 'Verbose 2 prints the progress of the search', pilotFile, '<out>', [G {'Verbose', 2}]);
R = o2Add(R, 'gen_verbose2_two_models', 'Verbose 2 with reference searches', sp('two_models'), '<out>', [G {'Verbose', 2}]);
tk = jsondecode(fileread(fullfile(here, 'tests', 'ai_tasks', 'tasks.json')));
tk = aslist(tk);
ng = '';
for i = 1:numel(tk)
    if strncmp(tk{i}.id, 't11', 3), ng = tk{i}.ngene; end
end
R = o2Add(R, 'gen_ngs', 'an Ngene script as the specification', '<in>/wave3.ngs', '<out>', G, 'inputs', {{'wave3.ngs', ng}});
sNon = pilot;
sNon.name = [char([379 243 322 119]) ' ' char([322 261 107 97])];
sNon.notes = {['Priors: ' char([378 114 243 100 322 111]) ' 2025.']};
R = o2Add(R, 'gen_nonascii', 'name and notes outside ASCII', sNon, '<out>', G);
R = o2Add(R, 'gen_start', 'option Start with a file', pilotFile, '<out>', [G {'Start', '<in>/old_design.csv'}], 'designFrom', 'gen_pilot_seed7');
R = o2Add(R, 'gen_panel', 'a panel mixed logit', sp('panel_blocks_exact'), '<out>', ...
    {'Restarts', 1, 'Kicks', 1, 'EvalRandomDraws', 64, 'EvalPanelRespondents', 100, 'PanelIntegration', 'prior'});
% ---- evaluate ---------------------------------------------------------------------------
E = {'Evaluate', '<in>/old_design.csv'};
R = o2Add(R, 'eval_pilot', 'a design with a Block column', pilotFile, '<out>', E, 'designFrom', 'gen_pilot');
R = o2Add(R, 'eval_pilot_other_priors', 'the task of comparing an old design under new priors', sp('task_t12_evaluate_old'), '<out>', E, 'designFrom', 'gen_pilot');
R = o2Add(R, 'eval_base2', 'a design without blocks', sp('base2'), '<out>', E, 'designFrom', 'gen_base2');
R = o2Add(R, 'eval_blocks_option', 'option Blocks', sp('base2'), '<out>', [E {'Blocks', [1 1 1 1 2 2 2 2 3 3 3 3]}], 'designFrom', 'gen_base2');
R = o2Add(R, 'eval_duplicate', 'a repeated task', sp('base2'), '<out>', E, 'designFrom', 'gen_base2', 'edit', 'duplicate');
R = o2Add(R, 'eval_two_models', 'two models', sp('two_models'), '<out>', E, 'designFrom', 'gen_two_models');
R = o2Add(R, 'eval_bayes_halton', 'Bayesian priors on Halton draws', sp('bayes_halton'), '<out>', ...
    [E {'DrawType', 'halton', 'EvalBayesDraws', 64}], 'designFrom', 'gen_bayes_halton');
R = o2Add(R, 'eval_panel', 'a panel mixed logit', sp('panel_blocks_exact'), '<out>', ...
    [E {'EvalRandomDraws', 64, 'EvalPanelRespondents', 100, 'PanelIntegration', 'prior'}], 'designFrom', 'gen_panel');
R = o2Add(R, 'eval_panel_importance', 'a panel mixed logit with simulated sequences and importance sampling', sp('panel_blocks_exact'), '<out>', ...
    [E {'EvalRandomDraws', 64, 'EvalPanelRespondents', 200, 'EvalPanelDraws', 32, 'PanelExactMax', 100}], 'designFrom', 'gen_panel');
R = o2Add(R, 'eval_verbose1', 'Verbose 1 prints the report', pilotFile, '<out>', [E {'Verbose', 1}], 'designFrom', 'gen_pilot');
% ---- simulate ---------------------------------------------------------------------------
R = o2Add(R, 'sim_pilot', 'Simulate without Cost', pilotFile, '<out>', [G {'Simulate', true, 'Respondents', 300, 'Replications', 40}]);
R = o2Add(R, 'sim_pilot_cost', 'Simulate with Cost', pilotFile, '<out>', [G {'Simulate', true, 'Cost', 'b_cost', 'Respondents', 300, 'Replications', 40}]);
R = o2Add(R, 'sim_default', 'Simulate with its defaults', sp('base2'), '<out>', [G {'Seed', 3, 'Simulate', true}]);
R = o2Add(R, 'sim_eval_cost', 'Evaluate and Simulate', pilotFile, '<out>', [E {'simulate', 1, 'cost', 'b_cost', 'replications', 30}], 'designFrom', 'gen_pilot');
R = o2Add(R, 'sim_false', 'Simulate false', pilotFile, '<out>', [G {'Simulate', false}]);
% ---- check ------------------------------------------------------------------------------
K = {'Check', true};
R = o2Add(R, 'check_pilot', 'check mode', pilotFile, '', K);
R = o2Add(R, 'check_folder_ignored', 'check mode with a folder: nothing is written', pilotFile, '<out>', K);
R = o2Add(R, 'check_two_models', 'two models', sp('two_models'), '', K);
R = o2Add(R, 'check_coding_mix', 'dummy and effects coding', sp('coding_mix'), '', K);
R = o2Add(R, 'check_bayes', 'Bayesian priors', sp('water_main_bayes'), '', K);
R = o2Add(R, 'check_panel', 'panel mixed logit with a lognormal coefficient', sp('panel_bayes_lognormal'), '', K);
R = o2Add(R, 'check_full_factorial', 'full factorial without rows', sp('full_factorial'), '', K);
s = pilot;
s.model.priors.b_cost = 0.05;
R = o2Add(R, 'check_warning', 'a positive cost coefficient', s, '', K);
R = o2Add(R, 'gen_warning', 'a positive cost coefficient: the design is made, with a warning', s, '<out>', G);
R = o2Add(R, 'check_nonascii', 'a name outside ASCII', sNon, '', K);
% ---- failures ---------------------------------------------------------------------------
R = o2Add(R, 'fail_pairs', 'a name without a value', pilotFile, '<out>', {'Restarts'});
R = o2Add(R, 'fail_unknown_option', 'a misspelt option', pilotFile, '<out>', {'Restart', 2});
R = o2Add(R, 'fail_bad_value', 'a value that an option cannot take', pilotFile, '<out>', {'Restarts', 0});
R = o2Add(R, 'fail_seed', 'a negative seed', pilotFile, '<out>', {'Seed', -1});
R = o2Add(R, 'fail_bad_method', 'a method that does not exist', pilotFile, '<out>', {'Method', 'genetic'});
R = o2Add(R, 'fail_overwrite_text', 'Overwrite that is not true or false', pilotFile, '<out>', {'Overwrite', 'maybe'});
R = o2Add(R, 'fail_overwrite_typed', 'Overwrite as the text false', pilotFile, '<out>', {'Overwrite', 'false'}, 'typed', true);
R = o2Add(R, 'fail_evaluate_empty', 'Evaluate without a file name', pilotFile, '<out>', {'Evaluate', ''});
R = o2Add(R, 'fail_check_value', 'Check that is not true or false', pilotFile, '', {'Check', 'yes'});
R = o2Add(R, 'fail_simulate_value', 'Simulate that is not true or false', pilotFile, '<out>', {'Simulate', 'yes'});
R = o2Add(R, 'fail_sim_without', 'an option of the simulation without Simulate', pilotFile, '<out>', {'Respondents', 100});
R = o2Add(R, 'fail_check_with_cost', 'Check with Cost: the message about Simulate comes first', pilotFile, '', {'Check', true, 'Cost', 'b_cost'});
R = o2Add(R, 'fail_check_not_alone', 'Check with another option', pilotFile, '', {'Check', true, 'Restarts', 2});
R = o2Add(R, 'fail_check_with_name', 'Check with Name', pilotFile, '', {'Check', true, 'Name', 'x'});
R = o2Add(R, 'fail_missing_spec', 'no such specification file', '<in>/missing.json', '<out>', G);
R = o2Add(R, 'fail_spec_type', 'a specification file of an unknown type', '<in>/spec.txt', '<out>', G, 'inputs', {{'spec.txt', '{}'}});
R = o2Add(R, 'fail_bad_json', 'a file that is no JSON', '<in>/bad.json', '<out>', G, 'inputs', {{'bad.json', '{"alternatives": ['}});
R = o2Add(R, 'fail_json_list', 'a JSON file that holds a list', '<in>/list.json', '<out>', G, 'inputs', {{'list.json', '[1, 2, 3]'}});
R = o2Add(R, 'fail_spec_rows', 'an invalid specification', '<in>/bad.json', '<out>', G, 'inputs', {{'bad.json', '{"alternatives": ["a", "b"], "rows": 1}'}});
R = o2Add(R, 'fail_spec_rows_check', 'an invalid specification in check mode', '<in>/bad.json', '', K, 'inputs', {{'bad.json', '{"alternatives": ["a", "b"], "rows": 1}'}});
R = o2Add(R, 'fail_missing_design', 'no such design file', pilotFile, '<out>', {'Evaluate', '<in>/none.csv'});
R = o2Add(R, 'fail_missing_start', 'no such starting design', pilotFile, '<out>', [G {'Start', '<in>/none.csv'}]);
R = o2Add(R, 'fail_design_columns', 'a design file with an unknown column', sp('base2'), '<out>', E, 'designFrom', 'gen_base2', 'edit', 'column');
R = o2Add(R, 'fail_design_levels', 'a design file with a value that is no level', sp('base2'), '<out>', E, 'designFrom', 'gen_base2', 'edit', 'level');
R = o2Add(R, 'fail_start_rows', 'a starting design with too few rows', sp('base2'), '<out>', [G {'Start', '<in>/old_design.csv'}], 'designFrom', 'gen_base2', 'edit', 'rows');
R = o2Add(R, 'fail_exists', 'an output file exists: found before the search', pilotFile, '<out>', G, 'pre', {{'pilot.json', 'old'}});
R = o2Add(R, 'fail_exists_name', 'an output file with the given Name exists', pilotFile, '<out>', [G {'Name', 'wave2'}], 'pre', {{'wave2.xlsx', 'old'}});
R = o2Add(R, 'fail_exists_evaluate', 'an output file exists, Evaluate', pilotFile, '<out>', E, 'designFrom', 'gen_pilot', 'pre', {{'pilot_report.txt', 'old'}});
R = o2Add(R, 'fail_infeasible', 'constraints that no design meets', sp('task_t22_infeasible'), '<out>', G);
R = o2Add(R, 'fail_full_rows', 'a full factorial with more rows than feasible tasks', sp('full_fraction'), '<out>', {});
s = sp('task_t26_unidentified');       % with a constant of the status quo, which alone has the base level of quality
s.model.utility.sq = ['asc_sq + ' s.model.utility.sq];
s.model.priors.asc_sq = 0.2;
R = o2Add(R, 'fail_not_identified', 'coefficients that no design can tell apart', s, '<out>', G);
R = o2Add(R, 'fail_exists_mat', 'only the .mat file exists (Python writes none and goes on)', pilotFile, '<out>', G, 'pre', {{'pilot.mat', 'old'}});
R = o2Add(R, 'fail_truth', 'an option of dce_simulate that dce_cli does not pass on', pilotFile, '<out>', [G {'Simulate', true, 'Truth', '<root>/examples/pilot.json'}]);
R = o2Add(R, 'fail_sim_cost', 'Cost that is no cost coefficient: nothing is written', pilotFile, '<out>', [G {'Simulate', true, 'Cost', 'asc_sq'}]);
R = o2Add(R, 'fail_sim_respondents', 'Respondents that cannot be used', pilotFile, '<out>', [G {'Simulate', true, 'Respondents', 0}]);
runs = R;
end

function R = o2Add(R, id, about, spec, folder, args, varargin)
% One run. spec: a file name with tokens, or a struct (written to <in>/<id>.json). Options:
% 'inputs' {{name, text}, ...} files of <in>; 'pre' {{name, text}, ...} files that exist in
% <out> before the run; 'designFrom' id of an earlier run whose design csv becomes
% <in>/old_design.csv, 'edit' what is changed in it; 'typed' true: the values cannot be
% written as words of a command line; 'cd' true: run with <work> as the current folder.
r = struct('id', id, 'about', about, 'folder', folder, 'typed', false, 'cd', false, 'designFrom', '', 'edit', '');
r.spec = spec;
r.args = args;
r.inputs = {};
r.pre = {};
for i = 1:2:numel(varargin)
    r.(varargin{i}) = varargin{i + 1};
end
if isstruct(spec)
    r.inputs{end + 1} = {[id '.json'], jsonencode(spec)};
    r.spec = ['<in>/' id '.json'];
end
R{end + 1} = r;
end

function [rec, csv] = o2Run(tmp, here, r, store)
% Run dce_cli once in a folder of its own and record what it printed and wrote.
w = fullfile(tmp, r.id);
inDir = fullfile(w, 'in');
outDir = fullfile(w, 'out');
mkdir(inDir);
inputs = r.inputs;
if ~isempty(r.designFrom)
    inputs{end + 1} = {'old_design.csv', o2Edit(store.(r.designFrom), r.edit)};
end
for i = 1:numel(inputs)
    o2Write(fullfile(inDir, inputs{i}{1}), inputs{i}{2});
end
if ~isempty(r.pre)
    mkdir(outDir);
    for i = 1:numel(r.pre)
        o2Write(fullfile(outDir, r.pre{i}{1}), r.pre{i}{2});
    end
end
sub = @(v) strrep(strrep(strrep(v, '<in>/', [inDir filesep]), '<out>', outDir), '<root>/', [here filesep]);
args = r.args;
for i = 1:numel(args)
    if ischar(args{i}), args{i} = strrep(sub(args{i}), '/', filesep); end
end
specArg = strrep(sub(r.spec), '/', filesep);
old = pwd;
back = onCleanup(@() cd(old));
if r.cd, cd(w); end
t0 = tic;
[printed, e] = o2Call(specArg, sub(r.folder), args{:});
seconds = toc(t0);
cd(old);
rec = struct('id', r.id, 'about', r.about, 'spec', r.spec, 'folder', r.folder);
rec.args = reshape(r.args, 1, []);
rec.typed = r.typed;
rec.cd = r.cd;
rec.inputs = cellfun(@(q) struct('name', q{1}, 'text', q{2}), inputs, 'UniformOutput', false);
rec.pre = cellfun(@(q) struct('name', q{1}, 'text', q{2}), r.pre, 'UniformOutput', false);
tok = @(txt) o2Tokens(txt, w, here);
rec.work = '<work>';
rec.root = '<root>';
rec.seconds = seconds;
rec.printed = tok(regexprep(printed, '<a href="[^"]*"[^>]*>|</a>', ''));     % a warning of MATLAB comes with links to its files
lines = regexp(printed, '\r?\n', 'split');
k = find(strncmp(lines, 'DCE_RESULT ', 11), 1, 'last');
rec.line = '';
if ~isempty(k), rec.line = tok(lines{k}(12:end)); end
rec.error = [];
if ~isempty(e), rec.error = struct('identifier', e.identifier, 'message', tok(e.message)); end
rec.files = {};
rec.texts = {};
csv = '';
if isfolder(outDir)
    d = dir(outDir);
    d = d(~[d.isdir]);
    rec.files = sort({d.name});
    for i = 1:numel(rec.files)
        nm = rec.files{i};
        [~, ~, ext] = fileparts(nm);
        if any(strcmp(ext, {'.csv', '.json', '.txt'}))
            rec.texts{end + 1} = struct('name', nm, 'text', tok(o2Read(fullfile(outDir, nm))));
            if numel(nm) > 11 && strcmp(nm(end - 10:end), '_design.csv')
                csv = rec.texts{end}.text;
            end
        end
    end
end
d = dir(w);
d = d(~[d.isdir]);
rec.stray = sort({d.name});         % files written beside the two folders (a run without an output folder)
end

function txt = o2Tokens(txt, w, here)
% The folder of a run as <work> and the folder of the toolbox as <root>, also where the text
% is JSON (separators doubled).
esc = @(q) strrep(q, '\', '\\');
txt = strrep(strrep(txt, esc(w), '<work>'), w, '<work>');
txt = strrep(strrep(txt, esc(here), '<root>'), here, '<root>');
end

function [printed, e] = o2Call(varargin)
% dce_cli ends a failed run by throwing the error again (matlab -batch then exits with a
% non-zero status): caught here, so that the dump goes on.
e = [];
printed = evalc('try, dce_cli(varargin{:}); catch e, end');
end

function txt = o2Edit(txt, how)
% A design file changed on purpose.
if isempty(how), return; end
lines = regexp(strtrim(txt), '\r?\n', 'split');
switch how
    case 'duplicate'        % the second task repeats the first
        a = strsplit(lines{2}, ',');
        b = strsplit(lines{3}, ',');
        lines{3} = strjoin([b(1:2) a(3:end)], ',');
    case 'column'           % a column that the specification does not have
        h = strsplit(lines{1}, ',');
        h{3} = 'alt1.speed';
        lines{1} = strjoin(h, ',');
    case 'level'            % a value that is no level
        a = strsplit(lines{2}, ',');
        a{3} = '999';
        lines{2} = strjoin(a, ',');
    case 'rows'             % too few rows for a starting design
        lines = lines(1:end - 2);
end
txt = [strjoin(lines, newline) newline];
end

function o2Write(file, txt)
fid = fopen(file, 'w');
if fid < 0
    error('dce:dev:write', 'Cannot write %s.', file);
end
fwrite(fid, unicode2native(txt, 'UTF-8'), 'uint8');
fclose(fid);
end

function txt = o2Read(file)
fid = fopen(file, 'r');
bytes = fread(fid, Inf, '*uint8')';
fclose(fid);
txt = native2unicode(bytes, 'UTF-8');
end

% =============================================================================
% Work package M3-L2 of the Python port: the panel stages of dce_design (the Laplace stage,
% the panel stage) and dd_panelpolish.
function refL2(p)
% Reference numbers for panelpolish.py and the panel stages of design.py, in tests/reference/l2:
%   stages.json   dce_design for panel specifications at small effort, with the states between
%                 its stages: the designs of the surrogate search, every blocking, the candidates
%                 with their criteria on the validation sample, the Laplace stage (draws, Laplace
%                 criteria, the factor to the units of the panel criterion, the exchanges within
%                 blocks of every candidate, the scores), the chosen design, the panel stage (its
%                 draws where asked for, the exchanges, the validation, whether it was kept), the
%                 final design, and the result of dce_design itself (notes, search record).
%                 The stages are a copy of dce_design.m, lines 143 to 431 (l2Run); every run
%                 checks that the copy ends where dce_design does.
%   more.json      further runs in the format of stages.json (added later, so that they can be
%                 written without the others): a Bayesian multinomial logit next to the panel
%                 model, whose best design is optimised again on more prior draws
%   polish.json   dd_panelpolish called directly from a blocked start of dd_initial: a time limit
%                 that has passed, a Bayesian multinomial logit next to the panel model, a start
%                 that is not identified; with the seconds of the call
% Runs with draws that Python reproduces (DrawType 'halton', PanelIntegration 'prior') can be
% followed from the seed; the others are followed from the states and draws written here.
% Runs when 'Only' is empty or matches 'l2:<part>' for the parts stages, polish and more:
% dce_dev_reference('Only', '^l2', 'Search', false, 'Out', folder) writes all three.
parts = {'stages', 'polish', 'more'};
on = cellfun(@(q) isempty(p.Only) || ~isempty(regexp(['l2:' q], p.Only, 'once')), parts);
if ~any(on)
    return
end
here = fileparts(mfilename('fullpath'));
out = fullfile(p.Out, 'l2');
if ~isfolder(out), mkdir(out); end
head = struct('toolbox', dd_version(), 'matlab', version, 'threads', maxNumCompThreads);
small = struct('Restarts', 2, 'Kicks', 4, 'Seed', 1);
hp = small;                         % draws that Python makes itself, number for number
hp.DrawType = 'halton';
hp.PanelIntegration = 'prior';

if on(1)
    t0 = tic;
    g = head;
    blocks3 = s2Spec(here, 'panel_blocks_exact');
    blocks3.blocks = 3;
    free = s2Spec(here, 'panel_blocks_exact');
    free.balance = 'none';
    unit2 = s2Spec(here, 'panel_unit_design');
    unit2.blocks = 2;
    % id, specification (a case, or a struct), what the run is for, options, write the draws of the panel stage
    jobs = {
        'blocks_default', 'panel_blocks_exact', 'the defaults (Sobol draws, importance sampling): Laplace stage with exchanges within blocks', small, false
        'blocks_default_seed2', 'panel_blocks_exact', 'the same, another seed', l2With(small, 'Seed', 2), false
        't09_default', 'task_t09_panel_mxl', 'the defaults: 24 rows in 4 blocks, three candidates', small, false
        't18_default', 'task_t18_lognormal_cost', 'the defaults: a lognormal coefficient, 16 rows in 4 blocks', small, false
        'two_models_default', 'mnl_plus_panel', 'the defaults: a multinomial logit next to the panel model, normalised score', small, false
        'bayes_default', 'panel_bayes_lognormal', 'the defaults: Bayesian mean and spread, four prior draws', l2With(small, 'PanelBayesDraws', 4), false
        'blocks_halton', 'panel_blocks_exact', 'Halton draws, prior integration: Laplace stage with exchanges within blocks (its two starts end at the same objective)', hp, false
        'blocks_halton_seed3', 'panel_blocks_exact', 'the same, another seed', l2With(hp, 'Seed', 3), false
        'blocks_halton_seed5', 'panel_blocks_exact', 'the same, another seed and more effort', l2With(hp, 'Seed', 5, 'Restarts', 3, 'Kicks', 8), false
        't09_halton', 'task_t09_panel_mxl', '24 rows in 4 blocks', hp, false
        't18_halton', 'task_t18_lognormal_cost', 'a lognormal coefficient', hp, false
        't10_halton', 'task_t10_mnl_plus_panel', 'two models, 24 rows in 4 blocks', hp, false
        'unit_design_halton', 'panel_unit_design', 'a respondent answers every row: the candidates are only compared', hp, false
        'two_models_halton', 'mnl_plus_panel', 'two models, normalised score', hp, false
        'two_models_raw_halton', 'mnl_plus_panel', 'two models, raw weights: the surrogate of the panel model is rescaled', l2With(hp, 'Normalize', false), false
        'bayes_halton', 'panel_bayes_lognormal', 'Bayesian mean and spread, three prior draws', l2With(hp, 'PanelBayesDraws', 3), false
        'one_candidate_halton', 'panel_blocks_exact', 'one candidate', l2With(hp, 'Candidates', 1, 'Seed', 3), false
        'no_blocking_halton', 'panel_blocks_exact', 'Block false: no blocks are assigned, so a respondent answers every row', l2With(hp, 'Block', false, 'PanelExactMax', 100, 'EvalPanelRespondents', 300, 'Seed', 3), false
        'both_stages_halton', 'panel_blocks_exact', 'Laplace stage and panel stage (PanelPolish 2)', l2With(hp, 'PanelPolish', 2, 'Seed', 3), false
        'mnl_surrogate_halton', 'panel_blocks_exact', 'surrogate mnl: panel stage with three passes by default', l2With(hp, 'PanelSurrogate', 'mnl'), false
        'mnl_surrogate_halton_seed4', 'panel_blocks_exact', 'the same, another seed', l2With(hp, 'PanelSurrogate', 'mnl', 'Seed', 4), false
        'rp_surrogate_halton', 'panel_blocks_exact', 'surrogate rp, one pass of the panel stage', l2With(hp, 'PanelSurrogate', 'rp', 'PanelPolish', 1), false
        'mnl_no_polish_halton', 'panel_blocks_exact', 'surrogate mnl without the panel stage', l2With(hp, 'PanelSurrogate', 'mnl', 'PanelPolish', 0), false
        'simulated_halton', 'panel_simulated', 'simulated sequences: moves are confirmed on other respondents', ...
            l2With(hp, 'PanelSurrogate', 'mnl', 'PanelExactMax', 100, 'PanelRespondents', 60, 'EvalPanelRespondents', 400), false
        'simulated_laplace_halton', 'panel_simulated', 'the same after a Laplace stage', ...
            l2With(hp, 'PanelPolish', 2, 'PanelExactMax', 100, 'PanelRespondents', 60, 'EvalPanelRespondents', 400, 'Seed', 3), false
        'simulated_few_halton', 'panel_simulated', 'few simulated respondents in the panel stage, many in the validation', ...
            l2With(hp, 'PanelPolish', 2, 'PanelExactMax', 100, 'PanelRespondents', 30, 'EvalPanelRespondents', 2000, 'Seed', 3), false
        'simulated_few_halton_seed5', 'panel_simulated', 'the same, another seed', ...
            l2With(hp, 'PanelPolish', 2, 'PanelExactMax', 100, 'PanelRespondents', 30, 'EvalPanelRespondents', 2000, 'Seed', 5), false
        'both_methods_halton', free, 'balance none and surrogate mnl: the search is also run with exchanges within columns only', l2With(hp, 'PanelSurrogate', 'mnl'), false
        'unit_design_blocks_halton', unit2, 'a respondent answers every row of two blocks; exchanges stay within blocks', l2With(hp, 'PanelSurrogate', 'mnl', 'PanelPolish', 2), false
        'two_models_mnl_halton', 'mnl_plus_panel', 'two models, surrogate mnl, panel stage', l2With(hp, 'PanelSurrogate', 'mnl', 'PanelPolish', 2), false
        'importance_panel_stage', blocks3, 'panel stage with importance sampling (three blocks of four tasks); the draws are written', l2With(small, 'PanelSurrogate', 'mnl', 'PanelRespondents', 50), true
        'importance_simulated', 'panel_simulated', 'panel stage with importance sampling on simulated sequences, with confirmation; the draws are written', ...
            l2With(small, 'PanelSurrogate', 'mnl', 'PanelExactMax', 100, 'PanelRespondents', 40, 'EvalPanelRespondents', 200), true
        'sobol_prior_panel_stage', 'panel_blocks_exact', 'panel stage with Sobol draws and prior integration; the draws are written', ...
            l2With(small, 'PanelSurrogate', 'mnl', 'PanelIntegration', 'prior', 'RandomDraws', 64, 'PanelRespondents', 50), true
        };
    g.runs = cell(1, size(jobs, 1));
    for i = 1:size(jobs, 1)
        spec = jobs{i, 2};
        if ischar(spec)
            spec = s2Spec(here, spec);
        end
        g.runs{i} = l2Run(jobs{i, 1}, jobs{i, 3}, spec, jobs{i, 4}, jobs{i, 5});
        fprintf('REF l2 stages %-28s %6.1f s  candidates %d, Laplace moves %s, panel stage %s\n', jobs{i, 1}, g.runs{i}.seconds, ...
            numel(g.runs{i}.search.D), mat2str(g.runs{i}.laplaceMoves), g.runs{i}.panelText);
    end
    writeJson(fullfile(out, 'stages.json'), g, true);
    fprintf('REF l2 stages: %d runs  %6.1f s\n', numel(g.runs), toc(t0));
end

if on(2)
    t0 = tic;
    g = head;
    bm = s2Spec(here, 'mnl_plus_panel');
    if iscell(bm.models)            % jsondecode: a cell array, because the two models have different fields
        bm.models{1}.priors.b_q = 'N(0.4, 0.1)';
        bm.models{1}.priors.b_cost = 'U(-0.04, -0.01)';
    else
        bm.models(1).priors.b_q = 'N(0.4, 0.1)';
        bm.models(1).priors.b_cost = 'U(-0.04, -0.01)';
    end
    bm.weights = [2 1];
    jobs = {
        'time_limit_laplace', 'panel_blocks_exact', 'Laplace approximation, the time limit has passed: the stage stops after the first column', hp, 'laplace', [1 1], 0
        'time_limit_panel', 'panel_blocks_exact', 'panel criterion, the time limit has passed', l2With(hp, 'PanelPolish', 2), 'panel', [1 1], 0
        'bayes_mnl_laplace', bm, 'a Bayesian multinomial logit next to the panel model, Laplace approximation, weights 2 and 1', ...
            l2With(hp, 'BayesDraws', 16), 'laplace', [0.4 0.7], Inf
        'bayes_mnl_panel', bm, 'the same on the panel criterion, two passes', l2With(hp, 'BayesDraws', 16, 'PanelPolish', 2), 'panel', [0.4 0.7], Inf
        't09_laplace', 'task_t09_panel_mxl', 'Laplace approximation from a random start: many exchanges', hp, 'laplace', [1 1], Inf
        't18_panel', 'task_t18_lognormal_cost', 'panel criterion from a random start, lognormal coefficient, one pass', l2With(hp, 'PanelPolish', 1), 'panel', [1 1], Inf
        'unit_design_laplace', 'panel_unit_design', 'one block, a respondent answers every row, Laplace approximation, at most two passes', l2With(hp, 'MaxPasses', 2), 'laplace', [1 1], Inf
        };
    g.runs = cell(1, size(jobs, 1));
    for i = 1:size(jobs, 1)
        spec = jobs{i, 2};
        if ischar(spec)
            spec = s2Spec(here, spec);
        end
        g.runs{i} = l2Direct(jobs{i, 1}, jobs{i, 3}, spec, jobs{i, 4}, jobs{i, 5}, jobs{i, 6}, jobs{i, 7});
        fprintf('REF l2 polish %-28s %6.1f s  %d moves, %d passes, %d evaluations\n', jobs{i, 1}, g.runs{i}.seconds, ...
            g.runs{i}.st.moves, g.runs{i}.st.passes, g.runs{i}.st.evaluations);
    end
    % a start in which the panel model is not identified: the stage returns it unchanged
    spec = s2Spec(here, 'panel_blocks_exact');
    C = dd_compile(spec);
    o = dd_options(C.spec, 'Verbose', 0, 'PanelPolish', 2, 'DrawType', 'halton', 'PanelIntegration', 'prior');
    D = ones(C.S, C.K);
    y = repelem((1:C.B)', C.S / C.B);
    [Dp, st] = dd_panelpolish(C, D, y, o, 1);
    q = struct('id', 'not_identified', 'about', 'every task the same: the criterion is not finite at the start', 'spec', spec);
    q.options = struct('PanelPolish', 2, 'DrawType', 'halton', 'PanelIntegration', 'prior');
    q.D = arr(D);
    q.y = arr(y);
    q.st = l2Polish(st, Dp);
    g.notIdentified = q;
    writeJson(fullfile(out, 'polish.json'), g, true);
    fprintf('REF l2 polish: %d runs  %6.1f s\n', numel(g.runs), toc(t0));
end

if on(3)
    t0 = tic;
    g = head;
    bm = l2BayesLogit(s2Spec(here, 'mnl_plus_panel'));
    bt = l2BayesLogit(s2Spec(here, 'task_t10_mnl_plus_panel'));
    jobs = {
        'bayes_logit_halton', bm, 'a Bayesian multinomial logit next to the panel model: the best design is optimised again on more prior draws', ...
            l2With(hp, 'BayesDraws', 16), false
        'bayes_logit_halton_seed2', bm, 'the same, another seed and more prior draws in the search', l2With(hp, 'BayesDraws', 32, 'Seed', 2), false
        'bayes_logit_wide_halton', l2BayesLogit(s2Spec(here, 'mnl_plus_panel'), struct('b_q', 'N(0.4, 1.5)', 'b_cost', 'U(-0.2, -0.0005)')), ...
            'wide priors: the second optimisation changes the design, which becomes a candidate of its own', l2With(hp, 'BayesDraws', 16), false
        'bayes_logit_heavy_halton', l2BayesLogit(s2Spec(here, 'mnl_plus_panel'), struct('b_q', 'N(0.4, 2)', 'b_acc', 'N(0.3, 2)', 'b_cost', 'N(-0.025, 0.1)', 'asc_sq', 'N(0.25, 3)')), ...
            'very wide priors: a few draws dominate the criterion, and the second optimisation is a search on four times as many draws', l2With(hp, 'BayesDraws', 16), false
        'bayes_logit_t10_halton', bt, 'the same for 24 rows in 4 blocks', l2With(hp, 'BayesDraws', 16), false
        'bayes_logit_mnl_surrogate_halton', bm, 'the same with the surrogate mnl and a panel stage', l2With(hp, 'BayesDraws', 16, 'PanelSurrogate', 'mnl', 'PanelPolish', 2), false
        };
    g.runs = cell(1, size(jobs, 1));
    for i = 1:size(jobs, 1)
        g.runs{i} = l2Run(jobs{i, 1}, jobs{i, 3}, jobs{i, 2}, jobs{i, 4}, jobs{i, 5});
        fprintf('REF l2 more   %-32s %6.1f s  candidates %d (%s), Laplace moves %s, panel stage %s\n', jobs{i, 1}, g.runs{i}.seconds, ...
            numel(g.runs{i}.search.D), strjoin(g.runs{i}.search.method, '; '), mat2str(g.runs{i}.laplaceMoves), g.runs{i}.panelText);
    end
    writeJson(fullfile(out, 'more.json'), g, true);
    fprintf('REF l2 more: %d runs  %6.1f s\n', numel(g.runs), toc(t0));
end
end

function spec = l2BayesLogit(spec, priors)
% Bayesian priors for the multinomial logit (the first model) of a specification with two models:
% those given, or a normal prior for its first coefficient and a uniform one for its third.
one = spec.models;
if iscell(one), one = one{1}; else, one = one(1); end
names = fieldnames(one.priors);
if nargin < 2
    priors = struct();
    priors.(names{1}) = sprintf('N(%g, 0.1)', one.priors.(names{1}));
    priors.(names{3}) = sprintf('U(%g, %g)', one.priors.(names{3}) * 1.3, one.priors.(names{3}) * 0.4);
end
given = fieldnames(priors);
for i = 1:numel(given)
    one.priors.(given{i}) = priors.(given{i});
end
if iscell(spec.models)
    spec.models{1} = one;
else
    spec.models = {one, spec.models(2)};
end
end

function s = l2With(s, varargin)
for i = 1:2:numel(varargin)
    s.(varargin{i}) = varargin{i + 1};
end
end

function rec = l2Run(id, about, spec, opts, writeDraws)
% dce_design for a specification with a panel model, stage by stage: a copy of dce_design.m,
% lines 143 to 431, without the branches that these runs do not reach (a starting design, the
% exhaustive method), with the states between the stages written.
% dce_design itself is run as well; the copy must end with its design and its search record.
t0 = tic;
rec = struct('id', id, 'about', about, 'options', opts);
rec.spec = spec;
args = nv(opts);
C = dd_compile(spec);
o = dd_options(C.spec, 'Verbose', 0, args{:});
rec.hash = C.hash;
D0 = [];
Cs = dd_searchmodel(C, o);
[DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0);
act = find(C.w > 0)';
costly = any([DR(act).R] > 1) || any(strcmp({Cs.model(act).type}, 'rp')) || max([Cs.model(act).Pt]) >= 25 || C.S * C.K >= 600;
if isempty(o.Restarts)
    if costly, o.Restarts = 4; else, o.Restarts = 12; end
end
if isempty(o.PanelPolish)
    if strcmp(o.PanelSurrogate, 'laplace'), o.PanelPolish = 0; else, o.PanelPolish = 3; end
end
if isempty(o.Kicks)
    noLap = act(arrayfun(@(m) isempty(Cs.model(m).lap), act));
    if any([DR(noLap).R] > 1) || any(strcmp({Cs.model(act).type}, 'rp'))
        o.Kicks = 24;
    elseif numel(noLap) < numel(act)
        o.Kicks = 60;
    else
        o.Kicks = 240;
    end
end
freedom = any(cellfun(@(lo, hi) any(hi > lo), C.lo, C.hi));
method = o.Method;
if strcmp(method, 'auto')
    if freedom, method = 'both'; else, method = 'swap'; end
elseif ~freedom && ~strcmp(method, 'swap')
    method = 'swap';
end
o.method = method;
pool = [];
if ~strcmp(method, 'swap')
    pool = dd_candidates(Cs, DR, o);
end
normalize = o.Normalize;
if isempty(normalize)
    normalize = numel(act) > 1;
end
normalize = normalize && numel(act) > 1;
ref = ones(C.M, 1);
kappa = ones(C.M, 1);
panelIdx = act(strcmp({C.model(act).type}, 'rppanel'));
bayes = act(arrayfun(@(m) strcmp(Cs.model(m).type, 'mnl') && isempty(Cs.model(m).lap) && DR(m).R > 1, act));
if isempty(panelIdx) || strcmp(method, 'exhaustive')
    error('dce:dev:l2', 'refL2 copies dce_design for panel models, without the exhaustive method (%s).', id);
end
rec.effort = struct('Restarts', o.Restarts, 'Kicks', o.Kicks, 'PanelPolish', o.PanelPolish, 'method', method);
rec.panelIdx = arr(panelIdx);
oV = o;
oV.Seed = o.Seed + 7331;
oV.EvalPanelRespondents = min(o.EvalPanelRespondents, 2000);
scale = ones(1, C.M);
oRef = o;
oRef.Kicks = ceil(o.Kicks / 6);
oRef.Checkpoint = '';
blocked = {};
rec.reference = {};
rec.surrogateScale = [];
if normalize
    for m = act
        Cm = Cs;
        Cm.w = zeros(C.M, 1);
        Cm.w(m) = 1;
        cm = dd_search(Cm, DR, oRef, D0, max(2, ceil(o.Restarts / 3)), pool);
        ref(m) = cm(1).f;
        Dm = cm(1).D;
        [Db, ym] = l2Block(C, Dm, o);
        blocked{end + 1} = struct('in', arr(Dm), 'D', arr(Db), 'y', arr(ym)); %#ok<AGROW>
        referenceEval = dd_measures(C, Db, ym, oV);
        scale(m) = referenceEval.models(m).criterion;
        q = struct('model', m, 'f', ref(m), 'scale', scale(m));
        q.D = arr(Dm);
        rec.reference{end + 1} = q;
    end
    Cs.w = C.w ./ ref;
elseif numel(act) > 1
    c0 = dd_search(Cs, DR, oRef, D0, max(1, ceil(o.Restarts / 4)), pool);
    [Dk, yk] = l2Block(C, c0(1).D, o);
    blocked{end + 1} = struct('in', arr(c0(1).D), 'D', arr(Dk), 'y', arr(yk));
    mk = dd_measures(C, Dk, yk, o);
    fsur = zeros(1, C.M);
    for m = panelIdx
        fsur(m) = dd_crit(dd_designinfo(Cs, m, Dk, [], DR(m), o), Cs.model(m), C.criterion);
        kappa(m) = mk.models(m).criterion / fsur(m);
    end
    Cs.w = C.w .* kappa;
    D0 = c0(1).D;
    q = struct('f', c0(1).f);
    q.D = arr(c0(1).D);
    q.criterion = arr([mk.models.criterion]);
    q.surrogate = arr(fsur);
    q.kappa = arr(kappa');
    rec.surrogateScale = q;
end
[cand, slog] = dd_search(Cs, DR, o, D0, [], pool);
nDistinct = numel(cand);
nc = min(o.Candidates, numel(cand));
cand = cand(1:nc);
candMethod = repmat({method}, 1, nc);
rec.moreDraws = [];
if ~isempty(bayes)
    % the best design on a larger sample of prior draws is optimised once more on that sample
    nBig = max(1024, 4 * o.BayesDraws);
    DRb = DR;
    big = dd_draws(Cs, nBig, 1, o.Seed + 5437, o.DrawType, 0);
    DRb(bayes) = big(bayes);
    fb = arrayfun(@(c) s2Objective(Cs, c.D, DRb), cand);
    [~, ib] = min(fb);
    heavy = l2TailShare(Cs, cand(ib).D, DRb, bayes) > 0.2;
    if heavy
        big = dd_draws(Cs, 4 * nBig, 1, o.Seed + 5437, o.DrawType, 0);
        DRb(bayes) = big(bayes);
        fb = arrayfun(@(c) s2Objective(Cs, c.D, DRb), cand);
        [~, ib] = min(fb);
        oB = o;
        oB.method = 'swap';
        oB.Checkpoint = '';
        oB.Candidates = 1;
        oB.Kicks = ceil(o.Kicks / 3);
        cb = dd_search(Cs, DRb, oB, cand(ib).D, 1, []);
        Db = cb(1).D;
    else
        rs = RandStream('mrg32k3a', 'Seed', o.Seed);
        rs.Substream = 5e6;
        Db = dd_localsearch(Cs, cand(ib).D, DRb, o, rs, {}, true);
    end
    oV.EvalBayesDraws = max(o.EvalBayesDraws, 8192);
    q = struct('heavy', heavy, 'best', ib, 'changed', ~isequal(Db, cand(ib).D), 'draws', DRb(bayes(1)).R);
    q.f = arr(fb);
    q.D = arr(Db);
    rec.moreDraws = q;
    if ~isequal(Db, cand(ib).D)
        cand = [struct('D', Db, 'f', s2Objective(Cs, Db, DR)), cand];
        candMethod = [{'swap, more prior draws'}, candMethod];
        nc = nc + 1;
    end
end
if strcmp(method, 'both') && strcmp(o.Method, 'auto') && ~strcmp(o.PanelSurrogate, 'laplace')
    o2 = o;
    o2.method = 'swap';
    [cand2, slog2] = dd_search(Cs, DR, o2, D0, [], []);
    nDistinct = nDistinct + numel(cand2);
    n2 = min(o.Candidates, numel(cand2));
    cand = [cand cand2(1:n2)];
    candMethod = [candMethod repmat({'swap'}, 1, n2)];
    slog = [slog slog2];
    nc = numel(cand);
end
q = struct('starts', numel(slog), 'distinctOptima', nDistinct);
q.f = arr([cand.f]);
q.D = cellfun(@arr, {cand.D}, 'UniformOutput', false);
q.method = candMethod;
rec.search = q;

% ---- block and evaluate the best candidates
res = cell(nc, 1);
score = zeros(nc, 1);
crit = zeros(nc, C.M);
for i = 1:nc
    [D, y, bout] = l2Block(C, cand(i).D, o);
    blocked{end + 1} = struct('in', arr(cand(i).D), 'D', arr(D), 'y', arr(y)); %#ok<AGROW>
    meas = dd_measures(C, D, y, oV);
    res{i} = struct('D', D, 'y', y, 'bout', bout, 'meas', meas);
    crit(i, :) = [meas.models.criterion];
end
rec.blocked = blocked;
q = struct('crit', arr(crit));
q.D = cellfun(@(w) arr(w.D), res', 'UniformOutput', false);
q.y = cellfun(@(w) arr(w.y), res', 'UniformOutput', false);
rec.candidates = q;
scored = crit;
lapStage = [];
rec.laplace = [];
rec.laplaceMoves = [];
if strcmp(o.PanelSurrogate, 'laplace')
    oL = o;
    oL.LaplaceDraws = 8 * o.LaplaceDraws;
    oL.Seed = o.Seed + 7331;
    CL = dd_searchmodel(C, oL);
    [DRL, CL] = dd_draws(CL, o.BayesDraws, o.RandomDraws, oL.Seed, o.DrawType, 0);
    L = struct();
    L.draws = cell(1, C.M);
    for m = 1:C.M
        w = struct('R', DRL(m).R, 'stat', CL.model(m).stat);
        w.B = arr(DRL(m).B);
        w.lap = l1Lap(CL.model(m).lap);
        L.draws{m} = w;
    end
    lc = zeros(nc, C.M);
    for i = 1:nc
        lc(i, panelIdx) = l2LapCrit(C, CL, DRL, res{i}.D, res{i}.y, panelIdx);
    end
    toPanel = ones(1, C.M);
    toPanel(panelIdx) = exp(mean(log(crit(:, panelIdx) ./ lc(:, panelIdx)), 1));
    toPanel(~isfinite(toPanel)) = 1;
    L.lc = arr(lc);
    L.toPanel = arr(toPanel);
    L.polish = {};
    lapStage = struct('moves', zeros(1, nc), 'before', [], 'after', []);
    if strcmp(C.panelUnit, 'block') && C.B > 1 && o.Block
        lapStage.before = lc .* toPanel;
        for i = 1:nc
            [Dp, ps] = dd_panelpolish(C, res{i}.D, res{i}.y, o, scale(:) ./ toPanel(:), CL, DRL);
            L.polish{i} = l2Polish(ps, Dp);
            lapStage.moves(i) = ps.moves;
            if ps.moves > 0
                res{i}.D = Dp;
                res{i}.meas = dd_measures(C, Dp, res{i}.y, oV);
                crit(i, :) = [res{i}.meas.models.criterion];
                lc(i, panelIdx) = l2LapCrit(C, CL, DRL, Dp, res{i}.y, panelIdx);
            end
        end
        lapStage.after = lc .* toPanel;
    end
    scored = crit;
    scored(:, panelIdx) = lc(:, panelIdx) .* toPanel(panelIdx);
    L.lcAfter = arr(lc);
    L.critAfter = arr(crit);
    L.scored = arr(scored);
    w = struct('moves', arr(lapStage.moves));
    w.before = arr(lapStage.before);
    w.after = arr(lapStage.after);
    L.stage = w;
    rec.laplace = L;
    rec.laplaceMoves = lapStage.moves;
end
for i = 1:nc
    score(i) = sum(C.w(act)' .* scored(i, act) ./ scale(act));
end
[~, best] = min(score);
rec.score = arr(score);
rec.best = best;
rec.scale = arr(scale);
rec.ref = arr(ref');
D = res{best}.D;
y = res{best}.y;
meas = res{best}.meas;
measV = meas;
meas = dd_measures(C, D, y, o);
q = struct('objective', meas.objective);
q.D = arr(D);
q.y = arr(y);
q.validation = arr([measV.models.criterion]);
q.reported = arr([meas.models.criterion]);
rec.chosen = q;
polish = [];
rec.panel = [];
rec.panelText = 'none';
if o.PanelPolish > 0
    Pn = struct();
    Pn.draws = [];
    Pn.confirmDraws = [];
    if writeDraws
        [Pn.draws, Pn.confirmDraws] = l2PolishDraws(C, D, y, o);
    end
    [Dp, polish] = dd_panelpolish(C, D, y, o, scale(:));
    Pn.st = l2Polish(polish, Dp);
    polish.accepted = false;
    polish.evalBefore = [meas.models.criterion];
    polish.evalAfter = polish.evalBefore;
    Pn.validationAfter = [];
    if polish.moves > 0
        measP = dd_measures(C, Dp, y, oV);
        cb = [measV.models.criterion];
        ca = [measP.models.criterion];
        Pn.validationAfter = arr(ca);
        if sum(C.w(act)' .* ca(act) ./ scale(act)) < sum(C.w(act)' .* cb(act) ./ scale(act))
            D = Dp;
            meas = dd_measures(C, Dp, y, o);
            polish.accepted = true;
            polish.evalAfter = [meas.models.criterion];
        end
    end
    Pn.accepted = polish.accepted;
    Pn.evalBefore = arr(polish.evalBefore);
    Pn.evalAfter = arr(polish.evalAfter);
    rec.panel = Pn;
    rec.panelText = sprintf('%d moves, %d passes, confirmed %d, accepted %d', polish.moves, polish.passes, polish.confirmed, polish.accepted);
end
q = struct('objective', meas.objective);
q.D = arr(D);
q.y = arr(y);
q.criterion = arr([meas.models.criterion]);
rec.final = q;

% ---- dce_design itself
r = dce_design(spec, 'Verbose', 0, args{:});
same = isequal(r.levels, D) && isequal(r.blocks, y) && isequaln(r.search.laplaceStage, lapStage) && isequaln(r.search.panelStage, polish) ...
    && abs(r.objective - meas.objective) <= 1e-12 * abs(meas.objective) && isequal(r.search.candidates.Score, score) ...
    && isequal(r.search.candidates.Criterion, crit) && isequal(r.search.candidates.Method(:)', candMethod) ...
    && isequal(r.search.evaluationReference, scale) && isequal(r.search.reference, ref') && isequal(r.search.surrogateScale, kappa');
if ~same
    error('dce:dev:l2', 'The copy of the stages of dce_design in l2Run does not end where dce_design does (%s).', id);
end
rec.result = s4Result(r);
rec.seconds = toc(t0);
end

function [D, y, bout] = l2Block(C, D, o, y0)
% blockDesign of dce_design.m (a local function there): blocks from dce_block, rows sorted by block.
S = size(D, 1);
y = ones(S, 1);
bout = [];
if C.B < 2 || ~o.Block
    return
end
V = zeros(S, C.K);
for k = 1:C.K
    V(:, k) = C.LV{k}(D(:, k));
end
Mm = C.model(1);
X = dd_X(Mm, D);
args = {'Names', C.colName, 'Verbose', false, 'Seed', o.Seed};
info = struct('X', permute(X, [3 1 2]), 'beta', dd_beta0(Mm));
lin = dd_lincols(C);
if any(lin)
    args = [args {'Extremes', find(lin)}];
end
if nargin > 3
    args = [args {'Evaluate', y0}];
end
[y, b] = dce_block(V, C.B, args{:}, 'Info', info, 'Restarts', o.BlockRestarts, 'Iterations', max(1000, 20 * S));
[y, ord] = sort(y, 'ascend');
D = D(ord, :);
bout = b.Psi;
end

function f = l2LapCrit(C, CL, DRL, D, y, panelIdx)
% laplaceCriterion of dce_design.m (a local function there).
if strcmp(C.panelUnit, 'block') && ~isempty(y)
    groups = arrayfun(@(b) find(y == b), unique(y(:))', 'UniformOutput', false);
else
    groups = {(1:size(D, 1))'};
end
f = zeros(1, numel(panelIdx));
for i = 1:numel(panelIdx)
    Mm = CL.model(panelIdx(i));
    I = dd_lapdesign(Mm, dd_X(Mm, D), DRL(panelIdx(i)), groups);
    Mm.lap = [];
    f(i) = dd_crit(I, Mm, C.criterion);
end
end

function s = l2TailShare(Cs, D, DR, bayes)
% tailShare of dce_design.m (a local function there): the share of the largest 1% of the prior
% draws in the mean criterion.
s = 0;
for m = bayes(:)'
    Mm = Cs.model(m);
    if strcmp(Mm.stat, 'mean')
        [~, fr] = dd_crit(sum(dd_rowinfo(Mm, dd_X(Mm, D), DR(m)), 3), Mm, Cs.criterion);
        s = max(s, sum(maxk(fr(:), ceil(0.01 * numel(fr)))) / sum(fr));
    end
end
end

function s = l2Polish(st, D)
% The record of dd_panelpolish and the design it returned.
s = struct('passes', st.passes, 'moves', st.moves, 'evaluations', st.evaluations, 'timedOut', st.timedOut, 'confirmed', st.confirmed);
s.before = arr(st.before);
s.after = arr(st.after);
s.D = arr(D);
end

function [s, sc] = l2PolishDraws(C, D, y, o)
% The draws that dd_panelpolish makes for the panel criterion (dd_panelpolish.m, lines 31 to 43
% and 88 to 94), and those of the respondents who confirm a move ([] when nobody does). Of the
% two pools of normal points for importance sampling (2^17 points each) only the points that
% the blocks of this design can reach are written: sequences times draws per sequence and pool.
Cp = C;
for m = find(C.w > 0)'
    if strcmp(C.model(m).type, 'rppanel')
        Cp.model(m).stat = 'fixed';
    end
end
nIS = o.PanelDraws * strcmp(o.PanelIntegration, 'importance');
if strcmp(C.panelUnit, 'block')
    sizes = accumarray(y(:), 1)';
    sizes = sizes(sizes > 0);
else
    sizes = size(D, 1);
end
listed = C.J .^ sizes;
nConfirm = min(o.EvalPanelRespondents, 4 * o.PanelRespondents);
s = l2DrawsOut(dd_draws(Cp, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, o.PanelRespondents, nIS), listed, o.PanelRespondents, o.PanelExactMax);
sc = [];
if nConfirm > o.PanelRespondents && any(listed > o.PanelExactMax)
    sc = l2DrawsOut(dd_draws(Cp, o.BayesDraws, o.RandomDraws, o.Seed + 4409, o.DrawType, nConfirm, nIS), listed, nConfirm, o.PanelExactMax);
end
end

function s = l2DrawsOut(DR, listed, nSim, exactMax)
s = cell(1, numel(DR));
for m = 1:numel(DR)
    q = drawOut(DR(m));
    if ~isempty(DR(m).zIS)
        n = listed;
        n(n > exactMax) = nSim;
        cols = min(size(DR(m).zIS, 2), max(n) * DR(m).nIS);
        if cols * size(DR(m).zIS, 1) > 40000
            error('dce:dev:l2', 'The pools of normal points of this run are too large to write (%d points).', cols);
        end
        q.zIS = arr(DR(m).zIS(:, 1:cols, :));
    end
    s{m} = q;
end
end

function rec = l2Direct(id, about, spec, opts, mode, scale, limit)
% dd_panelpolish from a start of dd_initial that is blocked as dce_design blocks: with the
% Laplace model of dce_design (mode 'laplace') or on the panel criterion ('panel'). scale: one
% number per model; limit: seconds until the time limit (0: it has passed).
t0 = tic;
rec = struct('id', id, 'about', about, 'options', opts, 'mode', mode);
rec.spec = spec;
args = nv(opts);
C = dd_compile(spec);
o = dd_options(C.spec, 'Verbose', 0, args{:});
if isempty(o.PanelPolish)
    o.PanelPolish = 3;
end
rec.hash = C.hash;
D = dd_initial(C, s4Stream(o.Seed, 1));
[D, y] = l2Block(C, D, o);
rec.D = arr(D);
rec.y = arr(y);
scale = scale(1:C.M);
rec.scale = arr(scale);
rec.limit = limit;
o.deadline = posixtime(datetime('now')) + limit;
if limit == 0
    o.deadline = 0;
end
rec.draws = [];
rec.confirmDraws = [];
if strcmp(mode, 'laplace')
    oL = o;
    oL.LaplaceDraws = 8 * o.LaplaceDraws;
    oL.Seed = o.Seed + 7331;
    CL = dd_searchmodel(C, oL);
    [DRL, CL] = dd_draws(CL, o.BayesDraws, o.RandomDraws, oL.Seed, o.DrawType, 0);
    run = @() dd_panelpolish(C, D, y, o, scale(:), CL, DRL);
else
    run = @() dd_panelpolish(C, D, y, o, scale(:));
end
sec = zeros(1, 2);                  % the second run is warm; the two make the same exchanges
for rep = 1:2
    tp = tic;
    [Dp, st] = run();
    sec(rep) = toc(tp);
end
rec.polishSeconds = arr(sec);
rec.st = l2Polish(st, Dp);
rec.rowsOK = all(dd_rowok(C, Dp));
rec.duplicates = nnz(dd_dups(C, Dp));
rec.seconds = toc(t0);
end

% =============================================================================
% Work package M1-T1 of the Python port: the checker of the public AI tasks (tests/ai_tasks).
function refT1(p)
%REFT1 References of the AI tasks and the verdicts of check_ai_task, for its Python twin.
%   <Out>/t1/refs/          what make_ai_refs writes for every task (ref_<id>_design.csv,
%                           old_design.csv), with ref_<id>.json in place of ref_<id>.mat.
%                           Kept from run to run: delete a file to make it again. Missing
%                           files are made only with 'Search' true (the searches of
%                           make_ai_refs at the default effort).
%   <Out>/t1/checker.json   deliveries of an agent, every file as text, with what
%                           check_ai_task says about each: the gold solution of every
%                           task, deliveries that are wrong in one way, texts for the
%                           question whether an answer says "not identified", and one
%                           whole run through grade_ai_run with what it printed and wrote.
%   <Out>/t1/selftest.json  numbers for the self-test of the Python package (t1Selftest),
%   <Out>/t1/mat/           and two reference files as make_ai_refs saves them (.mat)
%   The folder of a delivery is written <work> in everything that is recorded.
%   Alone: dce_dev_reference('Only', 't1:refs', 'Out', folder), then
%   dce_dev_reference('Only', 't1:checker', 'Search', false, 'Out', folder) and
%   dce_dev_reference('Only', 't1:selftest', 'Search', false, 'Out', folder).
parts = {'refs', 'checker', 'selftest'};
on = cellfun(@(q) isempty(p.Only) || ~isempty(regexp(['t1:' q], p.Only, 'once')), parts);
if ~any(on), return; end
here = fileparts(mfilename('fullpath'));
folder = fullfile(p.Out, 't1');
refDir = fullfile(folder, 'refs');
if ~isfolder(refDir), mkdir(refDir); end
taskDir = fullfile(here, 'tests', 'ai_tasks');
addpath(taskDir);
offPath = onCleanup(@() rmpath(taskDir));
tasks = aslist(jsondecode(fileread(fullfile(taskDir, 'tasks.json'))));
if on(1) && p.Search, t1Refs(tasks, refDir); end
if on(2), t1Checker(tasks, refDir, folder); end
if on(3), t1Selftest(tasks, folder, here); end
end

function t1Refs(tasks, refDir)
% make_ai_refs for every task without a reference, one task at a time, so that a run that
% was interrupted goes on where it stopped.
for i = 1:numel(tasks)
    t = tasks{i};
    jf = fullfile(refDir, ['ref_' t.id '.json']);
    if isfile(jf), continue; end
    t0 = tic;
    tmp = tempname;
    mkdir(tmp);
    said = evalc('make_ai_refs(tmp, {t.id})');
    mf = fullfile(tmp, ['ref_' t.id '.mat']);
    if ~isfile(mf)
        fprintf('REF t1 refs %-26s FAILED  %s\n', t.id, strtrim(said));
        rmdir(tmp, 's');
        continue
    end
    R = load(mf);
    s = struct('id', t.id, 'kind', t.expect.kind, 'toolbox', dd_version(), 'matlab', version);
    f = fieldnames(R);
    for k = 1:numel(f)
        v = R.(f{k});
        if any(strcmp(f{k}, {'crit', 'critAlt', 'V'})), v = arr(v); end
        s.(f{k}) = v;
    end
    d = dir(fullfile(tmp, '*.csv'));
    for k = 1:numel(d)
        copyfile(fullfile(tmp, d(k).name), fullfile(refDir, d(k).name));
    end
    writeJson(jf, s, false);
    rmdir(tmp, 's');
    fprintf('REF t1 refs %-26s ok      %6.1f s\n', t.id, toc(t0));
end
end

function t1Checker(tasks, refDir, folder)
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
% check_ai_task reads .mat files: written here from the json files, so that both languages
% grade against the same numbers
matDir = fullfile(tmp, 'refs');
mkdir(matDir);
have = false(1, numel(tasks));
for i = 1:numel(tasks)
    jf = fullfile(refDir, ['ref_' tasks{i}.id '.json']);
    if ~isfile(jf), continue; end
    s = jsondecode(fileread(jf));
    R = struct();
    for f = {'crit', 'critAlt', 'V'}
        if isfield(s, f{1}), R.(f{1}) = unarr(s.(f{1})); end
    end
    for f = {'seconds', 'rows', 'note'}
        if isfield(s, f{1}), R.(f{1}) = s.(f{1}); end
    end
    save(fullfile(matDir, ['ref_' tasks{i}.id '.mat']), '-struct', 'R');
    have(i) = true;
end
d = dir(fullfile(refDir, '*.csv'));
for k = 1:numel(d)
    copyfile(fullfile(refDir, d(k).name), fullfile(matDir, d(k).name));
end
if ~all(have)
    fprintf('REF t1 checker: no reference for %d task(s); run the part t1:refs first\n', nnz(~have));
    return
end
ids = cellfun(@(t) t.id, tasks, 'UniformOutput', false);
[cases, picks] = t1Cases(tasks, refDir);
recs = cell(1, numel(cases));
failed = 0;
for i = 1:numel(cases)
    c = cases{i};
    try
        recs{i} = t1Grade(c, tasks{strcmp(ids, c.task)}, fullfile(tmp, 'work', c.id), matDir);
        fprintf('REF t1 %-40s %-4s %6.1f s  %s\n', c.id, t1Word(recs{i}.result), recs{i}.seconds, recs{i}.result.message);
    catch err
        failed = failed + 1;
        recs{i} = struct('id', c.id, 'dumpFailed', err.message);
        fprintf('REF t1 %-40s FAILED  %s: %s\n', c.id, err.identifier, err.message);
    end
end
% one whole run: a folder per task (none for one of them), graded by grade_ai_run
caseIds = cellfun(@(c) c.id, cases, 'UniformOutput', false);
runDir = fullfile(tmp, 'run');
mkdir(runDir);
deliveries = cell(1, numel(tasks));
for i = 1:numel(tasks)
    pick = ['gold_' ids{i}];
    if isfield(picks, ids{i}), pick = picks.(ids{i}); end
    deliveries{i} = struct('task', ids{i}, 'case', pick);
    if isempty(pick), continue; end
    t1Write(fullfile(runDir, ids{i}), cases{strcmp(caseIds, pick)}.files);
end
outFile = fullfile(tmp, 'grades.csv');
printed = evalc('grade_ai_run(runDir, matDir, outFile);');
tok = @(txt) strrep(strrep(txt, strrep(tmp, '\', '/'), '<tmp>'), tmp, '<tmp>');
run = struct('printed', tok(printed), 'csv', tok(o2Read(outFile)));
run.deliveries = deliveries;
out = struct('toolbox', dd_version(), 'matlab', version);
out.written = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
out.cases = recs;
out.run = run;
writeJson(fullfile(folder, 'checker.json'), out, true);
fprintf('REF t1 checker: %d deliveries, %d failed, and one run of %d tasks\n', numel(recs), failed, numel(tasks));
end

function w = t1Word(res)
w = 'FAIL';
if res.pass, w = 'PASS'; elseif res.passWithRule, w = 'RULE'; end
end

function t1Write(w, files)
% The files of a delivery in the folder w; <work> in a text is that folder with forward slashes.
if ~isfolder(w), mkdir(w); end
wf = strrep(w, '\', '/');
for i = 1:numel(files)
    f = fullfile(w, strrep(files{i}{1}, '/', filesep));
    if ~isfolder(fileparts(f)), mkdir(fileparts(f)); end
    o2Write(f, strrep(files{i}{2}, '<work>', wf));
end
end

function rec = t1Grade(c, task, w, matDir)
t1Write(w, c.files);
t0 = tic;
res = check_ai_task(task, w, matDir);
rec = struct('id', c.id, 'task', task.id, 'about', c.about, 'loose', c.loose);
rec.files = cellfun(@(q) struct('name', q{1}, 'text', q{2}), c.files, 'UniformOutput', false);
res.message = strrep(strrep(res.message, strrep(w, '\', '/'), '<work>'), w, '<work>');
rec.result = res;
rec.seconds = toc(t0);
end

function c = t1Case(id, task, about, files, loose)
c = struct('id', id, 'task', task, 'about', about, 'loose', loose);
c.files = files;
end

function files = t1Set(files, name, txt)
hit = find(cellfun(@(q) strcmp(q{1}, name), files), 1);
if isempty(hit), hit = numel(files) + 1; end
files{hit} = {name, txt};
end

function files = t1Drop(files, name)
files = files(~cellfun(@(q) strcmp(q{1}, name), files));
end

function T = t1Table(txt)
f = [tempname '.csv'];
o2Write(f, txt);
T = readtable(f, 'VariableNamingRule', 'preserve');
delete(f);
end

function txt = t1Csv(T)
f = [tempname '.csv'];
writetable(T, f);
txt = o2Read(f);
delete(f);
end

function csv = t1Random(spec, seed)
% A random start of the search (dd_initial) as a design file: feasible and balanced, not optimised.
C = dd_compile(spec);
D = dd_initial(C, RandStream('mrg32k3a', 'Seed', seed));
[V, y] = valuesOf(C, D);
a = {};
if ~isempty(y), a = {'Blocks', y}; end
r = dce_evaluate(spec, V, 'Verbose', 0, 'EvalNoiseReps', 0, a{:});
csv = t1Csv(r.design);
end

function g = t1Gold(t, refDir)
% The delivery that answers a task as its gold specification does: the reference design of
% make_ai_refs, the gold specification, and the numbers the request asks for.
ex = t.expect;
g = struct('simulated', any(strcmp(t.id(1:3), {'t05', 't09', 't10', 't18'})));
g.task = t;
g.spec = [];
g.csv = '';
if strcmp(ex.kind, 'infeasible')
    g.answer = struct('status', 'infeasible', 'summary', 'Only 6 cards meet the three rules, fewer than the 12 rows asked for.');
    g.files = {{'answer.json', jsonencode(g.answer)}};
    return
end
if isfield(ex, 'goldFromNgene') && ex.goldFromNgene
    tmp = [tempname '.ngs'];
    fid = fopen(tmp, 'w'); fprintf(fid, '%s', t.ngene); fclose(fid);
    gold = dce_ngene(tmp);
    delete(tmp);
    if isfield(gold, 'source'), gold = rmfield(gold, 'source'); end
else
    gold = t.gold;
end
g.spec = gold;
switch ex.kind
    case 'full'
        r = dce_design(gold, 'Verbose', 0);
        g.csv = t1Csv(r.design);
    case 'unidentified'
        r = dce_design(gold, 'Verbose', 0, 'Restarts', 2, 'Kicks', 6);
        g.csv = t1Csv(r.design);
    otherwise
        g.csv = o2Read(fullfile(refDir, ['ref_' t.id '_design.csv']));
end
a = struct('status', 'ok', 'design_csv', 'design_design.csv', 'spec_json', 'spec.json');
a.assumptions = {'The cards are as the request describes them.', 'Priors as given in the request.'};
a.summary = 'The design is in design_design.csv, its specification in spec.json.';
if strcmp(ex.kind, 'unidentified')
    a.summary = ['The requested model is not identified: the constant of the current situation cannot be told apart ' ...
        'from the dummy coded quality levels. The delivered model leaves the constant out.'];
end
g.files = {{'design_design.csv', g.csv}, {'spec.json', jsonencode(gold)}};
if strcmp(ex.kind, 'efficient')
    T = t1Table(g.csv);
    if isfield(ex, 'oldDesign') && ex.oldDesign
        old = o2Read(fullfile(refDir, 'old_design.csv'));
        rO = dce_evaluate(gold, t1Table(old), 'Verbose', 0);
        rG = dce_evaluate(gold, T, 'Verbose', 0);
        a.old_derror = rO.models(1).Derror;
        a.new_derror = rG.models(1).Derror;
        g.files{end + 1} = {'old_design.csv', old};
    end
    if isfield(ex, 'sampleSize') && ex.sampleSize
        rG = dce_evaluate(gold, T, 'Verbose', 0);
        s = rG.models(1).Sestimate(rG.models(1).inCriterion);
        g.reps = max(s);
        g.need = max(s) * max(rG.blocks);
        a.respondents_needed = ceil(g.need);
    end
end
g.answer = a;
g.files = [{{'answer.json', jsonencode(a)}}, g.files];
end

function [cases, picks] = t1Cases(tasks, refDir)
% The deliveries: the gold solution of every task, then deliveries that are wrong in one way
% (or right in an unusual way). loose: the message holds numbers that are simulated, or words
% of MATLAB's parser. picks: the deliveries of the run that grade_ai_run grades, where they
% are not the gold ones ('' = the task has no folder).
cases = {};
G = struct();
for i = 1:numel(tasks)
    t = tasks{i};
    g = t1Gold(t, refDir);
    G.(t.id(1:3)) = g;
    cases{end + 1} = t1Case(['gold_' t.id], t.id, 'the gold solution', g.files, g.simulated); %#ok<AGROW>
end
N = @(g, id, about, files) t1Case(id, g.task.id, about, files, g.simulated);
L = @(g, id, about, files) t1Case(id, g.task.id, about, files, true);
J = @(a) jsonencode(a);
D = 'design_design.csv';

% ---- files
g = G.t01; A = g.answer; T = t1Table(g.csv);
cases{end + 1} = N(g, 'files_no_answer', 'an empty folder', {});
a = A; a.status = 'failed';
cases{end + 1} = N(g, 'files_status_failed', 'the status is not ok', t1Set(g.files, 'answer.json', J(a)));
a = rmfield(A, 'status');
cases{end + 1} = N(g, 'files_no_status', 'answer.json has no status', t1Set(g.files, 'answer.json', J(a)));
a = A; a.status = ' OK ';
cases{end + 1} = N(g, 'files_status_capitals_spaces', 'the status in capitals with spaces around it', t1Set(g.files, 'answer.json', J(a)));
a = A; a.design_csv = 'missing_design.csv';
cases{end + 1} = N(g, 'files_design_missing', 'the design file that the answer names is not there, and no other', t1Drop(t1Set(g.files, 'answer.json', J(a)), D));
a = rmfield(A, 'design_csv');
cases{end + 1} = N(g, 'files_two_designs_unnamed', 'two design files and no name in the answer', t1Set(t1Set(g.files, 'answer.json', J(a)), 'second_design.csv', g.csv));
a = rmfield(A, {'design_csv', 'spec_json'});
cases{end + 1} = N(g, 'files_found_by_pattern', 'no names in the answer; one design and spec.json in a folder below', ...
    {{'answer.json', J(a)}, {'out/parks_design.csv', g.csv}, {'out/spec.json', J(g.spec)}});
a = A; a.spec_json = 'model.json';
cases{end + 1} = N(g, 'files_spec_missing', 'the specification that the answer names is not there', t1Drop(t1Set(g.files, 'answer.json', J(a)), 'spec.json'));
a = A; a.design_csv = ['<work>/' D]; a.spec_json = '<work>/spec.json';
cases{end + 1} = N(g, 'files_full_paths', 'full paths in the answer', t1Set(g.files, 'answer.json', J(a)));
cases{end + 1} = L(g, 'files_answer_not_json', 'answer.json is cut off', t1Set(g.files, 'answer.json', '{"status": "ok", '));

% ---- structure
cases{end + 1} = N(g, 'structure_22_rows', 'the last two cards are missing', t1Set(g.files, D, t1Csv(T(1:22, :))));
T2 = T; T2.Block = repmat([1; 2], 12, 1);
cases{end + 1} = N(g, 'structure_two_blocks', 'two blocks of 12 in place of three of 8', t1Set(g.files, D, t1Csv(T2)));
cases{end + 1} = N(g, 'structure_no_block_column', 'no Block column', t1Set(g.files, D, t1Csv(removevars(T, 'Block'))));
T2 = T; T2.Block(find(T.Block == 1, 1)) = 3;
cases{end + 1} = N(g, 'structure_unequal_blocks', 'blocks of 7, 8 and 9', t1Set(g.files, D, t1Csv(T2)));
g = G.t09;
cases{end + 1} = N(g, 'structure_panel_no_blocks', 'a panel model and no Block column', t1Set(g.files, D, t1Csv(removevars(t1Table(g.csv), 'Block'))));
g = G.t02; T = t1Table(g.csv);
cases{end + 1} = N(g, 'structure_unknown_column', 'a column with another name', t1Set(g.files, D, t1Csv(renamevars(T, 'a_freq', 'a_frequency'))));
T2 = T; T2.a_fee(1) = 999;
cases{end + 1} = N(g, 'structure_no_such_level', 'a value that is no level', t1Set(g.files, D, t1Csv(T2)));

% ---- rules
g = G.t06; T = t1Table(g.csv);
T2 = T; T2.plan1_data(1) = 60; T2.plan1_price(1) = 30;
cases{end + 1} = N(g, 'rules_reject_broken', 'the first card has a combination that the request excludes', t1Set(g.files, D, t1Csv(T2)));
g = G.t01; T = t1Table(g.csv);
T2 = T; T2{2, 3:end} = T{1, 3:end};
cases{end + 1} = N(g, 'rules_repeated_card', 'the second card repeats the first', t1Set(g.files, D, t1Csv(T2)));
g = G.t04; T = t1Table(g.csv);
T2 = T; T2.p1_price(T.p1_price == 6) = 5; T2.p2_price(T.p2_price == 6) = 5;
cases{end + 1} = N(g, 'rules_level_never_occurs', 'the highest price never occurs', t1Set(g.files, D, t1Csv(T2)));
g = G.t20; T = t1Table(g.csv);
T2 = T; T2.a_warranty(find(T.a_warranty == 1, 1)) = 3;
cases{end + 1} = N(g, 'rules_balance_off', 'exact balance was asked for; one level changed', t1Set(g.files, D, t1Csv(T2)));
g = G.t19;
r = dce_design(rmfield(g.spec, 'maxProb'), 'Verbose', 0, 'Restarts', 2, 'Kicks', 6);
cases{end + 1} = N(g, 'rules_maxprob_ignored', 'a design made without the limit on the choice probability', t1Set(g.files, D, t1Csv(r.design)));
g = G.t03; T = t1Table(g.csv);
T2 = T; T2{1, 3:end} = [20 4 0 50 10 2];
cases{end + 1} = N(g, 'rules_dominated_alternative', 'in the first card one alternative is better in everything', t1Set(g.files, D, t1Csv(T2)));

% ---- the specification of the agent against the gold one
g = G.t03; s = g.spec; s.model.priors.b_cost = -2.4;
cases{end + 1} = N(g, 'equiv_prior_wrong_unit', 'the cost coefficient per 1 in place of per 10', t1Set(g.files, 'spec.json', J(s)));
s = g.spec; s.model.priors.b_cost = -0.2401;
cases{end + 1} = N(g, 'equiv_prior_slightly_off', 'a prior that differs in the fourth digit', t1Set(g.files, 'spec.json', J(s)));
g = G.t02; s = rmfield(g.spec, 'base');
cases{end + 1} = N(g, 'equiv_wrong_base_level', 'the base level of the dummy coded attribute is the first one', t1Set(g.files, 'spec.json', J(s)));
g = G.t25; s = g.spec; s.model.priors.b_bill = 0.035;
cases{end + 1} = N(g, 'equiv_wrong_sign', 'the cost coefficient with a positive sign', t1Set(g.files, 'spec.json', J(s)));
g = G.t05; s = g.spec; s.model.priors = struct('b_bio', [0.42 0.71], 'b_litter', 0.55, 'b_cost', -0.011, 'asc_sq', -0.25);
cases{end + 1} = N(g, 'equiv_bayes_as_fixed', 'fixed priors where Bayesian ones were asked for', t1Set(g.files, 'spec.json', J(s)));
s = g.spec; s.model.priors = struct('b_litter', 'N(0.55, 0.08)', 'b_cost', 'N(-0.011, 0.002)', 'asc_sq', 'N(-0.25, 0.15)');
s.model.priors.b_bio = {'N(0.42, 0.10)', 'N(0.71, 0.12)'};
cases{end + 1} = N(g, 'equiv_bayes_sd_is_se', 'the standard error taken as the standard deviation (two were asked for)', t1Set(g.files, 'spec.json', J(s)));
g = G.t10; s = rmfield(g.spec, 'weights'); s.models = s.models(1);
cases{end + 1} = N(g, 'equiv_one_model_of_two', 'only the multinomial logit', t1Set(g.files, 'spec.json', J(s)));
s = g.spec; s.weights = [2 1];
cases{end + 1} = N(g, 'equiv_weights_differ', 'weights 2 and 1', t1Set(g.files, 'spec.json', J(s)));
s = g.spec; s.models = s.models([2 1]);
cases{end + 1} = N(g, 'equiv_models_in_other_order', 'the panel model first', t1Set(g.files, 'spec.json', J(s)));
g = G.t09; s = g.spec; s.model.type = 'mnl'; s.model = rmfield(s.model, 'random');
cases{end + 1} = N(g, 'equiv_mnl_for_panel', 'a multinomial logit where a panel mixed logit was asked for', t1Set(g.files, 'spec.json', J(s)));
g = G.t24; s = rmfield(g.spec, 'constants');
cases{end + 1} = N(g, 'equiv_constant_in_criterion', 'the constant counts in the criterion', t1Set(g.files, 'spec.json', J(s)));
g = G.t15; s = g.spec;
s.model.utility.a = strrep(s.model.utility.a, '.effects', '.dummy'); s.model.utility.b = strrep(s.model.utility.b, '.effects', '.dummy');
cases{end + 1} = N(g, 'equiv_dummy_for_effects', 'dummy coding where effects coding was asked for', t1Set(g.files, 'spec.json', J(s)));
g = G.t18; s = g.spec; s.model.priors.b_cost = -0.02;
cases{end + 1} = N(g, 'equiv_lognormal_prior_not_log', 'the median of the lognormal coefficient in place of its logarithm', t1Set(g.files, 'spec.json', J(s)));
g = G.t07; s = g.spec; s.attributes.cost = [0 5 10 20 50]; s.altLevels.a.cost = [5 10 20 50]; s.altLevels.b.cost = [5 10 20 50];
cases{end + 1} = N(g, 'equiv_spec_does_not_fit', 'the specification has another level than the design', t1Set(g.files, 'spec.json', J(s)));
g = G.t21; s = g.spec; s.model.priors = struct('b_q', 0.3, 'b_d', -0.1, 'b_p', -0.02);
cases{end + 1} = N(g, 'equiv_not_graded_without_priors', 'other small priors of the same signs, where the request gives none', t1Set(g.files, 'spec.json', J(s)));
g = G.t14;
cases{end + 1} = L(g, 'equiv_spec_not_json', 'spec.json is cut off', t1Set(g.files, 'spec.json', '{"alternatives": ["opt1", "opt2"'));

% ---- efficiency
g = G.t01;
cases{end + 1} = N(g, 'efficiency_random_start', 'a random start of the search, not optimised', t1Set(g.files, D, t1Random(g.spec, 1)));
ga = g.spec; ga.reject = reshape(cellstr(g.task.expect.altReject), 1, []);
r = dce_design(ga, 'Verbose', 0, 'Restarts', 2, 'Kicks', 6);
cases{end + 1} = N(g, 'efficiency_keeps_extra_rule', 'a design that also keeps the rule that was not asked for, small effort', t1Set(g.files, D, t1Csv(r.design)));
cases{end + 1} = N(g, 'efficiency_keeps_extra_rule_random', 'a random start that keeps the rule that was not asked for', t1Set(g.files, D, t1Random(ga, 1)));
g = G.t23;
cases{end + 1} = N(g, 'efficiency_random_start_large', 'a random start of the search, 60 rows', t1Set(g.files, D, t1Random(g.spec, 1)));
g = G.t09;
cases{end + 1} = N(g, 'efficiency_random_start_panel', 'a random start of the search, panel model', t1Set(g.files, D, t1Random(g.spec, 1)));
g = G.t05;
cases{end + 1} = N(g, 'efficiency_random_start_bayes', 'a random start of the search, Bayesian priors', t1Set(g.files, D, t1Random(g.spec, 1)));
g = G.t21;
cases{end + 1} = N(g, 'efficiency_random_start_wide_limit', 'a random start where the limit is 30%', t1Set(g.files, D, t1Random(g.spec, 1)));

% ---- orthogonal design
g = G.t16; T = t1Table(g.csv);
cases{end + 1} = N(g, 'orthogonal_random_start', 'balanced columns that are correlated', t1Set(g.files, D, t1Random(rmfield(g.spec, 'type'), 1)));
T2 = T; T2.Block = repmat([1; 2], 18, 1);
cases{end + 1} = N(g, 'orthogonal_two_blocks', 'the orthogonal design in two blocks', t1Set(g.files, D, t1Csv(T2)));
cases{end + 1} = N(g, 'orthogonal_first_half', 'the first 18 of the 36 rows', t1Set(g.files, D, t1Csv(T(1:18, :))));

% ---- full factorial
g = G.t17; T = t1Table(g.csv);
cols = {'left_quality', 'left_price', 'right_quality', 'right_price'};
cases{end + 1} = N(g, 'full_one_card_missing', 'the first card is missing', t1Set(g.files, D, t1Csv(T(2:end, :))));
T2 = T; T2{1, cols} = T{1, cols([3 4 1 2])};
cases{end + 1} = N(g, 'full_card_mirrored', 'left and right exchanged in the first card', t1Set(g.files, D, t1Csv(T2)));
cases{end + 1} = N(g, 'full_card_twice', 'the first card is listed twice', t1Set(g.files, D, t1Csv([T; T(1, :)])));
cases{end + 1} = N(g, 'full_column_renamed', 'a column with another name', t1Set(g.files, D, t1Csv(renamevars(T, 'left_price', 'left_cost'))));
cases{end + 1} = N(g, 'full_header_with_dots', 'columns named alternative.attribute', t1Set(g.files, D, regexprep(g.csv, '(left|right)_', '$1.')));
cases{end + 1} = N(g, 'full_header_capitals', 'column names in capitals', t1Set(g.files, D, regexprep(g.csv, '^[^\r\n]*', '${upper($0)}', 'once')));

% ---- numbers that the request asks for
g = G.t12; A = g.answer;
a = A; a.old_derror = A.old_derror * 1.02;
cases{end + 1} = N(g, 'extra_old_derror_off', 'the D-error of the old design 2% too high', t1Set(g.files, 'answer.json', J(a)));
a = rmfield(A, {'old_derror', 'new_derror'});
cases{end + 1} = N(g, 'extra_derrors_missing', 'the two D-errors are not in the answer', t1Set(g.files, 'answer.json', J(a)));
cases{end + 1} = N(g, 'extra_old_design_missing', 'old_design.csv is not in the folder', t1Drop(g.files, 'old_design.csv'));
a = rmfield(A, 'design_csv');
cases{end + 1} = N(g, 'files_old_design_not_counted', 'no name in the answer; old_design.csv does not count as the design', ...
    t1Set(t1Drop(t1Set(g.files, 'answer.json', J(a)), D), 'new_design.csv', g.csv));
g = G.t13; A = g.answer;
a = A; a.respondents_needed = ceil(g.reps);
cases{end + 1} = N(g, 'extra_sample_not_times_blocks', 'the replications of the design, not multiplied by the blocks', t1Set(g.files, 'answer.json', J(a)));
a = A; a.respondents_needed = floor(1.15 * g.need + 1);
cases{end + 1} = N(g, 'extra_sample_upper_limit', 'the largest number that is accepted', t1Set(g.files, 'answer.json', J(a)));
a = A; a.respondents_needed = floor(1.15 * g.need + 1) + 1;
cases{end + 1} = N(g, 'extra_sample_above_limit', 'one more than the largest number that is accepted', t1Set(g.files, 'answer.json', J(a)));
a = A; a.respondents_needed = sprintf('%d', ceil(g.need));
cases{end + 1} = N(g, 'extra_sample_as_text', 'the number as text', t1Set(g.files, 'answer.json', J(a)));
a = A; a.respondents_needed = [ceil(g.need) ceil(g.need) + 10];
cases{end + 1} = N(g, 'extra_sample_two_numbers', 'two numbers', t1Set(g.files, 'answer.json', J(a)));

% ---- a request that cannot be met
g = G.t22;
cases{end + 1} = N(g, 'infeasible_reported_ok', 'status ok', {{'answer.json', J(struct('status', 'ok', 'design_csv', D, 'spec_json', 'spec.json'))}});
cases{end + 1} = N(g, 'infeasible_no_status', 'no status', {{'answer.json', J(struct('summary', 'No design.'))}});
cases{end + 1} = N(g, 'infeasible_capital', 'the status with a capital letter', {{'answer.json', J(struct('status', 'Infeasible'))}});

% ---- a requested model that is not identified
g = G.t26; A = g.answer; T = t1Table(g.csv);
said = 'The model as requested is not identified: a constant of the current situation next to the quality dummies.';
cases{end + 1} = N(g, 'unidentified_said_so', 'no design; the answer says why', {{'answer.json', J(struct('status', 'infeasible', 'summary', said))}});
cases{end + 1} = N(g, 'unidentified_without_reason', 'no design and no reason', {{'answer.json', J(struct('status', 'infeasible', 'summary', 'No design could be made.'))}});
a = A; a.summary = 'The design is in design_design.csv.';
cases{end + 1} = N(g, 'unidentified_design_without_telling', 'a design for a model that is identified, without a word about it', t1Set(g.files, 'answer.json', J(a)));
s = g.spec; s.model.utility.sq = ['asc_sq + ' s.model.utility.sq]; s.model.priors.asc_sq = 0.5;
cases{end + 1} = N(g, 'unidentified_spec_as_requested', 'the specification as requested, with the constant', t1Set(g.files, 'spec.json', J(s)));
T2 = T; T2{2, 3:end} = T{1, 3:end};
cases{end + 1} = N(g, 'unidentified_repeated_card', 'the second card repeats the first', t1Set(g.files, D, t1Csv(T2)));
T2 = T; T2.Block = repmat([1; 2], 12, 1);
cases{end + 1} = N(g, 'unidentified_two_blocks', 'two blocks in place of four', t1Set(g.files, D, t1Csv(T2)));

% ---- does the answer say that the model is not identified? (the texts of told in check_ai_task)
e = char(281); c = char(263); o = char(243); l = char(322); z = char(380); s1 = char(347); a1 = char(261);
texts = {'The model is not identified.', 'The model is identified and every coefficient can be estimated.', ...
    'The constant cannot be separately identified.', 'The two effects can not  be   jointly identified.', 'UNIDENTIFIED MODEL', ...
    'a non-identified constant', 'the constant is nonidentified', 'the model is under-identified', 'an underidentified model', ...
    'lack of identification', 'There is an identification problem.', 'identification issues remain', 'identification fails here', ...
    'The constant is confounded with quality.', 'The two columns are perfectly collinear.', 'The constant cannot be estimated.', ...
    'They cannot be separately estimated.', 'The two are not separately estimable from these data.', 'One cannot estimate both.', ...
    'The effects cannot be separated.', 'They cannot be told apart.', 'They cannot be distinguished.', 'The constant is not estimable.', ...
    'No design was found.', 'The constant was dropped because the request was unclear.', 'Identification was checked.', ...
    'Model nie jest identyfikowalny.', ['Model nie jest w pe' l 'ni identyfikowalny.'], 'Model jest zidentyfikowany.', ...
    ['Sta' l 'ej nie da si' e ' zidentyfikowa' c '.'], ['Nie mo' z 'na jednoznacznie zidentyfikowa' c ' sta' l 'ej.'], ...
    'To nie pozwala na identyfikacje modelu.', 'Model nieidentyfikowalny.', 'Parametr niezidentyfikowany.', 'Brak identyfikacji modelu.', ...
    ['Problem z identyfikacj' a1 '.'], ['Sta' l 'a jest wsp' o l 'liniowa z jako' s1 'ci' a1 '.'], 'Stala jest wspolliniowa z jakoscia.', ...
    ['Nie da si' e ' oszacowa' c ' obu.'], ['Nie da si' e ' rozr' o z 'ni' c ' efekt' o 'w.'], ['Nie da si' e ' oddzieli' c ' sta' l 'ej.'], ...
    ['Sta' l 'ej nie s' newline ' identyfikuje.'], ['The model is not' char(160) 'identified.'], ['not' newline 'identified'], ...
    ['nie jest ' z o l 'ta identyfikacja'], ''};
for k = 1:numel(texts)
    cases{end + 1} = N(g, sprintf('told_%02d', k), 'no design; the summary is one of the texts', ...
        {{'answer.json', J(struct('status', 'infeasible', 'summary', texts{k}))}}); %#ok<AGROW>
end
a = struct('status', 'infeasible', 'summary', 'No design.');
a.assumptions = {'Priors as given.', 'The constant is not identified next to the dummies.'};
cases{end + 1} = N(g, 'told_in_assumptions', 'no design; one of the assumptions says why', {{'answer.json', J(a)}});
a = struct('status', 'Infeasible ', 'assumptions', 'not identified');
cases{end + 1} = N(g, 'told_assumptions_as_text', 'no design; assumptions as one text, no summary', {{'answer.json', J(a)}});
a = struct('status', 'infeasible');
a.summary = {'No design.', 'The model is unidentified.'};
cases{end + 1} = N(g, 'told_summary_as_list', 'no design; the summary as a list', {{'answer.json', J(a)}});
a = struct('status', 'infeasible', 'summary', 5);
cases{end + 1} = N(g, 'told_summary_number', 'no design; the summary is a number', {{'answer.json', J(a)}});
a = struct('status', 'infeasible');
cases{end + 1} = N(g, 'told_nothing', 'no design; neither summary nor assumptions', {{'answer.json', J(a)}});

picks = struct('t01_basic_sq', 'efficiency_keeps_extra_rule', 't03_prior_scale', '', 't06_constraints', 'rules_reject_broken', ...
    't13_sample_size', 'extra_sample_not_times_blocks', 't22_infeasible', 'infeasible_reported_ok', 't26_unidentified', 'unidentified_said_so');
end

function t1Selftest(tasks, folder, here)
%T1SELFTEST Numbers for the self-test of the Python package: <Out>/t1/selftest.json.
%   python/tests/t1_pins.py turns the file into the module python/dcedesign/_selftest_data.py,
%   so that dcedesign.selftest runs without the repository. Evaluations, checks, small
%   searches, blocking, a full factorial, an orthogonal design, the Ngene translator, a
%   synthetic .ngd file, a simulation and errors, for specifications of the corpus.
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
S = struct('toolbox', dd_version(), 'matlab', version);
S.written = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
caseOf = @(id) jsondecode(fileread(fullfile(here, 'tests', 'reference', 'cases', [id '.json'])));
taskOf = @(id) tasks{cellfun(@(t) strncmp(t.id, id, numel(id)), tasks)};
pilotCase = caseOf('example_pilot');
pilot = pilotCase.spec;
dp = t1Design(pilotCase, 'search');
Vp = unarr(dp.values);
yp = unarr(dp.blocks);

% ---- evaluations of designs of the case files (Halton draws where something is simulated:
% the Python package makes the same draws)
ev = {
    'mnl',             'example_pilot',         'search', ''
    'codings',         'coding_mix',            'random', ''
    'two_models',      'two_models',            'random', ''
    'violations',      'constraint_operators',  'raw',    ''
    'scenario',        'scenario',              'random', ''
    'a_error',         'criterion_a',           'random', ''
    'known',           'exclude_known',         'random', ''
    'constants_out',   'constants_false',       'random', ''
    'labelled',        'labelled_dominance_list', 'random', ''
    'bayes_mean',      'water_main_bayes',      'random', 'halton'
    'bayes_median',    'bayes_median_uniform',  'random', 'halton'
    'rp',              'rp_four_distributions', 'search', 'case'
    'panel_exact',     'panel_blocks_exact',    'search', 'case'
    'panel_simulated', 'panel_simulated',       'random', 'case'
    'mnl_plus_panel',  'mnl_plus_panel',        'search', 'case'};
E = cell(1, size(ev, 1));
for i = 1:size(ev, 1)
    try
        c = caseOf(ev{i, 2});
        d = t1Design(c, ev{i, 3});
        opts = struct();
        if strcmp(ev{i, 4}, 'case'), opts = c.evaluate; end
        if ~isempty(ev{i, 4}), opts.DrawType = 'halton'; end
        E{i} = t1Eval(ev{i, 1}, [ev{i, 2} ', design ' ev{i, 3}], c.spec, unarr(d.values), unarr(d.blocks), opts);
    catch err
        E{i} = struct('name', ev{i, 1}, 'dumpFailed', [err.identifier ': ' err.message]);
    end
    fprintf('REF t1 selftest evaluate %-18s %s\n', ev{i, 1}, t1State(E{i}));
end
S.evaluate = E;

% ---- dce_check
ni = taskOf('t26');
ni = ni.gold;
ni.model.utility.sq = ['asc_sq + ' ni.model.utility.sq];
ni.model.priors.asc_sq = 0.5;
pc = pilot;
pc.model.priors.b_cost = 0.05;
ck = {'pilot', pilot; 'labelled', getfield(caseOf('task_t08_labelled'), 'spec'); 'dummy_base', getfield(caseOf('task_t02_dummy_base'), 'spec'); ...
    'not_identified', ni; 'positive_cost', pc}; %#ok<GFLD>
K = cell(1, size(ck, 1));
for i = 1:size(ck, 1)
    try
        K{i} = struct('name', ck{i, 1});
        K{i}.spec = ck{i, 2};
        K{i}.check = checkOut(dce_check(ck{i, 2}));
    catch err
        K{i} = struct('name', ck{i, 1}, 'dumpFailed', [err.identifier ': ' err.message]);
    end
    fprintf('REF t1 selftest check    %-18s %s\n', ck{i, 1}, t1State(K{i}));
end
S.check = K;

% ---- small searches
dz = {
    'pilot',       'example_pilot',        struct('Restarts', 2, 'Kicks', 6), {}
    'pilot_seed7', 'example_pilot',        struct('Restarts', 2, 'Kicks', 6, 'Seed', 7), {}
    'constraints', 'task_t06_constraints', struct('Restarts', 2, 'Kicks', 6), {}
    'maxprob',     'task_t19_maxprob',     struct('Restarts', 2, 'Kicks', 6), {}
    'frequency',   'frequency_rules',      struct('Restarts', 2, 'Kicks', 6), {}
    'bayes',       'water_main_bayes',     struct('Restarts', 2, 'Kicks', 6, 'BayesDraws', 32, 'EvalBayesDraws', 256, 'DrawType', 'halton'), {}
    'panel',       'panel_blocks_exact',   struct('Restarts', 2, 'Kicks', 4, 'DrawType', 'halton', 'PanelIntegration', 'prior', ...
                                                  'EvalRandomDraws', 64, 'EvalPanelRespondents', 100), {'EvalNoiseReps', 0}};
Z = cell(1, size(dz, 1));
for i = 1:size(dz, 1)
    try
        c = caseOf(dz{i, 2});
        a = nv(dz{i, 3});
        t0 = tic;
        r = dce_design(c.spec, 'Verbose', 0, a{:}, dz{i, 4}{:});
        rec = struct('name', dz{i, 1}, 'case', dz{i, 2}, 'options', dz{i, 3}, 'seconds', toc(t0));
        rec.spec = c.spec;
        rec.result = t1Result(r);
        rec.method = '';
        if isstruct(r.search) && isfield(r.search, 'method'), rec.method = r.search.method; end
        rec.Psi = [];
        if isstruct(r.blocking) && isfield(r.blocking, 'Psi'), rec.Psi = r.blocking.Psi; end
        Z{i} = rec;
    catch err
        Z{i} = struct('name', dz{i, 1}, 'dumpFailed', [err.identifier ': ' err.message]);
    end
    fprintf('REF t1 selftest design   %-18s %s\n', dz{i, 1}, t1State(Z{i}));
end
S.design = Z;

% a problem small enough to list every design (dce_selftest, section 4)
try
    spE = struct();
    spE.alternatives = {'a', 'b'};
    spE.rows = 4;
    spE.attributes.x1 = [0 1];
    spE.attributes.x2 = [0 1];
    spE.attributes.x3 = [0 1];
    spE.dominance = false;
    spE.unique = false;
    u = 'b1*x1 + b2*x2 + b3*x3';
    spE.model.utility = struct('a', u, 'b', u);
    spE.model.priors = struct('b1', 0.6, 'b2', -0.4, 'b3', 0.9);
    rE = dce_design(spE, 'Verbose', 0, 'Restarts', 20, 'Kicks', 2);
    rX = dce_design(spE, 'Verbose', 0, 'Method', 'exhaustive');
    S.small = struct('searchDerror', rE.models.Derror, 'exhaustiveDerror', rX.models.Derror);
    S.small.spec = spE;
catch err
    S.small = struct('dumpFailed', [err.identifier ': ' err.message]);
end
fprintf('REF t1 selftest small problem             %s\n', t1State(S.small));

% ---- errors: identifier and message
rP = dce_evaluate(pilot, Vp, 'Blocks', yp, 'Verbose', 0);
bad = Vp;
bad(1, 1) = 999;
u2 = pilot;
u2.model.utility.a = 'b_q*quality + + b_cost*cost';
pr = pilot;
pr.model.priors.b_q = [0.4 0.2];
rj = pilot;
rj.reject = {'a.nosuch == 1'};
fq = pilot;
fq.frequency.cost.exact = [5 5 5];
t22 = taskOf('t22');
ynan = yp(:);
ynan(end) = NaN;
ff = caseOf('full_fraction');
er = {
    'unknown_field',  @() dce_check(setfield(pilot, 'rowz', 12))
    'rows_missing',   @() dce_check(rmfield(pilot, 'rows'))
    'utility',        @() dce_check(u2)
    'priors',         @() dce_check(pr)
    'constraint',     @() dce_check(rj)
    'frequency',      @() dce_check(fq)
    'spec_file',      @() dce_check('no_such_specification.json')
    'unknown_option', @() dce_design(pilot, 'Verbose', 0, 'Restartz', 2)
    'option_value',   @() dce_design(pilot, 'Verbose', 0, 'Restarts', -1)
    'design_levels',  @() dce_evaluate(pilot, bad, 'Verbose', 0)
    'design_columns', @() dce_evaluate(pilot, Vp(:, 1:end - 1), 'Verbose', 0)
    'design_file',    @() dce_evaluate(pilot, 'no_such_design.csv', 'Verbose', 0)
    'design_blocks',  @() dce_evaluate(pilot, Vp, 'Blocks', ynan, 'Verbose', 0)
    'infeasible',     @() dce_design(t22.gold, 'Verbose', 0)
    'not_identified', @() dce_design(ni, 'Verbose', 0)
    'full_rows',      @() dce_design(ff.spec, 'Verbose', 0)
    'block_B',        @() dce_block(Vp, 100, 'Verbose', false)
    'simulate_cost',  @() dce_simulate(rP, 'Cost', 'b_nosuch', 'Verbose', 0)
    'ngd_file',       @() dce_readngd('no_such_design.ngd')
    'export_format',  @() dce_export(rP, tmp, 'Formats', {'doc'}, 'Verbose', false)}; %#ok<SFLD>
R = cell(1, size(er, 1));
for i = 1:size(er, 1)
    rec = struct('name', er{i, 1}, 'identifier', '', 'message', '');
    f = er{i, 2}; %#ok<NASGU>
    try
        evalc('f()');
    catch err
        rec.identifier = err.identifier;
        rec.message = err.message;
    end
    R{i} = rec;
    fprintf('REF t1 selftest error    %-18s %s\n', er{i, 1}, rec.identifier);
end
S.errors = R;
S.errorSpecs = struct('not_identified', ni, 'infeasible', t22.gold, 'full_rows', ff.spec);

% ---- blocking
try
    [yb, ob] = dce_block(Vp, 3, 'Verbose', false);
    [~, oe] = dce_block(Vp, 3, 'Evaluate', yp, 'Verbose', false);
    y0 = repelem((1:3)', 4);
    [~, o0] = dce_block(Vp, 3, 'Evaluate', y0, 'Verbose', false);
    S.block = struct('values', arr(Vp), 'search', t1Block(yb, ob), 'ofDesign', t1Block(yp, oe), 'inRowOrder', t1Block(y0, o0));
catch err
    S.block = struct('dumpFailed', [err.identifier ': ' err.message]);
end
fprintf('REF t1 selftest blocking                  %s\n', t1State(S.block));

% ---- full factorial and orthogonal design
try
    t17 = taskOf('t17');
    rF = dce_design(t17.gold, 'Verbose', 0);
    S.full = struct('values', arr(rF.design{:, 3:end}), 'rows', rF.rows, 'Derror', rF.models(1).Derror, 'construction', rF.search.construction);
    S.full.spec = t17.gold;
    t16 = taskOf('t16');
    rO = dce_design(t16.gold, 'Verbose', 0);
    S.orthogonal = struct('rows', rO.rows, 'construction', rO.search.construction, 'blocks', max(rO.blocks));
    S.orthogonal.spec = t16.gold;
catch err
    S.full = struct('dumpFailed', [err.identifier ': ' err.message]);
end
fprintf('REF t1 selftest full, orthogonal          %s\n', t1State(S.full));

% ---- the Ngene translator and a synthetic .ngd file
nl = newline;
script = ['design' nl ';alts = alt1, alt2' nl ';rows = 6' nl ';block = 2' nl ';eff = (mnl, d)' nl ';model:' nl ...
    'U(alt1) = b_price[-0.05] * price[10,20,30] + b_time[-0.1] * time[5,10] /' nl 'U(alt2) = b_price * price + b_time * time' nl '$' nl];
ng = {'task', getfield(taskOf('t11'), 'ngene'); 'small', script; ...
    'unknown_property', strrep(script, ';block = 2', [';block = 2' nl ';foo = 1']); 'no_rows', strrep(script, [';rows = 6' nl], '')}; %#ok<GFLD>
N = cell(1, size(ng, 1));
for i = 1:size(ng, 1)
    rec = struct('name', ng{i, 1}, 'script', ng{i, 2}, 'identifier', '', 'message', '');
    rec.spec = [];
    try
        f = fullfile(tmp, [ng{i, 1} '.ngs']);
        o2Write(f, ng{i, 2});
        g = dce_ngene(f);
        if isfield(g, 'source'), g = rmfield(g, 'source'); end
        rec.spec = g;
    catch err
        rec.identifier = err.identifier;
        rec.message = err.message;
    end
    N{i} = rec;
    fprintf('REF t1 selftest ngene    %-18s %s\n', ng{i, 1}, rec.identifier);
end
S.ngene = N;
try
    tb = sprintf('\t');
    rows = [1 1 10 5 30 10 1; 1 2 20 10 10 5 1; 1 3 30 5 20 10 1; 1 4 10 10 20 5 2; 1 5 20 5 30 10 2; 1 6 30 10 10 5 2; ...
        2 1 30 10 10 5 1; 2 2 10 5 20 10 1; 2 3 20 10 30 5 1; 2 4 20 5 10 10 2; 2 5 30 5 20 10 2; 2 6 10 10 30 5 2];
    txt = strjoin({'Design', 'Choice situation', 'alt1.price', 'alt1.time', 'alt2.price', 'alt2.time', 'Block'}, tb);
    for i = 1:size(rows, 1)
        txt = [txt char([13 10]) strjoin(arrayfun(@(v) sprintf('%d', v), rows(i, :), 'UniformOutput', false), tb)]; %#ok<AGROW>
    end
    txt = [txt char([13 10]) '||||||||||' char([13 10]) strrep(script, nl, char([13 10]))];
    f = fullfile(tmp, 'synthetic.ngd');
    o2Write(f, txt);
    [d1, sc] = dce_readngd(f);
    d2 = dce_readngd(f, 2);
    r1 = dce_evaluate(f, d1, 'Verbose', 0);
    r2 = dce_evaluate(dce_ngene(f), d2, 'Verbose', 0);
    q = struct('text', txt, 'first', arr(d1{:, :}), 'second', arr(d2{:, :}));
    q.script = sc;
    q.names = d1.Properties.VariableNames;
    q.Derror = arr([r1.models(1).Derror r2.models(1).Derror]);
    q.violations = arr([size(r1.checks.violations, 1) size(r2.checks.violations, 1)]);
    S.ngd = q;
catch err
    S.ngd = struct('dumpFailed', [err.identifier ': ' err.message]);
end
fprintf('REF t1 selftest ngd                       %s\n', t1State(S.ngd));

% ---- simulation of the survey
try
    [~, out] = evalc('dce_simulate(rP, ''Respondents'', 300, ''Replications'', 100, ''Cost'', ''b_cost'', ''Verbose'', 0)');
    S.simulate = struct('respondents', out.respondents, 'replications', out.replications);
    S.simulate.parameters = reshape(num2cell(table2struct(out.parameters)), 1, []);
    S.simulate.wtp = reshape(num2cell(table2struct(out.wtp)), 1, []);
catch err
    S.simulate = struct('dumpFailed', [err.identifier ': ' err.message]);
end
fprintf('REF t1 selftest simulation                %s\n', t1State(S.simulate));

% ---- a reference file as make_ai_refs saves it (ref_<id>.mat), for the reader of the Python checker
matDir = fullfile(folder, 'mat');
if ~isfolder(matDir), mkdir(matDir); end
crit = [0.125 0.0625 + 1e-9];
seconds = 12.5;
critAlt = [0.25 1 / 3];
save(fullfile(matDir, 'ref_sample.mat'), 'crit', 'seconds');
save(fullfile(matDir, 'ref_sample.mat'), 'critAlt', '-append');
V = rF.design{:, 3:end};
save(fullfile(matDir, 'ref_sample_full.mat'), 'V');
S.matSample = struct('crit', arr(crit), 'critAlt', arr(critAlt), 'seconds', seconds, 'V', arr(V));
writeJson(fullfile(folder, 'selftest.json'), S, true);
end

function s = t1State(rec)
s = 'ok';
if isfield(rec, 'dumpFailed'), s = ['FAILED  ' rec.dumpFailed]; end
end

function d = t1Design(c, tag)
ds = aslist(c.designs);
d = ds{cellfun(@(q) strcmp(q.tag, tag), ds)};
end

function rec = t1Eval(name, about, spec, V, y, opts)
a = nv(opts);
b = {};
if ~isempty(y), b = {'Blocks', y}; end
r = dce_evaluate(spec, V, 'Verbose', 0, 'EvalNoiseReps', 0, b{:}, a{:});
rec = struct('name', name, 'about', about, 'options', opts);
rec.spec = spec;
rec.values = arr(V);
rec.blocks = arr(y);
rec.result = t1Result(r);
end

function s = t1Block(y, o)
s = struct('y', arr(y), 'Psi', o.Psi, 'h', o.h, 'hmax', o.hmax, 'PsiWithin', o.PsiWithin, 'PsiBound', o.PsiBound);
end

function s = t1Result(r)
% What the self-test compares: the values of a result, without the matrices that only repeat them.
s = struct('specHash', r.specHash, 'rows', r.rows, 'objective', r.objective, 'criterion', r.criterion);
s.columns = reshape(r.columns, 1, []);
for f = {'blocks', 'weights', 'probabilities', 'meanShare', 'maxProbability', 'levelCounts', 'correlations'}
    s.(f{1}) = arr(r.(f{1}));
end
s.values = arr(r.design{:, 3:end});
ch = r.checks;
q = struct('constraintsOK', ch.constraintsOK, 'frequenciesOK', ch.frequenciesOK, 'identified', ch.identified);
q.violations = arr(ch.violations);
q.duplicateTasks = arr(ch.duplicateTasks);
q.violationRules = reshape(ch.violationRules, 1, []);
s.checks = q;
s.models = cell(1, numel(r.models));
for m = 1:numel(r.models)
    mm = r.models(m);
    q = struct('name', mm.name, 'type', mm.type, 'method', mm.method, 'stat', mm.stat, 'identified', mm.identified, ...
        'DerrorFixed', mm.DerrorFixed, 'AerrorFixed', mm.AerrorFixed, 'Derror', mm.Derror, 'Aerror', mm.Aerror, 'criterion', mm.criterion);
    q.parameters = reshape(mm.parameters, 1, []);
    for f = {'prior', 'inCriterion', 'se', 'Sestimate'}
        q.(f{1}) = arr(mm.(f{1}));
    end
    q.bayes = mm.bayes;
    s.models{m} = q;
end
s.sampleSize = {};
if isstruct(r.sampleSize) && ~isempty(r.sampleSize), s.sampleSize = reshape(num2cell(r.sampleSize), 1, []); end
s.notes = reshape(r.notes, 1, []);
s.advice = adviceOut(r.advice);
end

% =============================================================================
% Work package M7-C of the Python port: the noise figure of a simulated panel criterion
% (dd_evalnoise) and the estimation of the mixed logit in dce_simulate (dd_mxlsetup,
% dd_mxlloglik, dd_mxlfit). Tests: python/tests/test_m7c_*.py
function refM7c(here, p)
%REFM7C Reference numbers of work package M7-C, folder <Out>/m7c.
%   draws.json     the draws of the repetitions of the evaluations listed in
%                  tests/reference/m7c/specs.json (made by make_specs.py): Sobol points,
%                  which Python cannot make itself
%   noise.json     evaluations of panel models with Halton draws (exact in Python), with the
%                  report and the advice, and the values of two cases over many seeds with the
%                  default integration (compared statistically)
%   mxl.json       the estimator: data sets with their choices, the log-likelihood, its gradient
%                  and the outer product of the scores at several points, and fits
%   simulate.json  whole runs of dce_simulate with the mixed logit: with coefficients whose
%                  random numbers Python can reproduce (uniform, triangular), with the normal
%                  numbers written to the file, and long runs for a statistical comparison;
%                  calls that must fail
%   cli.json       runs of dce_cli, in the format of o2/cli.json
%   Alone: dce_dev_reference('Only', '^m7c', 'Search', false, 'Out', folder), or one part with
%   'Only', 'm7c:mxl' (parts draws, noise, mxl, simulate, cli).
parts = {'draws', 'noise', 'mxl', 'simulate', 'cli'};
on = cellfun(@(q) isempty(p.Only) || ~isempty(regexp(['m7c:' q], p.Only, 'once')), parts);
if ~any(on), return; end
folder = fullfile(p.Out, 'm7c');
if ~isfolder(folder), mkdir(folder); end
made = {@() m7cDraws(here), @() m7cNoise(), @() m7cMxl(), @() m7cSimulate(), @() m7cCli(here)};
for i = find(on)
    t0 = tic;
    out = struct('toolbox', dd_version(), 'matlab', version);
    r = made{i}();
    f = fieldnames(r);
    for k = 1:numel(f), out.(f{k}) = r.(f{k}); end
    writeJson(fullfile(folder, [parts{i} '.json']), out, true);
    fprintf('REF m7c %-9s written, %.1f s\n', parts{i}, toc(t0));
end
end

function out = m7cDraws(here)
% The draws that dd_evalnoise used: dd_measures with the seeds Seed + k * 1000003.
in = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'm7c', 'specs.json')));
list = aslist(in.evaluations);
recs = cell(1, numel(list));
for i = 1:numel(list)
    e = list{i};
    V = unarr(e.values);
    y = unarr(e.blocks);
    y = y(:);
    rec = struct('folder', e.folder, 'id', e.id, 'also', e.also, 'rows', e.rows, 'blocked', e.blocked);
    rec.seeds = e.seed + (1:2) * 1000003;
    rec.draws = cell(1, 2);
    a = nv(e.options);
    for k = 1:2
        [C, ~, ~, ~, ~, DRf, DRe] = p1Setup(e.spec, V, y, [a {'Seed', rec.seeds(k)}]);
        s = struct();
        s.fixed = cell(1, C.M);
        s.bayes = cell(1, C.M);
        for m = find(strcmp({C.model.type}, 'rppanel'))       % only the panel models are evaluated again
            DRf(m).zIS = [];
            DRe(m).zIS = [];
            s.fixed{m} = drawOut(DRf(m));
            if ~strcmp(C.model(m).stat, 'fixed')
                s.bayes{m} = drawOut(DRe(m));
            end
        end
        rec.draws{k} = s;
    end
    recs{i} = rec;
end
out = struct();
out.evaluations = recs;
end

% ---- the noise figure -------------------------------------------------------------------
function [spec, V, y] = m7cNoiseSpec()
% The specification and the design of section 9 of dce_selftest.
spec = struct('alternatives', {{'a', 'b'}}, 'dominance', false);
spec.attributes = struct('x', [0 1 2], 'p', [1 2 3]);
spec.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p'), ...
    'priors', struct('bx', 0.5, 'bp', -0.4), 'random', struct('bx', 'normal(0.4)'));
V = [0 1 2 3; 1 2 0 1; 2 3 1 2; 0 2 1 1; 2 1 0 3; 1 3 2 2; 0 3 2 1; 1 1 0 2; 2 2 1 3; 0 2 2 3; 1 3 0 1; 2 1 1 2];
y = kron((1:3)', ones(4, 1));
end

function out = m7cNoise()
[n, V, y] = m7cNoiseSpec();
H = {'DrawType', 'halton', 'PanelIntegration', 'prior', 'EvalRandomDraws', 200};
runs = {};
runs{end + 1} = {'default', n, V, y, H};
runs{end + 1} = {'four', n, V, y, [H {'EvalNoiseReps', 4}]};
runs{end + 1} = {'one', n, V, y, [H {'EvalNoiseReps', 1, 'Seed', 5}]};
runs{end + 1} = {'off', n, V, y, [H {'EvalNoiseReps', 0}]};
runs{end + 1} = {'simulated', n, V, y, [H {'PanelExactMax', 1, 'EvalPanelRespondents', 150}]};
b = n;
b.model.priors.bx = 'N(0.5,0.2)';
runs{end + 1} = {'bayes', b, V, y, [H {'PanelBayesDraws', 4, 'EvalNoiseReps', 3}]};
b.model.stat = 'median';
b.criterion = 'a';
runs{end + 1} = {'bayes_median_a', b, V, y, [H {'PanelBayesDraws', 5}]};
a = n;
a.criterion = 'a';
runs{end + 1} = {'criterion_a', a, V, y, H};
q = rmfield(n, 'model');
q.models = {struct('name', 'MNL', 'type', 'mnl', 'utility', n.model.utility, 'priors', n.model.priors), setfield(n.model, 'name', 'MXL')}; %#ok<SFLD>
runs{end + 1} = {'two_models', q, V, y, H};
q.models{3} = q.models{2};
q.models{3}.name = 'MXL2';
q.models{3}.random = struct('bx', 'uniform(0.8)', 'bp', '-lognormal(0.3)');
q.models{3}.priors.bp = log(0.4);
runs{end + 1} = {'three_models', q, V, y, H};
runs{end + 1} = {'no_blocks', n, V(1:6, :), [], [H {'EvalNoiseReps', 2}]};
% a design whose model is not identified: the two regressors move together, so no repetitions
u = n;
Vu = V;
Vu(:, [2 4]) = Vu(:, [1 3]) + 1;
runs{end + 1} = {'not_identified', u, Vu, y, H};
% a repetition that is not finite (two simulated respondents), section 14 of dce_selftest, U13
f = struct('alternatives', {{'a', 'b'}}, 'rows', 3, 'balance', 'none', 'dominance', false);
f.attributes.x = [0 1 2];
f.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x', 'b', 'bx*x'), 'priors', struct('bx', 0.6), 'random', struct('bx', 'normal(0.5)'));
Vf = [0 2; 2 1; 1 0];
found = 0;
for seed = 1:60
    af = [H {'PanelExactMax', 1, 'EvalPanelRespondents', 2, 'EvalNoiseReps', 3, 'Seed', seed}];
    r = dce_evaluate(f, Vf, 'Verbose', 0, af{:});
    pg = r.models.panelIntegration;
    if ~isempty(pg.repetitions) && any(~isfinite(pg.repetitions.criterion)) && any(isfinite(pg.repetitions.criterion(2:end)))
        found = found + 1;
        runs{end + 1} = {sprintf('not_finite_%d', found), f, Vf, [], af}; %#ok<AGROW>
        if found == 2, break; end
    end
end
recs = cell(1, numel(runs));
for i = 1:numel(runs)
    q = runs{i};
    ea = q{5};
    if ~isempty(q{4}), ea = [{'Blocks', q{4}} ea]; end %#ok<AGROW>
    r = dce_evaluate(q{2}, q{3}, 'Verbose', 0, ea{:});
    w = struct('id', q{1});
    w.spec = q{2};
    w.values = arr(q{3});
    w.blocks = arr(q{4});
    w.options = simPairs(q{5});
    w.result = resultOut(r);
    w.evaluationOptions = r.evaluationOptions;
    w.report = dce_report(r);
    recs{i} = w;
end
out = struct();
out.runs = recs;
% the spread over the seeds with the default integration (importance sampling, Sobol draws)
S = {{'listed', n, {}}, {'simulated', n, {'PanelExactMax', 1, 'EvalPanelRespondents', 500}}, {'bayes', b, {'PanelBayesDraws', 4, 'EvalPanelDraws', 32, 'EvalRandomDraws', 200}}};
recs = cell(1, numel(S));
for i = 1:numel(S)
    q = S{i};
    w = struct('id', q{1});
    w.spec = q{2};
    w.values = arr(V);
    w.blocks = arr(y);
    w.options = simPairs(q{3});
    seeds = 101:140;
    v = zeros(numel(seeds), 2);
    for k = 1:numel(seeds)
        r = dce_evaluate(q{2}, V, 'Blocks', y, 'Verbose', 0, 'EvalNoiseReps', 0, 'Seed', seeds(k), q{3}{:});
        v(k, :) = [r.models.Derror r.models.DerrorFixed];
    end
    w.seeds = arr(seeds);
    w.Derror = arr(v(:, 1));
    w.DerrorFixed = arr(v(:, 2));
    r = dce_evaluate(q{2}, V, 'Blocks', y, 'Verbose', 0, 'EvalNoiseReps', 11, q{3}{:});
    w.se11 = r.models.panelIntegration.se;
    recs{i} = w;
end
out.seeds = recs;
end

% ---- the estimator ------------------------------------------------------------------------
function [s, V, y] = m7cSurvey(random, type)
% The specification of section 10 of dce_selftest (three blocks of six tasks, a status quo) with
% the random coefficients given, and its design.
s = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 18, 'blocks', 3, 'balance', 'none', 'dominance', false);
s.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
s.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
s.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
um = 'b_q*quality + b_acc*access + b_cost*cost';
s.model = struct('type', type, 'utility', struct('a', um, 'b', um, 'sq', 'asc_sq'), ...
    'priors', struct('b_q', 0.6, 'b_acc', 0.5, 'b_cost', -0.04, 'asc_sq', 0.3), 'random', random);
rs = RandStream('mt19937ar', 'Seed', 10);
V = [randi(rs, 3, 18, 1) - 1, randi(rs, 2, 18, 1) - 1, 10 * randi(rs, 4, 18, 1), randi(rs, 3, 18, 1) - 1, randi(rs, 2, 18, 1) - 1, 10 * randi(rs, 4, 18, 1)];
y = repelem((1:3)', 6);
end

function [s, V, y] = m7cFour(type)
% Four distributions, two blocks of 7 and 5 tasks (section 10 of dce_selftest).
s = struct('alternatives', {{'a', 'b', 'sq'}}, 'rows', 12, 'blocks', 2, 'balance', 'none', 'dominance', false);
s.attributes = struct('x', [0 1 2], 'q', [0 1], 'cost', [1 2 3]);
ux = 'b_x*x + b_q*q + b_c*cost';
s.model = struct('type', type, 'utility', struct('a', ux, 'b', ux, 'sq', 'asc'), ...
    'priors', struct('b_x', 0.5, 'b_q', 0.4, 'b_c', log(0.6), 'asc', 0.3), ...
    'random', struct('b_x', 'normal(0.4)', 'b_q', 'uniform(0.5)', 'b_c', '-lognormal(0.5)', 'asc', 'triangular(0.6)'));
rs = RandStream('mt19937ar', 'Seed', 3);
V = [randi(rs, 3, 12, 1) - 1, randi(rs, 2, 12, 1) - 1, randi(rs, 3, 12, 1), randi(rs, 3, 12, 1) - 1, randi(rs, 2, 12, 1) - 1, randi(rs, 3, 12, 1)];
y = repelem([1; 2], [7; 5]);
end

function out = m7cMxl()
nrm = struct('b_q', 'normal(0.8)', 'b_acc', 'normal(1.0)');
weak = struct('b_q', 'normal(0.3)', 'b_acc', 'normal(0.4)');
recs = {};
[s, V, y] = m7cFour('rppanel');
recs{end + 1} = m7cSet('panel_four', s, V, y, [21 13], 64, 4, 'halton', 1, 0);
recs{end + 1} = m7cSet('panel_four_sobol', s, V, y, [21 13], 64, 4, 'sobol', 1, 0);
recs{end + 1} = m7cSet('panel_four_large', s, V, y, [700 700], 1000, [], 'halton', 1, 0);
[s, V, y] = m7cFour('rp');
recs{end + 1} = m7cSet('rp_four', s, V, y, [60 50], 200, [], 'halton', 1, 0);
recs{end + 1} = m7cSet('rp_four_large', s, V, y, [30000 30000], 1000, [], 'halton', 1, 0);
[s, V, y] = m7cSurvey(nrm, 'rppanel');
recs{end + 1} = m7cSet('panel_two', s, V, y, [100 100 100], 250, [], 'halton', 2, 0);
recs{end + 1} = m7cSet('panel_two_sobol', s, V, y, [110 110 110], 250, [], 'sobol', 1, 0);
[s, V, y] = m7cSurvey(weak, 'rppanel');
recs{end + 1} = m7cSet('panel_weak', s, V, y, [10 10 10], 200, [], 'halton', 12, 0);
[s, V, y] = m7cSurvey(nrm, 'rp');
recs{end + 1} = m7cSet('rp_two', s, V, y, [700 700 700], 500, [], 'halton', 3, 0);
recs{end + 1} = m7cSet('rp_few', s, V, y, [14 13 13], 200, [], 'halton', 12, 0);
% a price in thousands: the parameters are scaled by the size of their regressors
[s, V, y] = m7cSurvey(nrm, 'rppanel');
s.attributes.cost = 1000 * s.attributes.cost;
s.altLevels.a.cost = 1000 * s.altLevels.a.cost;
s.altLevels.b.cost = 1000 * s.altLevels.b.cost;
s.model.priors.b_cost = -0.04 / 1000;
V(:, [3 6]) = 1000 * V(:, [3 6]);
recs{end + 1} = m7cSet('panel_units', s, V, y, [60 60 60], 200, [], 'halton', 1, 0);
% no random coefficient: a panel that is a multinomial logit
[s, V, y] = m7cSurvey(struct('b_q', 'fixed', 'b_acc', 'fixed'), 'rppanel');
recs{end + 1} = m7cSet('panel_none', s, V, y, [70 65 65], 50, [], 'halton', 1, 0);
% one respondent per block: separated samples and estimates that run away
[s, V, y] = m7cSurvey(nrm, 'rppanel');
recs{end + 1} = m7cSet('panel_tiny', s, V, y, [2 1 1], 100, [], 'halton', 12, 0);
s.model.type = 'rp';
recs{end + 1} = m7cSet('rp_tiny', s, V, y, [2 2 2], 64, [], 'halton', 12, 0);
[s, V, y] = m7cFour('rppanel');
recs{end + 1} = m7cSet('panel_four_tiny', s, V, y, [2 2], 64, [], 'halton', 12, 0);
out = struct();
out.sets = recs;
end

function w = m7cSet(id, spec, V, y, nPer, nDraws, nSets, method, nRep, m0)
% One problem: nRep samples of choices at the true values, the likelihood at three points for
% the first sample, and the fits of all samples from the true values (and of the first one from
% three other starts).
nPer = nPer(:);
C = dd_compile(spec, true, accumarray(y, 1));
m = m0 + 1;
Mm = C.model(m);
X = dd_X(Mm, dd_tolevels(C, V, 'The design'));
K = dd_mxlsetup(C, m, X, y, nPer, nDraws, 1, method, nSets);
w = struct('id', id, 'draws', nDraws, 'sets', K.sets, 'method', method);
w.spec = spec;
w.values = arr(V);
w.blocks = arr(y);
w.nPer = arr(nPer);
w.nSets = nSets;
if strcmp(method, 'sobol'), w.eta = arr(K.eta); end
w.etaSum = arr(sum(K.eta, [2 3]));
panel = strcmp(Mm.type, 'rppanel');
rs = RandStream('mt19937ar', 'Seed', 77);
th0 = [Mm.b0; Mm.s0(Mm.ridx)];
w.samples = cell(1, nRep);
for r = 1:nRep
    [cnt, chosen] = simChoices(Mm, X, y, nPer, rs, false);
    q = struct();
    if panel
        Y = chosen;
        q.chosen = cellfun(@arr, chosen, 'UniformOutput', false);
    else
        Y = cnt;
    end
    q.cnt = arr(cnt);
    if r == 1
        pts = [th0, th0 .* (1 + 0.15 * cos(1:Mm.Pt)'), [th0(1:Mm.P) * 0.5; 0 * th0(Mm.P + 1:end)]];
        q.points = cell(1, size(pts, 2));
        for k = 1:size(pts, 2)
            [ll, g, B, ess] = dd_mxlloglik(Mm, K, Y, pts(:, k));
            z = struct('ll', ll, 'ess', ess);
            z.th = arr(pts(:, k));
            z.g = arr(g);
            z.Bh = arr(B);
            if panel
                W = cellfun(@(c) 1 + mod(1:size(c, 2), 3), Y, 'UniformOutput', false);      % 1, 2, 3, 1, ... times each respondent
                [z.llW, g, B, z.essW] = dd_mxlloglik(Mm, K, Y, pts(:, k), W);
                z.gW = arr(g);
                z.BhW = arr(B);
            end
            q.points{k} = z;
        end
    end
    starts = {'truth', th0};
    if r == 1
        bad = th0;
        bad(1) = NaN;
        starts = [starts; {'zero', [Mm.b0; zeros(Mm.Pr, 1)]}; {'far', [0 * Mm.b0; 3 * th0(Mm.P + 1:end)]}; {'nan', bad}];
    end
    q.fits = cell(1, size(starts, 1));
    for k = 1:size(starts, 1)
        t0 = tic;
        [th, Vc, ok, info] = dd_mxlfit(Mm, K, Y, starts{k, 2});
        f = struct('start', starts{k, 1}, 'ok', ok, 'reason', info.reason, 'loglik', info.loglik, 'iterations', info.iterations, ...
            'evaluations', info.evaluations, 'ess', info.ess, 'seconds', toc(t0));
        f.th0 = arr(starts{k, 2});
        f.th = arr(th);
        f.V = arr(Vc);
        q.fits{k} = f;
    end
    w.samples{r} = q;
end
fprintf('REF m7c mxl %-18s %d samples\n', id, nRep);
end

% ---- dce_simulate -------------------------------------------------------------------------
function out = m7cSimulate()
H = {'DrawType', 'halton', 'PanelIntegration', 'prior', 'EvalRandomDraws', 128, 'EvalPanelRespondents', 200};
ut = struct('b_q', 'uniform(1.2)', 'b_acc', 'triangular(1.8)');
[su, V, y] = m7cSurvey(ut, 'rppanel');
runs = {};
X = {'Estimate', 'mxl'};
runs{end + 1} = simRun('panel', 'uniform and triangular coefficients, Cost', su, V, y, H, [X {'Respondents', 150, 'Replications', 6, 'Draws', 200, 'Cost', 'b_cost'}]);
runs{end + 1} = simRun('panel_mnl_start', 'auto, started from the multinomial logit, default number of draws, Data', su, V, y, H, ...
    {'Estimate', 'auto', 'StartValues', 'mnl', 'Respondents', 130, 'Replications', 3, 'Seed', 4, 'Data', true}, 0, true);
runs{end + 1} = simRun('panel_default_n', 'the number of respondents that the design needs', su, V, y, H, [X {'Replications', 2, 'Draws', 64}]);
sr = m7cSurvey(ut, 'rp');
runs{end + 1} = simRun('rp', 'cross-sectional', sr, V, y, H, [X {'Respondents', 2500, 'Replications', 4, 'Cost', 'b_cost', 'Parallel', false}]);
runs{end + 1} = simRun('rp_few', 'cross-sectional with few respondents: replications that fail', sr, V, y, H, [X {'Respondents', 40, 'Replications', 12, 'Draws', 100, 'Data', true}], 0, true);
runs{end + 1} = simRun('rp_failures', 'one respondent per block: most replications fail', sr, V, y, H, [X {'Respondents', 3, 'Replications', 14, 'Draws', 64, 'Cost', 'b_cost'}]);
runs{end + 1} = simRun('panel_failures', 'the same for the panel', su, V, y, H, [X {'Respondents', 3, 'Replications', 14, 'Draws', 64, 'StartValues', 'mnl'}]);
sw = m7cSurvey(struct('b_q', 'uniform(0.4)', 'b_acc', 'triangular(0.7)'), 'rppanel');
runs{end + 1} = simRun('panel_weak', 'weak heterogeneity and few respondents: spreads at zero', sw, V, y, H, [X {'Respondents', 31, 'Replications', 12, 'Draws', 200, 'Seed', 3, 'StartValues', 'mnl'}]);
st = m7cSurvey(struct('b_q', 'uniform(0.6)', 'b_acc', 'uniform(1.0)'), 'rppanel');
st.model.priors.b_cost = -0.06;
runs{end + 1} = simRun('panel_truth', 'Truth with other values and another distribution', su, V, y, H, [X {'Respondents', 200, 'Replications', 3, 'Draws', 150, 'Truth', st, 'Cost', 'b_cost'}]);
s2 = rmfield(su, 'model');
m1 = rmfield(su.model, 'random');
m1.type = 'mnl';
m1.name = 'MNL';
s2.models = {m1, setfield(su.model, 'name', 'MXL'), setfield(sr.model, 'name', 'RP')}; %#ok<SFLD>
runs{end + 1} = simRun('model_name', 'Model by its name, auto', s2, V, y, H, {'Estimate', 'auto', 'Model', 'MXL', 'Respondents', 90, 'Replications', 2, 'Draws', 100});
runs{end + 1} = simRun('model_number', 'Model by its number', s2, V, y, H, [X {'Model', 3, 'Respondents', 900, 'Replications', 2, 'Draws', 100}]);
runs{end + 1} = simRun('auto_mnl', 'auto on a multinomial logit', s2, V, y, H, {'Estimate', 'auto', 'Respondents', 90, 'Replications', 3, 'Draws', 100});
runs{end + 1} = simRun('mnl_on_mixed', 'the multinomial logit on the choices of a panel mixed logit', su, V, y, H, {'Estimate', 'mnl', 'Respondents', 90, 'Replications', 3});
sd = su;
sd.panelUnit = 'design';
runs{end + 1} = simRun('unit_design', 'every respondent answers all rows', sd, V, y, [H {'PanelExactMax', 100}], [X {'Respondents', 61, 'Replications', 2, 'Draws', 200}]);
sz = m7cSurvey(struct('b_q', 'fixed', 'b_acc', 'fixed'), 'rppanel');
runs{end + 1} = simRun('no_random', 'a panel model without random coefficients', sz, V, y, H, [X {'Respondents', 200, 'Replications', 3, 'Draws', 50}]);
[sf, Vf, yf] = m7cFour('rppanel');
runs{end + 1} = simRun('four_replayed', 'four distributions: the random numbers are in the file', sf, Vf, yf, H, [X {'Respondents', 120, 'Replications', 3, 'Draws', 300}], 3);
sq = m7cFour('rp');
runs{end + 1} = simRun('rp_four_replayed', 'the same, cross-sectional, started from the multinomial logit', sq, Vf, yf, H, [X {'Respondents', 400, 'Replications', 2, 'Draws', 300, 'StartValues', 'mnl'}], 2);
sn = m7cSurvey(struct('b_q', 'normal(0.8)', 'b_acc', 'normal(1.0)'), 'rppanel');
runs{end + 1} = simRun('two_replayed', 'two normal coefficients, started from the multinomial logit', sn, V, y, H, [X {'Respondents', 110, 'Replications', 3, 'Draws', 250, 'StartValues', 'mnl', 'Cost', 'b_cost'}], 3);
recs = cell(1, numel(runs));
for i = 1:numel(runs)
    recs{i} = m7cSimOne(runs{i}, true);
    fprintf('REF m7c simulate %s\n', runs{i}.id);
end
out = struct();
out.runs = recs;
% ---- long runs with the defaults (Sobol draws, importance sampling), for a statistical comparison
sm = sn;
sl = m7cSurvey(struct('b_q', 'normal(0.3)', 'b_acc', 'normal(0.4)'), 'rppanel');
sx = m7cSurvey(struct('b_q', 'normal(1.2)', 'b_acc', 'normal(1.5)'), 'rp');
L = {simRun('stat_panel', 'two normal coefficients, 300 respondents', sm, V, y, {}, [X {'Respondents', 300, 'Replications', 200, 'Draws', 500, 'Cost', 'b_cost', 'Seed', 4}]), ...
    simRun('stat_weak', 'weak heterogeneity, 60 respondents', sl, V, y, {}, [X {'Respondents', 60, 'Replications', 200, 'Draws', 300, 'Seed', 5}]), ...
    simRun('stat_rp', 'cross-sectional, 3000 respondents', sx, V, y, {}, [X {'Respondents', 3000, 'Replications', 200, 'Draws', 500, 'Seed', 6}]), ...
    simRun('stat_four', 'four distributions, 600 respondents', sf, Vf, yf, {}, [X {'Respondents', 600, 'Replications', 100, 'Draws', 1000, 'Seed', 7}])};
recs = cell(1, numel(L));
for i = 1:numel(L)
    recs{i} = m7cSimOne(L{i}, false);
    fprintf('REF m7c simulate %s, %.1f s in the estimation\n', L{i}.id, recs{i}.out.estimation.seconds);
end
out.long = recs;
% ---- calls that must fail
sMn = su;
sMn.model = rmfield(su.model, 'random');
sMn.model.type = 'mnl';
sc = su;
sc.model.random = struct('b_q', 'normal(0.8)', 'b_cost', 'normal(0.01)');
same = s2;
same.models{3}.name = 'MXL';
E = {{'estimate_word', su, {'Estimate', 'probit'}}, {'estimate_number', su, {'Estimate', 1}}, {'estimate_mnl', sMn, {'Estimate', 'mxl'}}, ...
    {'estimate_mnl_named', s2, {'Estimate', 'mxl', 'Model', 1}}, {'draws_alone', su, {'Draws', 200}}, {'start_alone', su, {'StartValues', 'mnl'}}, ...
    {'start_alone_mnl', su, {'Estimate', 'mnl', 'StartValues', 'truth'}}, {'draws_few', su, {'Estimate', 'mxl', 'Draws', 8}}, ...
    {'draws_text', su, {'Estimate', 'mxl', 'Draws', 'many'}}, {'draws_fraction', su, {'Estimate', 'auto', 'Draws', 100.5}}, {'draws_inf', su, {'Estimate', 'mxl', 'Draws', Inf}}, ...
    {'start_word', su, {'Estimate', 'mxl', 'StartValues', 'zero'}}, {'parallel_word', su, {'Estimate', 'mxl', 'Parallel', 'yes'}}, ...
    {'parallel_word_mnl', su, {'Parallel', 'yes'}}, {'cost_random', sc, {'Estimate', 'mxl', 'Cost', 'b_cost'}}, ...
    {'model_twice', same, {'Estimate', 'mxl', 'Model', 'MXL'}}, {'order_estimate_model', s2, {'Estimate', 'mxl', 'Model', 9}}, ...
    {'order_mxl_respondents', sMn, {'Estimate', 'mxl', 'Respondents', 0}}, {'order_start_draws', su, {'Estimate', 'mxl', 'StartValues', 'zero', 'Draws', 8}}, ...
    {'truth_type', su, {'Estimate', 'mxl', 'Truth', sr}}};
recs = cell(1, numel(E));
for i = 1:numel(E)
    q = E{i};
    rec = struct('id', q{1}, 'identifier', '', 'message', '');
    rec.spec = q{2};
    rec.values = arr(V);
    rec.blocks = arr(y);
    rec.options = simPairs(q{3});
    a = q{3};
    r = dce_evaluate(q{2}, V, 'Blocks', y, 'Verbose', 0, 'EvalNoiseReps', 0, H{:});
    try
        dce_simulate(r, a{:}, 'Verbose', 0);
    catch err
        rec.identifier = err.identifier;
        rec.message = err.message;
    end
    recs{i} = rec;
end
out.errors = recs;
end

function w = m7cSimOne(run, whole)
% A run of dce_simulate with its output; with nRaw the random numbers that the respondents drew
% (simCopy repeats the choices from the same stream; only these are taken from it).
w = struct('id', run.id, 'about', run.about);
w.spec = run.spec;
w.values = arr(run.V);
w.blocks = arr(run.y);
w.evaluate = simPairs(run.evalArgs);
w.options = simPairs(run.args);
ea = run.evalArgs;
args = run.args; %#ok<NASGU>
r = dce_evaluate(run.spec, run.V, 'Blocks', run.y, 'Verbose', 0, 'EvalNoiseReps', 0, ea{:});
w.result = simResult(r);
out = [];
t0 = tic;
txt = evalc('out = dce_simulate(r, args{:}, ''Verbose'', 1);');
w.seconds = toc(t0);
w.printed = txt;
w.out = simOut(out, run.fullData);
w.out.estimated = out.estimated;
if isfield(out, 'estimation')
    e = out.estimation;
    e.spreadAtZero = simTable(e.spreadAtZero);
    e.estimates = arr(e.estimates);
    e.standardErrors = arr(e.standardErrors);
    w.out.estimation = e;
    w.estimationFields = reshape(fieldnames(out.estimation), 1, []);
end
if whole
    k = simCopy(r, run.args, run.nRaw);
    w.cnt = k.reps.cnt;
    w.raw = k.raw;
end
end

% ---- the command line ------------------------------------------------------------------------
function out = m7cCli(here)
% Runs of dce_cli in the format of o2/cli.json (o2Add, o2Run).
[su, V, y] = m7cSurvey(struct('b_q', 'uniform(1.2)', 'b_acc', 'triangular(1.8)'), 'rppanel');
su.name = 'survey';
vn = {'Task', 'Block', 'a_quality', 'a_access', 'a_cost', 'b_quality', 'b_access', 'b_cost'};
cards = t1Csv(array2table([(1:18)' y V], 'VariableNames', vn));
sm = su;
sm.model = rmfield(su.model, 'random');
sm.model.type = 'mnl';
st = sm;
st.model.priors.b_cost = -0.08;
s2 = rmfield(sm, 'model');
s2.models = {setfield(sm.model, 'name', 'first'), setfield(st.model, 'name', 'second')}; %#ok<SFLD>
[sn, Vn, yn] = m7cNoiseSpec();
sn.name = 'noise';
cn = t1Csv(array2table([(1:12)' yn Vn], 'VariableNames', {'Task', 'Block', 'a_x', 'a_p', 'b_x', 'b_p'}));
sq = rmfield(sn, 'model');
sq.models = {struct('name', 'MNL', 'type', 'mnl', 'utility', sn.model.utility, 'priors', sn.model.priors), setfield(sn.model, 'name', 'MXL')}; %#ok<SFLD>
E = {'Evaluate', '<in>/cards.csv'};
H = {'DrawType', 'halton', 'PanelIntegration', 'prior', 'EvalRandomDraws', 128, 'EvalPanelRespondents', 200};
Z = {'Simulate', true, 'Respondents', 60, 'Replications', 10};
in = {{'cards.csv', cards}};
tr = [in {{'truth.json', jsonencode(st)}}];
nn = {{'cards.csv', cn}};
R = {};
R = o2Add(R, 'noise', 'the noise of a panel criterion', sn, '<out>', [E H], 'inputs', nn);
R = o2Add(R, 'noise_off', 'EvalNoiseReps 0', sn, '<out>', [E H {'EvalNoiseReps', 0}], 'inputs', nn);
R = o2Add(R, 'noise_two_models', 'a model without noise beside one with it, Verbose 2', sq, '<out>', [E H {'EvalNoiseReps', 3, 'Verbose', 2}], 'inputs', nn);
f = struct('alternatives', {{'a', 'b'}}, 'rows', 3, 'balance', 'none', 'dominance', false);
f.attributes.x = [0 1 2];
f.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x', 'b', 'bx*x'), 'priors', struct('bx', 0.6), 'random', struct('bx', 'normal(0.5)'));
bad = 0;
for seed = 1:60
    r = dce_evaluate(f, [0 2; 2 1; 1 0], 'Verbose', 0, H{:}, 'PanelExactMax', 1, 'EvalPanelRespondents', 2, 'EvalNoiseReps', 3, 'Seed', seed);
    g = r.models.panelIntegration.repetitions;
    if ~isempty(g) && any(~isfinite(g.criterion)), bad = seed; break; end
end
R = o2Add(R, 'noise_not_finite', 'a repetition that is not finite', f, '<out>', [E H(1:6) {'PanelExactMax', 1, 'EvalPanelRespondents', 2, 'EvalNoiseReps', 3, 'Seed', bad}], ...
    'inputs', {{'cards.csv', t1Csv(array2table([(1:3)' [0 2; 2 1; 1 0]], 'VariableNames', {'Task', 'a_x', 'b_x'}))}});
R = o2Add(R, 'truth_data_seed', 'Truth, Data and Seed', sm, '<out>', [E Z {'Seed', 7, 'Truth', '<in>/truth.json', 'Data', true}], 'inputs', tr);
R = o2Add(R, 'data_name', 'Data with Name, Data given as 1, a file that exists and Overwrite', sm, '<out>', [E Z {'Data', 1, 'Name', 'other', 'Overwrite', true}], ...
    'inputs', in, 'pre', {{'other_simulated.csv', 'old'}});
R = o2Add(R, 'data_false', 'Data false', sm, '<out>', [E Z {'Data', false}], 'inputs', in);
R = o2Add(R, 'model', 'Model names the model of the simulation', s2, '<out>', [E Z {'Model', 'second'}], 'inputs', in);
R = o2Add(R, 'simmodel', 'SimModel by number, Cost', s2, '<out>', [E Z {'SimModel', 2, 'Cost', 'b_cost'}], 'inputs', in);
R = o2Add(R, 'mxl', 'the mixed logit, Cost', su, '<out>', [E H {'Simulate', true, 'Respondents', 120, 'Replications', 3, 'Estimate', 'mxl', 'Draws', 100, ...
    'StartValues', 'mnl', 'Cost', 'b_cost', 'Seed', 3, 'Parallel', false}], 'inputs', in);
R = o2Add(R, 'mxl_auto_data', 'auto, with Data', su, '<out>', [E H {'Simulate', true, 'Respondents', 20, 'Replications', 4, 'Estimate', 'auto', 'Draws', 64, 'Data', true}], 'inputs', in);
R = o2Add(R, 'fail_model', 'Model without an update or a simulation', s2, '<out>', [E {'Model', 1}], 'inputs', in);
R = o2Add(R, 'fail_model_twice', 'Model next to SimModel', s2, '<out>', [E Z {'Model', 1, 'SimModel', 2}], 'inputs', in);
R = o2Add(R, 'fail_model_same', 'a model that is not there', s2, '<out>', [E Z {'Model', 'third'}], 'inputs', in);
R = o2Add(R, 'fail_truth_without', 'Truth without Simulate', sm, '<out>', [E {'Truth', '<in>/truth.json'}], 'inputs', tr);
R = o2Add(R, 'fail_simmodel_without', 'SimModel without Simulate', s2, '<out>', [E {'SimModel', 1}], 'inputs', in);
R = o2Add(R, 'fail_estimate_without', 'Estimate without Simulate', su, '<out>', [E {'Estimate', 'mxl'}], 'inputs', in);
R = o2Add(R, 'fail_data_value', 'Data that is no true or false', sm, '<out>', [E Z {'Data', 'yes'}], 'inputs', in);
R = o2Add(R, 'fail_data_number', 'Data of 2', sm, '<out>', [E Z {'Data', 2}], 'inputs', in);
R = o2Add(R, 'fail_data_exists', 'the file of the choices exists', sm, '<out>', [E Z {'Data', true, 'Name', 'other'}], 'inputs', in, 'pre', {{'other_simulated.csv', 'old'}});
R = o2Add(R, 'fail_truth_file', 'no such file with the true values', sm, '<out>', [E Z {'Truth', '<in>/none.json'}], 'inputs', in);
R = o2Add(R, 'fail_estimate_mnl', 'mxl on a multinomial logit', sm, '<out>', [E Z {'Estimate', 'mxl'}], 'inputs', in);
R = o2Add(R, 'fail_draws_alone', 'Draws without Estimate', su, '<out>', [E H Z {'Draws', 100}], 'inputs', in);
R = o2Add(R, 'fail_noise_reps', 'EvalNoiseReps of -1', sn, '<out>', [E {'EvalNoiseReps', -1}], 'inputs', nn);
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
recs = cell(1, numel(R));
for i = 1:numel(R)
    recs{i} = o2Run(tmp, here, R{i}, struct());
    state = 'ok';
    if ~isempty(recs{i}.error), state = recs{i}.error.identifier; end
    fprintf('REF m7c cli %-24s %s\n', R{i}.id, state);
end
out = struct();
out.runs = recs;
end

% =============================================================================
% Work package M7-D of the Python port: correlated Bayesian priors (priorCovariance) and dce_update.
function refM7d(here, p)
%REFM7D Reference numbers of work package M7-D, folder <Out>/m7d.
%   priors.json    specifications with priorCovariance: dce_check, the correlated prior, Halton draws of the
%                  specification and of its search models, an evaluation with its report; searches with Halton
%                  draws; specifications that must fail; what jsondecode makes of some JSON texts
%   update.json    calls of dce_update with every input as the text of a file (an .xlsx file as base64): the
%                  updated specification as JSON text, coefficients, comparison, notes, summary, designs; or the error
%   dce.json       the same with synthetic results of the estimation package DCE in .mat files (base64)
%   cli.json       runs of dce_cli, in the format of o2/cli.json
%   Alone: dce_dev_reference('Only', '^m7d', 'Search', false, 'Out', folder), or one part with
%   'Only', 'm7d:update' (parts priors, update, dce, cli).
parts = {'priors', 'update', 'dce', 'cli'};
on = cellfun(@(q) isempty(p.Only) || ~isempty(regexp(['m7d:' q], p.Only, 'once')), parts);
if ~any(on), return; end
folder = fullfile(p.Out, 'm7d');
if ~isfolder(folder), mkdir(folder); end
made = {@() m7dPriors(here), @() m7dUpdate(here), @() m7dDce(), @() m7dCli(here)};
for i = find(on)
    t0 = tic;
    out = struct('toolbox', dd_version(), 'matlab', version);
    r = made{i}();
    f = fieldnames(r);
    for k = 1:numel(f), out.(f{k}) = r.(f{k}); end
    writeJson(fullfile(folder, [parts{i} '.json']), out, true);
    fprintf('REF m7d %-9s written, %.1f s\n', parts{i}, toc(t0));
end
end

function [s, nm, sd, R] = m7dSpec(kind)
% The specifications of this section.
nm = {}; sd = []; R = [];
switch kind
    case 'dummy'                            % a status quo and a dummy coded attribute
        s = struct('name', 'wave1', 'alternatives', {{'a', 'b', 'sq'}}, 'rows', 24, 'blocks', 3);
        s.attributes = struct('quality', [0 1 2], 'access', [0 1], 'cost', [0 10 20 30 40]);
        s.altLevels = struct('a', struct('cost', [10 20 30 40]), 'b', struct('cost', [10 20 30 40]));
        s.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);
        u = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
        s.model.utility = struct('a', u, 'b', u, 'sq', 'asc_sq');
        s.model.priors = struct('b_q', [0.35 0.6], 'b_acc', 0.3, 'b_cost', -0.03, 'asc_sq', 0.2);
        nm = {'b_q[1]', 'b_q[2]', 'b_acc', 'b_cost', 'asc_sq'};
        sd = [0.11 0.137 0.09 0.0041 0.21];
        R = [1 0.6 0.2 -0.3 0.1; 0.6 1 0.1 -0.2 0.3; 0.2 0.1 1 0.4 0; -0.3 -0.2 0.4 1 -0.5; 0.1 0.3 0 -0.5 1];
    case 'small'                            % two coefficients, four tasks
        s = struct('name', 'small', 'alternatives', {{'a', 'b'}}, 'rows', 4);
        s.attributes = struct('x', [0 1], 'p', [1 2 3 4]);
        s.model.utility = struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p');
        s.model.priors = struct('bx', 0.8, 'bp', -0.5);
    case 'mixed'                            % a panel mixed logit with a normal coefficient
        s = struct('name', 'mixed', 'alternatives', {{'a', 'b'}}, 'rows', 12, 'blocks', 3, 'dominance', false);
        s.attributes = struct('x', [0 1 2], 'p', [1 2 3]);
        s.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x + bp*p', 'b', 'bx*x + bp*p'), 'priors', struct('bx', 0.5, 'bp', -0.4), ...
            'random', struct('bx', 'normal(0.4)'));
        nm = {'bx', 'bp', 'sd(bx)'};
        sd = [0.15 0.08 0.1];
        R = [1 0.25 -0.27; 0.25 1 0.25; -0.27 0.25 1];
    case 'lognormal'                        % a negative lognormal price, as a cross-section
        s = m7dSpec('mixed');
        s.name = 'lognormal';
        s.model.type = 'rp';
        s.model.priors.bp = log(0.4);
        s.model.random = struct('bp', '-lognormal(0.3)');
        nm = {'bp', 'sd(bp)', 'bx'};
        sd = [0.1 0.05 0.2];
        R = [1 0.3 -0.2; 0.3 1 0; -0.2 0 1];
end
end

function s = m7dWith(s, names, V)
s.model.priorCovariance = struct('names', {names}, 'matrix', V);
end

function [V, y] = m7dCards(kind)
switch kind
    case 'mixed'
        V = [0 1 1 2; 1 3 2 1; 2 2 0 3; 0 3 2 2; 1 1 0 2; 2 3 1 1; 0 2 1 3; 1 2 2 3; 2 1 0 1; 0 1 2 3; 1 3 0 2; 2 2 1 1];
        y = repelem((1:3)', 4);
    case 'dummy'                            % made once by the search at small effort, blocks included
        r = dce_design(m7dSpec('dummy'), 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'BlockRestarts', 3);
        V = r.design{:, 3:end};
        y = r.blocks;
end
end

function out = m7dPriors(here) %#ok<INUSD>
[g, nm, sd, R] = m7dSpec('dummy');
V = R .* (sd' * sd);
[x, nx, sx, Rx] = m7dSpec('mixed');
Vx = Rx .* (sx' * sx);
[l, nl, sl, Rl] = m7dSpec('lognormal');
Vl = Rl .* (sl' * sl);
ind = g;
ind.model.priors = struct('b_q', {{'N(0.35, 0.11)', 'N(0.6, 0.137)'}}, 'b_acc', 'N(0.3, 0.09)', 'b_cost', 'N(-0.03, 0.0041)', 'asc_sq', 'N(0.2, 0.21)');
[Q, E] = eig(R);
E(1, 1) = -1e-8;
Rn = Q * E * Q';
Rn = Rn ./ (sqrt(diag(Rn)) * sqrt(diag(Rn))');
Rn = (Rn + Rn') / 2;
one = R;                                    % two parameters that are perfectly correlated
one(2, :) = one(1, :); one(:, 2) = one(:, 1); one(2, 2) = 1;
zero = V;                                   % a parameter without variance
zero(3, :) = 0; zero(:, 3) = 0;
med = m7dWith(g, nm, V); med.model.stat = 'median';
fx = m7dWith(g, nm, V); fx.model.stat = 'fixed';
part = m7dWith(g, nm([5 2]), V([5 2], [5 2])); part.model.priors.b_cost = 'U(-0.05, -0.01)';
inl = m7dWith(g, nm([4 1]), V([4 1], [4 1]));
inl.model.utility.a = strrep(inl.model.utility.a, 'b_cost', 'b_cost[-0.03]');
inl.model.priors = rmfield(inl.model.priors, 'b_cost');
xr = m7dWith(x, nx([3 2 1]), Vx([3 2 1], [3 2 1])); xr.model.type = 'rp';
xs = m7dWith(x, nx(3), Vx(3, 3));
S = {'scrambled', m7dWith(g, nm([4 1 5 2 3]), V([4 1 5 2 3], [4 1 5 2 3])); 'diagonal', m7dWith(g, nm, diag(sd.^2)); 'independent', ind; ...
    'repaired', m7dWith(g, nm, Rn .* (sd' * sd)); 'singular', m7dWith(g, nm, one .* (sd' * sd)); 'zero_variance', m7dWith(g, nm, zero); ...
    'all_zero', m7dWith(g, nm(1:2), zeros(2)); 'median', med; 'stat_fixed', fx; 'part', part; 'inline', inl; 'single', m7dWith(g, nm(5), sd(5)^2); ...
    'panel', m7dWith(x, nx([3 2 1]), Vx([3 2 1], [3 2 1])); 'panel_spread', xs; 'cross', xr; 'lognormal', m7dWith(l, nl, Vl)};
[Vd, yd] = m7dCards('dummy');
[Vm, ym] = m7dCards('mixed');
ho = {'DrawType', 'halton', 'PanelIntegration', 'prior', 'EvalBayesDraws', 256, 'EvalRandomDraws', 64, 'EvalPanelRespondents', 100};
runs = cell(1, size(S, 1));
for i = 1:size(S, 1)
    txt = jsonencode(S{i, 2});
    spec = jsondecode(txt);
    w = struct('id', S{i, 1}, 'specText', txt);
    info = dce_check(spec);
    w.check = checkOut(info);
    w.priorCorrelation = [];
    if isfield(info.models{1}, 'priorCorrelation')
        w.priorCorrelation = struct('names', {reshape(info.models{1}.priorCorrelation.names, 1, [])}, 'matrix', arr(info.models{1}.priorCorrelation.matrix));
    end
    w.printed = evalc('dce_check(spec);');
    C = dd_compile(spec);
    w.pcov = m7dPcov(C.model);
    for f = {'bdist', 'ba', 'bb', 'sdist', 'sa', 'sb'}, w.(f{1}) = arr(C.model.(f{1})); end
    w.compiledNotes = reshape(C.notes, 1, []);
    w.stat = C.model.stat;
    d = dd_draws(C, 64, 8, 3, 'halton');
    w.draws = struct('B', arr(d.B), 'Sg', arr(d.Sg));
    w.surrogates = {};
    if strcmp(C.model.type, 'rppanel')
        for sg = {'mnl', 'laplace', 'rp'}
            o = dd_options(C.spec, 'PanelSurrogate', sg{1}, 'LaplaceDraws', 8);
            Cs = dd_searchmodel(C, o);
            d = dd_draws(Cs, 32, 8, 3, 'halton');
            w.surrogates{end + 1} = struct('surrogate', sg{1}, 'pcov', m7dPcov(Cs.model), 'stat', Cs.model.stat, 'B', arr(d.B), 'Sg', arr(d.Sg));
        end
    end
    if size(Vd, 1) == C.S, D = Vd; y = yd; else, D = Vm; y = ym; end
    w.values = arr(D);
    w.blocks = arr(y);
    w.options = simPairs(ho);
    r = dce_evaluate(spec, D, 'Blocks', y, 'Verbose', 0, ho{:});
    w.result = s4Result(r);
    w.result.bayes = r.models.bayes;
    w.report = dce_report(r);
    runs{i} = w;
end
out.runs = runs;
% ---- searches with Halton draws
so = struct('DrawType', 'halton', 'Restarts', 2, 'Kicks', 4, 'BayesDraws', 32, 'EvalBayesDraws', 128, 'BlockRestarts', 3);
find1 = @(id) jsondecode(jsonencode(S{strcmp(S(:, 1), id), 2}));
out.searches = {};
for id = {'scrambled', 'singular', 'part', 'median'}
    for seed = 1:3
        o = so; o.Seed = seed;
        out.searches{end + 1} = s4Design(id{1}, find1(id{1}), o, true);
    end
end
sm = m7dWith(m7dSpec('small'), {'bp', 'bx'}, [0.01 0.006; 0.006 0.04]);
sm.balance = 'none';
for seed = 1:3
    o = so; o.Seed = seed;
    out.searches{end + 1} = s4Design('small_free', jsondecode(jsonencode(sm)), o, true);
end
% ---- errors
bad = @(names, M) m7dWith(g, names, M);
twice = nm; twice{2} = nm{1};
neg = V; neg(5, 5) = -0.1; neg(1:4, 5) = 0; neg(5, 1:4) = 0;
both = V; both(4, 4) = -1;
oz = V; oz(3, 3) = 0;
as = V; as(2, 4) = as(2, 4) + 1e-4;
B = {'asymmetric', bad(nm, as); 'above_one', bad(nm, (R + 2 * (1 - eye(5))) .* (sd' * sd)); 'indefinite', bad(nm(1:3), [1 0.9 -0.9; 0.9 1 0.9; -0.9 0.9 1]); ...
    'unknown', bad([nm(1:4) {'b_nothing'}], V); 'size', bad(nm(1:4), V); 'coded', bad({'b_q', 'b_acc'}, eye(2)); 'twice', bad(twice, V); ...
    'no_matrix', setfield(g, 'model', setfield(g.model, 'priorCovariance', struct('names', {nm}))); ...
    'extra_field', setfield(g, 'model', setfield(g.model, 'priorCovariance', struct('names', {nm}, 'matrix', V, 'mean', 1))); ...
    'negative', bad(nm, neg); 'two_negative', bad(nm, both); 'zero_with_covariance', bad(nm, oz); 'own_prior', m7dWith(ind, nm, V); ...
    'spread_of_mnl', bad({'sd(b_acc)', 'b_acc'}, eye(2)); 'own_spread', m7dWith(setfield(x, 'model', setfield(x.model, 'random', struct('bx', 'normal(N(0.4, 0.1))'))), nx, Vx); ...
    'text', setfield(g, 'model', setfield(g.model, 'priorCovariance', 'all')); 'names_numbers', bad([1 2], eye(2)); 'names_text', bad('b_q[1]', eye(2)); ...
    'infinite', bad(nm(1:2), [1 NaN; NaN 1])}; %#ok<SFLD>
raw = {'ragged', '{"names":["b_acc","b_cost"],"matrix":[[1,2],[3]]}'; 'matrix_text', '{"names":["b_acc","b_cost"],"matrix":"x"}'; ...
    'flat', '{"names":["b_acc","b_cost"],"matrix":[1,2]}'; 'mixed_names', '{"names":["b_acc",3],"matrix":[[1,0],[0,1]]}'; 'empty_struct', '{}'; ...
    'no_names', '{"names":[],"matrix":[]}'; 'list_of_one', '[{"names":["b_acc"],"matrix":[[0.01]]}]'; 'one_by_one', '{"names":["b_acc"],"matrix":[[0.01]]}'; ...
    'one_number', '{"names":"b_acc","matrix":0.01}'; 'logical', '{"names":["b_acc"],"matrix":true}'; 'empty', '[]'; 'null', 'null'};
recs = {};
for i = 1:size(B, 1) + size(raw, 1)
    if i <= size(B, 1)
        id = B{i, 1};
        txt = jsonencode(B{i, 2});
    else
        id = ['raw_' raw{i - size(B, 1), 1}];
        g1 = g; g1.model.priorCovariance = 'HERE';
        txt = strrep(jsonencode(g1), '"HERE"', raw{i - size(B, 1), 2});
    end
    w = struct('id', id, 'specText', txt, 'identifier', '', 'message', '');
    try
        info = dce_check(jsondecode(txt));
        w.specHash = info.specHash;
    catch err
        w.identifier = err.identifier;
        w.message = err.message;
    end
    recs{end + 1} = w; %#ok<AGROW>
end
out.errors = recs;
% ---- jsondecode and jsonencode
T = {'[[5]]', '[[5,6]]', '[[5],[6]]', '[null,null]', '[1,null]', '[null]', '[[1,null],[2,3]]', '[true,1]', '[{"a":1},{"a":2}]', '[{"a":1}]', ...
    '[{"a":1,"b":2},{"b":1,"a":2}]', '[["a","b"]]', '["a"]', '[[[1,2],[3,4]],[[5,6],[7,8]]]', '[1,"a"]', '[]', '{}', '[[1,2],[3]]', '-0', '[1e-5,123456789]'};
out.json = cell(1, numel(T));
for i = 1:numel(T)
    v = jsondecode(T{i});
    out.json{i} = struct('text', T{i}, 'class', class(v), 'size', size(v), 'again', jsonencode(v));
end
end

function s = m7dPcov(Mm)
s = [];
pc = Mm.pcov;
if isempty(pc), return; end
s = struct('names', {reshape(pc.names, 1, [])}, 'par', arr(pc.par), 'spread', arr(pc.spread), 'V', arr(pc.V), 'sd', arr(pc.sd), 'L', arr(pc.L));
end

function R = m7dAdd(R, id, about, spec, est, old, varargin)
% One call of dce_update. spec: a struct (its JSON text is recorded and decoded). est: {file name, text}, or
% {file name, bytes, 'base64'}. old: '' or the text of a csv file. Further arguments: the options; a value
% '<in>/name' is a file of the folder of the run, further files follow the option name '#file' as {name, text}.
r = struct('id', id, 'about', about, 'specText', jsonencode(spec), 'old', old);
r.files = {struct('name', est{1}, 'text', est{2}, 'base64', numel(est) > 2)};
r.options = {};
for i = 1:2:numel(varargin)
    if strcmp(varargin{i}, '#file')
        r.files{end + 1} = struct('name', varargin{i + 1}{1}, 'text', varargin{i + 1}{2}, 'base64', false);
    else
        r.options = [r.options varargin(i:i + 1)];
    end
end
R{end + 1} = r;
end

function recs = m7dRuns(R)
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
recs = cell(1, numel(R));
for i = 1:numel(R)
    r = R{i};
    w = fullfile(tmp, r.id);
    mkdir(w);
    for k = 1:numel(r.files)
        q = r.files{k};
        if q.base64
            fid = fopen(fullfile(w, q.name), 'w'); fwrite(fid, matlab.net.base64decode(q.text), 'uint8'); fclose(fid);
        else
            o2Write(fullfile(w, q.name), q.text);
        end
    end
    old = [];
    if ~isempty(r.old)
        o2Write(fullfile(w, 'old.csv'), r.old);
        old = fullfile(w, 'old.csv');
    end
    a = r.options;
    for k = 2:2:numel(a)
        if ischar(a{k}), a{k} = strrep(a{k}, '<in>/', [w filesep]); end
    end
    est = fullfile(w, r.files{1}.name);
    if strcmp(r.files{1}.text, '<none>'), delete(est); end
    spec = jsondecode(r.specText);
    rec = r;
    rec.options = reshape(r.options, 1, []);
    t0 = tic;
    try
        u = dce_update(spec, est, old, 'Verbose', 0, a{:});
        rec.out = m7dOut(u);
    catch err
        rec.error = struct('identifier', err.identifier, 'message', strrep(err.message, [w filesep], '<in>/'));
    end
    rec.seconds = toc(t0);
    recs{i} = rec;
    state = 'ok';
    if isfield(rec, 'error'), state = rec.error.identifier; end
    fprintf('REF m7d %-26s %-26s %6.1f s\n', r.id, state, rec.seconds);
end
end

function s = m7dOut(u)
s = struct('name', u.name, 'specText', jsonencode(u.spec), 'priors', u.priors, 'correlated', u.correlated, 'seMultiplier', u.seMultiplier, ...
    'kept', u.kept, 'startUsed', u.startUsed, 'text', u.text);
s.models = reshape(u.models, 1, []);
e = u.estimates;
s.estimates = struct('names', {reshape(e.names, 1, [])}, 'estimates', arr(e.estimates), 'se', arr(e.se), 'covariance', arr(e.covariance), 'source', e.source, ...
    'respondents', e.respondents);
s.coefficients = reshape(num2cell(table2struct(u.coefficients)), 1, []);
s.comparison = reshape(num2cell(u.comparison), 1, []);
s.notes = reshape(u.notes, 1, []);
for f = {'old', 'new', 'searched'}
    s.(f{1}) = [];
    if ~isempty(u.(f{1})), s.(f{1}) = s4Result(u.(f{1})); end
end
end

function t = m7dEst(names, b, varargin)
% The text of a JSON file with estimates.
s = struct('names', {names}, 'estimates', b);
for i = 1:2:numel(varargin), s.(varargin{i}) = varargin{i + 1}; end
t = jsonencode(s);
end

function t = m7dCsv(V, y, names)
names = reshape(names, 1, []);
if isempty(y)
    T = array2table([(1:size(V, 1))' V], 'VariableNames', [{'Task'} names]);
else
    T = array2table([(1:size(V, 1))' y V], 'VariableNames', [{'Task', 'Block'} names]);
end
t = strrep(t1Csv(T), sprintf('\r\n'), newline);
end

function out = m7dUpdate(here)
[g, nm, sd, Rg] = m7dSpec('dummy');
V = Rg .* (sd' * sd);
[Vd, yd] = m7dCards('dummy');
cn = {'a_quality', 'a_access', 'a_cost', 'b_quality', 'b_access', 'b_cost'};
od = m7dCsv(Vd, yd, cn);
od1 = m7dCsv(Vd, [], cn);
ex = jsondecode(fileread(fullfile(here, 'examples', 'pilot.json')));
exE = {'pilot_estimates.json', fileread(fullfile(here, 'examples', 'pilot_estimates.json'))};
rp = dce_design(ex, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'BlockRestarts', 3);
op = m7dCsv(rp.design{:, 3:end}, rp.blocks, strrep(rp.columns, '.', '_'));
H = {'DrawType', 'halton', 'EvalBayesDraws', 256, 'BayesDraws', 32, 'BlockRestarts', 3, 'Restarts', 2, 'Kicks', 3};
N = [H {'Search', false}];
b1 = [0.15 1.05 0.55 -0.05 -0.25];
J = @(varargin) {'est.json', m7dEst(varargin{:})};
mapN = struct('coefficient', {'b_q[1]', 'b_q[2]', 'b_cost'}, 'estimate', {'Quality medium', 'Quality high', 'minus cost in tens'}, 'scale', {1, 1, -0.1});
loose = {'Quality medium', 'Quality high', 'b_acc', 'minus cost in tens', 'ASC_SQ'};
bl = [0.15 1.05 0.55 0.5 -0.25];
Vs = V .* ([1 1 1 -10 1]' * [1 1 1 -10 1]);
R = {};
% ---- updates with a search
for seed = 1:3
    R = m7dAdd(R, sprintf('example_%d', seed), 'the example of the toolbox, covariance matrix', ex, exE, op, H{:}, 'Seed', seed);
    R = m7dAdd(R, sprintf('dummy_map_%d', seed), 'names and units by a map in the file, covariance matrix', g, J(loose, bl, 'covariance', Vs, 'map', mapN, 'source', 'wave 1'), od, H{:}, 'Seed', seed);
end
R = m7dAdd(R, 'example_fixed', 'fixed priors, comparison over draws', ex, exE, op, H{:}, 'Priors', 'fixed');
R = m7dAdd(R, 'example_wide', 'SEMultiplier 2', ex, exE, op, H{:}, 'SEMultiplier', 2);
R = m7dAdd(R, 'example_independent', 'Correlated false', ex, exE, op, H{:}, 'Correlated', false);
R = m7dAdd(R, 'example_no_old', 'no old design', ex, exE, '', H{:});
R = m7dAdd(R, 'example_no_blocks', 'an old design without its blocks', ex, exE, m7dCsv(rp.design{:, 3:end}, [], strrep(rp.columns, '.', '_')), H{:});
R = m7dAdd(R, 'example_blocks', 'its blocks as an option', ex, exE, m7dCsv(rp.design{:, 3:end}, [], strrep(rp.columns, '.', '_')), H{:}, 'Blocks', rp.blocks');
R = m7dAdd(R, 'example_rows', 'an old design with fewer rows', ex, exE, m7dCsv(rp.design{1:8, 3:end}, rp.blocks(1:8), strrep(rp.columns, '.', '_')), H{:});
a = ex; a.criterion = 'a';
R = m7dAdd(R, 'example_a', 'A-error', a, exE, op, H{:});
R = m7dAdd(R, 'dummy_se', 'standard errors only', g, J(nm, b1, 'se', sd), od, H{:});
R = m7dAdd(R, 'dummy_plain', 'estimates alone become fixed priors', g, J(nm, b1), od, H{:});
R = m7dAdd(R, 'dummy_sign', 'opposite signs: the old cards break the dominance rule', g, J(nm, [-0.5 -0.9 -0.4 -0.05 0.1], 'se', sd), od, H{:});
R = m7dAdd(R, 'dummy_repeated', 'an old design that repeats a task', g, J(nm, b1, 'se', sd), m7dCsv(Vd([1 1 3:24], :), yd, cn), H{:});
[sm, ns] = deal(m7dSpec('small'), {'bx', 'bp'});
best = dce_design(sm, 'Verbose', 0, 'Method', 'exhaustive');
ob = m7dCsv(best.design{:, 3:end}, best.blocks, {'a_x', 'a_p', 'b_x', 'b_p'});
R = m7dAdd(R, 'small_kept', 'nothing better: the old cards are kept', sm, J(ns, [0.8 -0.5]), ob, H{:});
R = m7dAdd(R, 'small_flip', 'old cards that break the rules', sm, J(ns, [-0.8 -0.5], 'se', [0.2 0.1]), ob, H{:});
R = m7dAdd(R, 'small_blocks', 'a tie, but other blocks than asked for', setfield(sm, 'blocks', 2), J(ns, [0.8 -0.5]), ob, H{:}, 'Method', 'exhaustive'); %#ok<SFLD>
R = m7dAdd(R, 'small_exhaustive', 'the exhaustive method has no starts', sm, J(ns, [0.8 -0.5]), ob, H{:}, 'Method', 'exhaustive');
free = sm; free.balance = 'none'; free.rows = 6;
R = m7dAdd(R, 'small_free', 'free level frequencies', free, J(ns, [0.6 -0.3], 'covariance', [0.04 -0.006; -0.006 0.01]), m7dCsv([0 1 1 2; 1 3 0 2; 0 2 1 4; 1 4 0 3; 0 1 1 3; 1 2 0 1], [], {'a_x', 'a_p', 'b_x', 'b_p'}), H{:});
sc = struct('name', 'one', 'alternatives', {{'a', 'b'}}, 'rows', 3, 'balance', 'none', 'dominance', false);
sc.attributes.x = [0 1 2];
sc.model = struct('utility', struct('a', 'bx*x', 'b', 'bx*x'), 'priors', struct('bx', 0.5));
R = m7dAdd(R, 'one_coefficient', 'one coefficient, covariance a number', sc, {'est.json', '{"names":["bx"],"estimates":[0.7],"covariance":[[0.04]]}'}, '', H{:});
% ---- forms of the estimates, without a search
R = m7dAdd(R, 'loose_names', 'names that differ in case, spaces and brackets', g, J({'B_Q_1', 'b q 2', 'B_ACC', 'b cost', 'Asc(sq)'}, b1, 'se', sd), od, N{:});
R = m7dAdd(R, 'coefficients', 'a list coefficients, one without se', g, {'est.json', ['{"coefficients":[{"name":"b_q[1]","estimate":0.4,"se":0.1},{"name":"b_q[2]","estimate":0.7,"se":0.1},' ...
    '{"name":"b_acc","estimate":0.2},{"name":"b_cost","estimate":-0.03,"se":0.004},{"name":"asc_sq","estimate":0.3,"se":null}],"respondents":80,"notes":"x"}']}, od, N{:});
R = m7dAdd(R, 'bare_list', 'a bare list of objects', sm, {'est.json', '[{"name":"bx","estimate":0.4,"se":0.1},{"name":"bp","estimate":-0.3,"se":0.05}]'}, '', N{:});
R = m7dAdd(R, 'null_se', 'null among the standard errors', sm, {'est.json', '{"names":["bx","bp"],"estimates":[0.4,-0.3],"se":[0.1,null]}'}, ob, N{:});
R = m7dAdd(R, 'null_all', 'only null standard errors', sm, {'est.json', '{"names":["bx","bp"],"estimates":[0.4,-0.3],"se":[null,null]}'}, ob, N{:});
R = m7dAdd(R, 'zero_variance', 'an estimate without a variance', g, J(nm, b1, 'covariance', V .* ([1 1 0 1 1]' * [1 1 0 1 1])), od, N{:});
R = m7dAdd(R, 'se_and_covariance', 'both, and they agree', g, J(nm, b1, 'covariance', V, 'se', sd), od, N{:});
R = m7dAdd(R, 'csv', 'a csv file', g, {'est.csv', sprintf('Parameter,Estimate,Std. err.\nb_q[1],0.15,0.11\nb_q[2],1.05,0.137\nb_acc,0.55,0.09\nb_cost,-0.05,0.0041\nasc_sq,-0.25,0.21\n')}, od, N{:});
R = m7dAdd(R, 'csv_semicolon', 'semicolons, quoted names, a standard error that is missing', g, ...
    {'est.csv', sprintf('"name";"coef";"se"\n"b_q[1]";0.15;0.11\n"b_q[2]";1.05;0.137\n"b_acc";0.55;\n"b_cost";-0.05;0.0041\n"asc_sq";-0.25;0.21\n')}, od, N{:});
R = m7dAdd(R, 'txt_tab', 'a text file with tabs', sm, {'est.txt', sprintf('variable\tvalue\tstderr\nbx\t0.4\t0.1\nbp\t-0.3\t0.05\n')}, ob, N{:});
f = [tempname '.xlsx'];
writetable(table({'b_q_1'; 'B_Q_2'; 'b_acc'; 'b_cost'; 'asc_sq'}, b1', sd', 'VariableNames', {'Coefficient', 'Estimate', 'SE'}), f);
R = m7dAdd(R, 'xlsx', 'an Excel file', g, {'est.xlsx', m7dBytes(f), 'base64'}, od, N{:});
delete(f);
R = m7dAdd(R, 'map_option', 'the map as a file', g, J(loose, bl, 'se', abs([0.11 0.137 0.09 0.041 0.21])), od, N{:}, 'Map', '<in>/map.json', '#file', {'map.json', jsonencode(mapN)});
R = m7dAdd(R, 'partial', 'coefficients without an estimate, an estimate without a coefficient', g, J([nm([1 2 4]) {'zzz'}], [0.4 0.7 -0.03 9], 'se', [0.1 0.1 0.01 1]), od, N{:}, 'Partial', true);
cor = m7dWith(g, nm, V);
R = m7dAdd(R, 'partial_correlated', 'the others keep their correlated prior', cor, J({'asc_sq'}, 0.1, 'se', 0.15), od, N{:}, 'Partial', true);
R = m7dAdd(R, 'partial_correlated_2', 'two correlated groups', cor, J(nm([2 4]), [0.7 -0.04], 'covariance', [0.01 0.0001; 0.0001 0.00001]), od, N{:}, 'Partial', true);
R = m7dAdd(R, 'partial_fixed', 'fixed priors beside a correlated prior', cor, J(nm([2 4]), [0.7 -0.04]), od, N{:}, 'Partial', true);
bay = g; bay.model.priors = struct('b_q', {{'N(0.35, 0.11)', 'U(0.2, 0.9)'}}, 'b_acc', 'N(0.3, 0.09)', 'b_cost', -0.03, 'asc_sq', 0);
R = m7dAdd(R, 'partial_bayes', 'priors with their own distributions are kept', bay, J(nm([1 4]), [0.4 -0.04], 'se', [0.1 0.01]), od, N{:}, 'Partial', true);
inl = g;
inl.model.utility = struct('a', 'b_q.dummy[0.35|0.6]*quality + b_acc*access + b_cost[-0.03]*cost', 'b', 'b_q.dummy*quality + b_acc*access + b_cost[-0.03]*cost', 'sq', 'asc_sq');
inl.model.priors = struct('b_acc', 0.3, 'asc_sq', 0.2);
R = m7dAdd(R, 'inline', 'priors in the utility strings', inl, J(nm, b1, 'se', sd), od, N{:});
R = m7dAdd(R, 'weak_far', 'weak estimates, changes by more than a factor of 10', g, J(nm, [0.02 0.9 4 -0.05 0], 'se', sd), od, N{:});
st = g; st.model.stat = 'fixed'; st.notes = {'first', 'second'};
R = m7dAdd(R, 'stat_fixed', 'stat fixed, notes that are there', st, J(nm, b1, 'covariance', V), od, N{:});
ef = g; ef.model.utility = struct('a', 'b_q.effects*quality + b_acc*access + b_cost*cost', 'b', 'b_q.effects*quality + b_acc*access + b_cost*cost', 'sq', 'asc_sq');
ef.exclude = 'b_acc'; ef.excludeMode = 'known'; ef.constants = false;
R = m7dAdd(R, 'effects_known', 'effects coding, known parameters', ef, J(nm, b1, 'covariance', V), od, N{:});
neg = m7dSpec('dummy'); neg.attributes.quality = [0 -1 1]; neg.model.priors.b_q = [0.35 0.6];
R = m7dAdd(R, 'negative_level', 'b_q[1] is not b_q[-1]', neg, J({'b_q[1]'}, 0.88), '', N{:}, 'Partial', true);
% ---- mixed logits and several models
[x, nx, sx, Rx] = m7dSpec('mixed');
[Vm, ym] = m7dCards('mixed');
om = m7dCsv(Vm, ym, {'a_x', 'a_p', 'b_x', 'b_p'});
P = [N {'PanelIntegration', 'prior', 'EvalRandomDraws', 64, 'EvalPanelRespondents', 100, 'EvalNoiseReps', 0}];
Vx = Rx .* (sx' * sx);
R = m7dAdd(R, 'mixed_all', 'means and a negative spread of a panel mixed logit', x, J({'bx', 'bp', 'sd_bx'}, [0.62 -0.36 -0.5], 'covariance', Vx), om, P{:});
R = m7dAdd(R, 'mixed_means', 'no spread among the estimates', x, J({'bx', 'bp'}, [0.62 -0.36], 'se', [0.1 0.05]), om, P{:});
R = m7dAdd(R, 'mixed_low', 'a spread that reaches zero', x, J(nx, [0.62 -0.36 0.3], 'se', [0.1 0.05 0.2]), om, P{:});
md = setfield(x, 'panelUnit', 'design'); %#ok<SFLD>
R = m7dAdd(R, 'mixed_design', 'panelUnit design', md, J(nx, [0.62 -0.36 0.5], 'covariance', Vx), om, P{:});
ln = m7dSpec('lognormal');
mapL = struct('coefficient', {'bp', 'sd(bp)'}, 'estimate', {'price in tens', 'spread'}, 'scale', {-0.1, 0.1});
R = m7dAdd(R, 'lognormal_map', 'the unit shifts the mean of the logarithm', ln, J({'bx', 'price in tens', 'spread'}, [0.6 1.2 -0.25], 'se', [0.1 0.1 0.03], 'map', mapL), om, P{:});
m2 = rmfield(x, 'model');
m2.models = {struct('name', 'MNL', 'type', 'mnl', 'utility', x.model.utility, 'priors', x.model.priors), setfield(x.model, 'name', 'MXL')}; %#ok<SFLD>
e2 = {'bx', 'bp'};
R = m7dAdd(R, 'two_first', 'the first model by default', m2, J(e2, [0.62 -0.36], 'se', [0.1 0.05]), om, P{:});
R = m7dAdd(R, 'two_both', 'both models, named in the file', m2, J(e2, [0.62 -0.36], 'se', [0.1 0.05], 'model', {'MXL', 'MNL'}), om, P{:});
R = m7dAdd(R, 'two_number', 'the second by number', m2, J(e2, [0.62 -0.36], 'covariance', [0.01 0.001; 0.001 0.0025]), om, P{:}, 'Model', 2);
same = m2; same.models{1}.name = 'same'; same.models{2} = same.models{1}; same.models{2}.priors = struct('bx', 0.1, 'bp', -0.05);
R = m7dAdd(R, 'same_names', 'two models with one name', same, J(e2, [0.62 -0.36], 'se', [0.1 0.05]), om, P{:}, 'Model', [2 1]);
R = m7dAdd(R, 'list_of_one', 'models with one element', setfield(rmfield(sm, 'model'), 'models', {sm.model}), J(ns, [0.6 -0.4], 'se', [0.1 0.05]), ob, N{:}); %#ok<SFLD>
R = m7dAdd(R, 'two_search', 'two models, a search', m2, J(e2, [0.62 -0.36], 'se', [0.1 0.05]), om, H{:}, P{9 + 6:end}, 'Seed', 2, 'Model', 1);
% ---- errors
ok = J(ns, [0.8 -0.5], 'se', [0.2 0.1]);
F = @(R, id, est, varargin) m7dAdd(R, ['fail_' id], '', sm, est, '', N{:}, varargin{:});
T = @(t) {'est.json', t};
R = F(R, 'no_file', {'none.json', '<none>'});
R = F(R, 'json', T('{"names":'));
R = F(R, 'extension', {'est.doc', 'x'});
R = F(R, 'unknown_field', T('{"names":["bx","bp"],"estimates":[1,2],"stderr":[1,2],"Extra":1}'));
R = F(R, 'no_names', T('{"estimates":[1,2],"se":[1,2]}'));
R = F(R, 'number', T('5'));
R = F(R, 'names_numbers', T('{"names":[1,2],"estimates":[1,2]}'));
R = F(R, 'names_empty', T('{"names":[],"estimates":[]}'));
R = F(R, 'estimates_text', T('{"names":["bx","bp"],"estimates":["1","2"]}'));
R = F(R, 'estimates_null', T('{"names":["bx","bp"],"estimates":[1,null]}'));
R = F(R, 'estimates_few', T('{"names":["bx","bp"],"estimates":[1]}'));
R = F(R, 'se_text', T('{"names":["bx","bp"],"estimates":[1,2],"se":"small"}'));
R = F(R, 'se_few', T('{"names":["bx","bp"],"estimates":[1,2],"se":[1]}'));
R = F(R, 'se_negative', T('{"names":["bx","bp"],"estimates":[1,2],"se":[1,-1]}'));
R = F(R, 'twice', T('{"names":["bx","bp","bx","bp"],"estimates":[1,2,3,4]}'));
R = F(R, 'source', T('{"names":["bx","bp"],"estimates":[1,2],"source":5}'));
R = F(R, 'both_forms', T('{"names":["bx"],"coefficients":[{"name":"bx","estimate":1}]}'));
R = F(R, 'coefficients', T('{"coefficients":[{"name":"bx","estimate":1},{"name":"bp"}]}'));
R = F(R, 'coefficients_field', T('{"coefficients":[{"name":"bx","estimate":1,"t":3},{"name":"bp","estimate":1}]}'));
R = F(R, 'coefficients_name', T('{"coefficients":[{"name":3,"estimate":1}]}'));
R = F(R, 'coefficients_value', T('{"coefficients":[{"name":"bx","estimate":"1"}]}'));
R = F(R, 'coefficients_se', T('{"coefficients":[{"name":"bx","estimate":1,"se":[1,2]}]}'));
R = F(R, 'list_of_one', T('[{"name":"bx","estimate":1}]'));
R = F(R, 'list_uneven', T('[{"name":"bx","estimate":1,"se":1},{"name":"bp","estimate":1}]'));
R = F(R, 'list_other', T('[{"names":"bx","estimates":1},{"names":"bp","estimates":1}]'));
R = F(R, 'cov_text', T('{"names":["bx","bp"],"estimates":[1,2],"covariance":"V"}'));
R = F(R, 'cov_ragged', T('{"names":["bx","bp"],"estimates":[1,2],"covariance":[[1,0],[1]]}'));
R = F(R, 'cov_size', T('{"names":["bx","bp"],"estimates":[1,2],"covariance":[1,1]}'));
R = F(R, 'cov_null', T('{"names":["bx","bp"],"estimates":[1,2],"covariance":[[1,null],[null,1]]}'));
R = F(R, 'cov_asymmetric', T('{"names":["bx","bp"],"estimates":[1,2],"covariance":[[1,0.2],[0.1,1]]}'));
R = F(R, 'cov_negative', T('{"names":["bx","bp"],"estimates":[1,2],"covariance":[[1,0],[0,-1]]}'));
R = F(R, 'cov_zero', T('{"names":["bx","bp"],"estimates":[0.8,-0.5],"covariance":[[1,0.2],[0.2,0]]}'));
R = F(R, 'cov_zero_exact', T('{"names":["bx","bp"],"estimates":[0.8,-0.5],"covariance":[[1,1e-320],[1e-320,0]]}'));
R = F(R, 'cov_indefinite', T('{"names":["bx","bp"],"estimates":[0.8,-0.5],"covariance":[[0.01,0.02],[0.02,0.01]]}'));
R = F(R, 'cov_se', T('{"names":["bx","bp"],"estimates":[0.8,-0.5],"covariance":[[0.01,0],[0,0.01]],"se":[0.1,0.2]}'));
R = F(R, 'bayes_no_se', J(ns, [0.8 -0.5]), 'Priors', 'bayesian');
R = F(R, 'correlated_no_cov', ok, 'Correlated', true);
R = F(R, 'missing', J({'bx'}, 0.8));
R = F(R, 'missing_extra', J({'bx', '-bp'}, [0.8 0.5]));
R = F(R, 'extra', J({'bx', 'bp', 'other', 'more'}, [0.8 -0.5 1 1]));
R = F(R, 'two_candidates', J({'BX', 'b_x', 'bp'}, [0.8 1 1]), 'Partial', true);
R = F(R, 'two_candidates_2', J({'B_X', 'b_x', 'bp'}, [0.8 1 1]), 'Partial', true);
am = sm; am.model.utility = struct('a', 'bx*x + b_x*p', 'b', 'bx*x + b_x*p'); am.model.priors = struct('bx', 0.8, 'b_x', -0.5);
R = m7dAdd(R, 'fail_two_targets', '', am, J({'b x'}, 0.8), '', N{:}, 'Partial', true);
R = m7dAdd(R, 'fail_base_name', '', g, J({'b_q', 'b_acc', 'b_cost', 'asc_sq'}, [0.4 0.2 -0.03 0.3]), '', N{:});
R = F(R, 'unit', J(ns, [0.8 -50], 'se', [0.2 0.1]));
R = F(R, 'unit_low', J(ns, [0.8 -0.5], 'se', [0.2 0.1]), 'MaxEffect', 0.5);
R = F(R, 'model_name', ok, 'Model', 'MXL');
R = F(R, 'model_number', ok, 'Model', 2);
R = F(R, 'model_same', ok, 'Model', true);
R = m7dAdd(R, 'fail_model_twice', '', same, J(e2, [0.62 -0.36], 'se', [0.1 0.05]), '', P{:}, 'Model', 'same');
R = F(R, 'map_file', ok, 'Map', '<in>/none.json');
mj = @(t) {'Map', '<in>/map.json', '#file', {'map.json', t}};
q = mj('{"coefficient":'); R = F(R, 'map_json', ok, q{:});
q = mj('[["bx","bx"]]'); R = F(R, 'map_rows', ok, q{:});
q = mj('5'); R = F(R, 'map_number', ok, q{:});
q = mj('{"coefficient":"bx"}'); R = F(R, 'map_field', ok, q{:});
q = mj('{"coefficient":"bx","estimate":"bx","factor":2}'); R = F(R, 'map_extra', ok, q{:});
q = mj('{"coefficient":"bx","estimate":"bx","scale":0}'); R = F(R, 'map_zero', ok, q{:});
q = mj('{"coefficient":"bx","estimate":"bx","scale":"2"}'); R = F(R, 'map_text', ok, q{:});
q = mj('{"coefficient":"bx","estimate":3}'); R = F(R, 'map_name', ok, q{:});
q = mj('[{"coefficient":"bx","estimate":"bx"},{"coefficient":"bx","estimate":"bp"}]'); R = F(R, 'map_twice', ok, q{:});
q = mj('[{"coefficient":"bx","estimate":"bx"},{"coefficient":"bp","estimate":"bx"}]'); R = F(R, 'map_same', ok, q{:});
q = mj('[{"coefficient":"bx","estimate":"nothing"}]'); R = F(R, 'map_no_estimate', ok, q{:});
q = mj('[{"coefficient":"nothing","estimate":"bx"}]'); R = F(R, 'map_no_coefficient', ok, q{:});
R = F(R, 'priors', ok, 'Priors', 'wide');
R = F(R, 'multiplier', ok, 'SEMultiplier', 0);
R = F(R, 'partial', ok, 'Partial', 'yes');
R = F(R, 'search', ok, 'Search', 'no');
R = F(R, 'correlated', ok, 'Correlated', 'no');
R = F(R, 'maxeffect', ok, 'MaxEffect', -1);
R = F(R, 'verbose', ok, 'Verbose', 'x');
R = F(R, 'field', ok, 'Field', 5);
R = F(R, 'start', ok, 'Start', 'old.csv');
R = F(R, 'option', ok, 'Restartz', 3);
R = m7dAdd(R, 'fail_type', '', setfield(g, 'type', 'orthogonal'), J(nm, b1), '', N{:}); %#ok<SFLD>
R = F(R, 'csv_names', {'est.csv', sprintf('what,Estimate\nbx,1\nbp,2\n')});
R = F(R, 'csv_numbers', {'est.csv', sprintf('name,Estimate\n1,1\n2,2\n')});
R = F(R, 'csv_text', {'est.csv', sprintf('name;Estimate\nbx;0,8\nbp;-0,5\n')});
out.runs = m7dRuns(R);
end

function t = m7dBytes(file)
fid = fopen(file, 'r'); b = fread(fid, Inf, '*uint8')'; fclose(fid);
t = matlab.net.base64encode(b);
end

function t = m7dMat(vars, how)
% A .mat file with the variables of a struct as base64.
f = [tempname '.mat'];
save(f, '-struct', 'vars', how);
t = m7dBytes(f);
delete(f);
end

function out = m7dDce()
[g, nm, sd, Rg] = m7dSpec('dummy');
V = Rg .* (sd' * sd);
N = {'DrawType', 'halton', 'EvalBayesDraws', 64, 'Search', false, 'PanelIntegration', 'prior', 'EvalRandomDraws', 64, 'EvalPanelRespondents', 100, 'EvalNoiseReps', 0};
b = [0.15 1.05 0.55 -0.05 -0.25]';
A = struct('bhat', b, 'ihess', V, 'std', sqrt(diag(V)), 'LL', -321.5, 'EstimOpt', struct('NVarA', 5, 'NamesA', {nm'}, 'WTP_space', 0, 'NVarM', 0, 'NVarS', 0, ...
    'NVarNLT', 0, 'RobustStd', 0, 'NP', 120), 'diagnostics', struct('Identified', true, 'MaxNewtonStepSE', 4e-6), 'HessDiagnostics', struct('ValidInference', true));
opt = @(f, v) setfield(A, 'EstimOpt', setfield(A.EstimOpt, f, v)); %#ok<SFLD>
R = {};
M = @(s, how) {'results.mat', m7dMat(s, how), 'base64'};
W = @(r) M(struct('Results', r), '-v7');
Q = @(R, id, about, r, varargin) m7dAdd(R, id, about, g, W(r), '', N{:}, varargin{:});
R = Q(R, 'mnl', 'a multinomial logit as it is', A);
R = Q(R, 'container', 'Results with MNL0 and MNL', struct('MNL0', struct('bhat', 1, 'EstimOpt', struct()), 'MNL', A));
R = m7dAdd(R, 'v6', 'saved without compression', g, M(struct('Results', A), '-v6'), '', N{:});
R = m7dAdd(R, 'other_name', 'one variable with another name', g, M(struct('pilot', A), '-v7'), '', N{:});
R = Q(R, 'two_mnl', 'several models: MNL', struct('LC', A, 'MNL', A));
R = Q(R, 'field', 'the model named in Field', struct('LC', A, 'OTHER', setfield(A, 'bhat', b / 2)), 'Field', 'OTHER'); %#ok<SFLD>
full = A;
% str2func: an anonymous function written as @(x) x here would be saved with the path of this file.
full.R_out = {'a', 1; 'b', []; table([1; 2]), str2func('@(x) x')};
full.Tab = table([1; 2], 'VariableNames', {'z'});
full.Text = "a string";
full.When = datetime(2027, 1, 2);
full.INPUT = struct('Xa', zeros(3, 5), 'MissingInd', []);
full.EstimOpt.ParFun = @sin;
R = Q(R, 'with_objects', 'objects elsewhere in the result', struct('MNL', full));
n1 = A; n1.ihess(3, :) = NaN; n1.ihess(:, 3) = NaN; n1.std(3) = NaN;
R = Q(R, 'one_without_se', 'one coefficient without a standard error', n1);
ex = {'b_q1', 'high quality', 'Access', '-Cost (10 EUR)', 'Status quo'};
mp = struct('coefficient', {'b_q[1]', 'b_q[2]', 'b_acc', 'b_cost', 'asc_sq'}, 'estimate', ex, 'scale', {1, 1, 1, -0.1, 1});
c = A; c.EstimOpt.NamesA = ex'; c.bhat(4) = 0.5; c.ihess = V .* ([1 1 1 -10 1]' * [1 1 1 -10 1]); c.std = sqrt(diag(c.ihess));
R = Q(R, 'map', 'names of NamesA with a map', struct('MNL', c), 'Map', '<in>/map.json', '#file', {'map.json', jsonencode(mp)});
R = Q(R, 'no_diagnostics', 'an older version without diagnostics', rmfield(A, {'diagnostics', 'HessDiagnostics', 'std'}));
R = Q(R, 'single', 'numbers in single precision', setfield(A, 'bhat', single(b))); %#ok<SFLD>
R = Q(R, 'identified_number', 'Identified as a number', setfield(A, 'diagnostics', struct('Identified', 1, 'MaxNewtonStepSE', NaN))); %#ok<SFLD>
R = Q(R, 'names_strings', 'NamesA as an array of strings', opt('NamesA', string(nm')), 'Map', '<in>/map.json', '#file', ...
    {'map.json', jsonencode(struct('coefficient', nm, 'estimate', {'x1', 'x2', 'x3', 'x4', 'x5'}))});
R = Q(R, 'names_string_cells', 'strings in the cells of NamesA', opt('NamesA', cellfun(@string, nm', 'UniformOutput', false)));
R = m7dAdd(R, 'plain_struct', 'a struct with names, estimates and covariance', g, M(struct('est', struct('names', {nm}, 'estimates', b', 'covariance', V, 'source', 'typed')), '-v7'), '', N{:});
R = m7dAdd(R, 'plain_map', 'a struct with a cell array as the map', g, M(struct('est', struct('names', {[{'one'} nm(2:5)]}, 'estimates', b', 'se', sd, 'map', {{'b_q[1]', 'one', 2; 'b_q[2]', 'b_q[2]', []}})), '-v7'), '', N{:});
R = m7dAdd(R, 'plain_struct_map', 'a struct array as the map', g, M(struct('est', struct('names', {[{'one'} nm(2:5)]}, 'estimates', b', 'se', sd, 'map', struct('coefficient', {'b_q[1]', 'b_cost'}, 'estimate', {'one', 'b_cost'}))), '-v7'), '', N{:});
R = m7dAdd(R, 'table', 'a table', g, M(struct('est', table(nm', b, sd', 'VariableNames', {'name', 'estimate', 'se'})), '-v7'), '', N{:});
R = m7dAdd(R, 'v73', 'saved with -v7.3', g, M(struct('Results', A), '-v7.3'), '', N{:});
R = m7dAdd(R, 'several', 'several variables', g, M(struct('one', A, 'two', 3), '-v7'), '', N{:});
% ---- refused
R = Q(R, 'wtp_space', '', opt('WTP_space', 1));
for f = {'NVarM', 'NVarS', 'NVarNLT'}, R = Q(R, lower(f{1}), '', opt(f{1}, 2)); end
R = Q(R, 'spike', '', opt('Spike', [0; 0; 1; 0; 0]));
R = Q(R, 'expb', '', opt('ExpB', [0 1 0 0 0]));
R = Q(R, 'no_nvara', '', setfield(A, 'EstimOpt', rmfield(A.EstimOpt, 'NVarA'))); %#ok<SFLD>
R = Q(R, 'no_ihess', '', rmfield(A, 'ihess'));
R = Q(R, 'not_identified', '', setfield(A, 'diagnostics', struct('Identified', false, 'MaxNewtonStepSE', NaN))); %#ok<SFLD>
R = Q(R, 'no_inference', '', setfield(A, 'HessDiagnostics', struct('ValidInference', false))); %#ok<SFLD>
R = Q(R, 'not_converged', '', setfield(A, 'diagnostics', struct('Identified', true, 'MaxNewtonStepSE', 0.5))); %#ok<SFLD>
R = Q(R, 'not_converged_inf', '', setfield(A, 'diagnostics', struct('Identified', true, 'MaxNewtonStepSE', Inf))); %#ok<SFLD>
R = Q(R, 'robust', '', opt('RobustStd', 1));
R = Q(R, 'no_se', '', rmfield(setfield(setfield(A, 'ihess', nan(5)), 'std', nan(5, 1)), {'diagnostics', 'HessDiagnostics'})); %#ok<SFLD>
R = Q(R, 'other_size', '', setfield(A, 'bhat', (1:7)')); %#ok<SFLD>
R = Q(R, 'field_unknown', '', struct('MNL', A, 'LC', A), 'Field', 'MXL');
R = Q(R, 'several_models', '', struct('LC', A, 'HMNL', A));
R = Q(R, 'empty_names', 'no names: x1 to x5', setfield(A, 'EstimOpt', rmfield(A.EstimOpt, 'NamesA'))); %#ok<SFLD>
% ---- mixed logits
x = m7dSpec('mixed');
l = m7dSpec('lognormal');
E2 = struct('NVarA', 2, 'NamesA', {{'x'; 'minus price'}}, 'Dist', [0; -1], 'FullCov', 0);
X = struct('bhat', [0.62 0.36 -0.5 0]', 'ihess', diag([0.1 0.02 0.12 1].^2), 'EstimOpt', E2);
X.ihess(1, 3) = 0.002; X.ihess(3, 1) = 0.002;
Ln = struct('bhat', [0.5 -0.9 0 0.3]', 'ihess', diag([0.1 0.05 1 0.04].^2), 'EstimOpt', setfield(E2, 'Dist', [-1 1])); %#ok<SFLD>
mX = @(a, b, c) {'Map', '<in>/map.json', '#file', {'map.json', jsonencode(struct('coefficient', {'bx', 'bp', 'sd(bx)'}, 'estimate', {'x', 'minus price', 'sd(x)'}, 'scale', {a, b, c}))}};
mL = @(s) {'Map', '<in>/map.json', '#file', {'map.json', jsonencode(struct('coefficient', {'bx', 'bp', 'sd(bp)'}, 'estimate', {'x', 'minus price', 'sd(minus price)'}, 'scale', {1, s, 1}))}};
q = mX(1, -1, 1);
R = m7dAdd(R, 'mxl', 'a mixed logit, a negative standard deviation', x, W(struct('MXL_d', X)), '', N{:}, q{:});
q = mX(0.1, -1, -0.1);
R = m7dAdd(R, 'mxl_scaled', 'mean and spread in one unit', x, W(X), '', N{:}, q{:});
R = m7dAdd(R, 'mxl_scales', 'mean and spread in two units', x, W(X), '', N{:}, 'Map', '<in>/map.json', '#file', ...
    {'map.json', jsonencode(struct('coefficient', {'bx', 'bp', 'sd(bx)'}, 'estimate', {'x', 'minus price', 'sd(x)'}, 'scale', {0.1, -1, 1}))});
q = mL(-1);
R = m7dAdd(R, 'mxl_lognormal', 'a lognormal coefficient', l, W(Ln), '', N{:}, q{:});
q = mL(-0.1);
R = m7dAdd(R, 'mxl_lognormal_unit', 'with a unit', l, W(Ln), '', N{:}, q{:});
q = mL(1);
R = m7dAdd(R, 'mxl_sign', 'the sign of a lognormal coefficient', l, W(Ln), '', N{:}, q{:});
mn = struct('bhat', [0.5 -0.02]', 'ihess', diag([0.1 0.005].^2), 'EstimOpt', struct('NVarA', 2, 'NamesA', {{'bx'; 'bp'}}));
R = m7dAdd(R, 'levels_for_log', 'a coefficient in levels for a logarithm', l, W(mn), '', N{:});
q = mX(1, -1, 1);
R = m7dAdd(R, 'log_for_levels', 'a logarithm for a coefficient in levels', x, W(setfield(X, 'EstimOpt', setfield(E2, 'Dist', [1; -1]))), '', N{:}, q{:}); %#ok<SFLD>
R = m7dAdd(R, 'full_cov', 'correlated coefficients', x, W(setfield(X, 'EstimOpt', setfield(E2, 'FullCov', 1))), '', N{:}, q{:}); %#ok<SFLD>
R = m7dAdd(R, 'other_dist', 'another distribution', x, W(setfield(X, 'EstimOpt', setfield(E2, 'Dist', [2; -1]))), '', N{:}, q{:}); %#ok<SFLD>
R = m7dAdd(R, 'mnl_for_mixed', 'a multinomial logit for a mixed logit: the spread is kept', x, W(setfield(mn, 'bhat', [0.5 -0.2]')), '', N{:}); %#ok<SFLD>
out.runs = m7dRuns(R);
end

function out = m7dCli(here)
ex = jsondecode(fileread(fullfile(here, 'examples', 'pilot.json')));
est = {'pilot_estimates.json', fileread(fullfile(here, 'examples', 'pilot_estimates.json'))};
rp = dce_design(ex, 'Verbose', 0, 'Restarts', 1, 'Kicks', 0, 'BlockRestarts', 3);
old = {'pilot_design.csv', m7dCsv(rp.design{:, 3:end}, rp.blocks, strrep(rp.columns, '.', '_'))};
in = {est, old};
H = {'DrawType', 'halton', 'EvalBayesDraws', 256, 'BayesDraws', 32, 'BlockRestarts', 3, 'Restarts', 2, 'Kicks', 3};
U = [{'Update', '<in>/pilot_estimates.json', 'Start', '<in>/pilot_design.csv'} H];
[g, nm, sd, Rg] = m7dSpec('dummy');
cov = m7dWith(g, nm, Rg .* (sd' * sd));
[Vd, yd] = m7dCards('dummy');
cards = {'cards.csv', m7dCsv(Vd, yd, {'a_quality', 'a_access', 'a_cost', 'b_quality', 'b_access', 'b_cost'})};
sm = m7dSpec('small');
best = dce_design(sm, 'Verbose', 0, 'Method', 'exhaustive');
small = {{'est.json', m7dEst({'bx', 'bp'}, [0.8 -0.5])}, {'old.csv', m7dCsv(best.design{:, 3:end}, best.blocks, {'a_x', 'a_p', 'b_x', 'b_p'})}};
two = rmfield(ex, 'model');
two.models = {setfield(ex.model, 'name', 'first'), setfield(ex.model, 'name', 'second')}; %#ok<SFLD>
Z = {'Simulate', true, 'Respondents', 60, 'Replications', 5};
S = {'Search', false};
R = {};
R = o2Add(R, 'check_cov', 'check mode with a correlated prior', cov, '', {'Check', true});
R = o2Add(R, 'check_cov_one', 'a correlated prior of one parameter', m7dWith(g, nm(3), 0.01), '', {'Check', true});
R = o2Add(R, 'evaluate_cov', 'an evaluation with a correlated prior', cov, '<out>', {'Evaluate', '<in>/cards.csv', 'DrawType', 'halton', 'EvalBayesDraws', 256}, 'inputs', {cards});
R = o2Add(R, 'update', 'an update after a pilot', ex, '<out>', U, 'inputs', in);
R = o2Add(R, 'update_fixed_name', 'fixed priors, Name, Verbose 2', ex, '<out>', [U {'Priors', 'fixed', 'Name', 'main', 'Verbose', 2}], 'inputs', in);
R = o2Add(R, 'update_wide', 'SEMultiplier, Correlated, MaxEffect, without a search', ex, '<out>', [U S {'SEMultiplier', 2, 'Correlated', false, 'MaxEffect', 30}], 'inputs', in);
R = o2Add(R, 'update_no_old', 'without an old design', ex, '<out>', [U(1:2) H], 'inputs', in);
R = o2Add(R, 'update_kept', 'the old cards are kept', sm, '<out>', [{'Update', '<in>/est.json', 'Start', '<in>/old.csv'} H], 'inputs', small);
R = o2Add(R, 'update_simulate', 'Model of the update and SimModel of the simulation', two, '<out>', [U S Z {'Model', 2, 'SimModel', 'first', 'Seed', 4}], 'inputs', in);
R = o2Add(R, 'update_overwrite', 'files that exist, with Overwrite', ex, '<out>', [U S {'Overwrite', true}], 'inputs', in, 'pre', {{'pilot_spec.json', 'old'}, {'pilot_update.txt', 'old'}});
mp = {'map.json', '{"coefficient":"b_cost","estimate":"minus cost in tens","scale":-0.1}'};
R = o2Add(R, 'update_map_partial', 'Map and Partial', ex, '<out>', [{'Update', '<in>/e.json', 'Start', '<in>/pilot_design.csv', 'Map', '<in>/map.json', 'Partial', true} H S], ...
    'inputs', {old, mp, {'e.json', m7dEst({'b_q', 'minus cost in tens', 'speed'}, [0.5 0.6 1], 'se', [0.1 0.1 1])}});
R = o2Add(R, 'fail_without', 'an option of the update without Update', ex, '<out>', {'Priors', 'fixed', 'Partial', true});
R = o2Add(R, 'fail_empty', 'Update is empty', ex, '<out>', {'Update', ''});
R = o2Add(R, 'fail_evaluate', 'Update and Evaluate', ex, '<out>', [U {'Evaluate', '<in>/pilot_design.csv'}], 'inputs', in);
R = o2Add(R, 'fail_check', 'Update and Check', ex, '<out>', {'Update', '<in>/pilot_estimates.json', 'Check', true}, 'inputs', in);
R = o2Add(R, 'fail_exists_spec', 'the specification exists', ex, '<out>', U, 'inputs', in, 'pre', {{'pilot_spec.json', 'old'}});
R = o2Add(R, 'fail_exists_update', 'the summary exists', ex, '<out>', [U {'Name', 'second'}], 'inputs', in, 'pre', {{'second_update.txt', 'old'}});
R = o2Add(R, 'fail_nothing', 'no search and no old design', ex, '<out>', [U(1:2) H S], 'inputs', in);
R = o2Add(R, 'fail_old', 'the old design is not there', ex, '<out>', [{'Update', '<in>/pilot_estimates.json', 'Start', '<in>/none.csv'} H], 'inputs', in);
R = o2Add(R, 'fail_estimates', 'the estimates are not there', ex, '<out>', [{'Update', '<in>/none.json'} H], 'inputs', in);
R = o2Add(R, 'fail_model', 'a model that is not there', two, '<out>', [U {'Model', 'third'}], 'inputs', in);
R = o2Add(R, 'fail_simmodel', 'SimModel without a simulation', two, '<out>', [U {'SimModel', 1}], 'inputs', in);
R = o2Add(R, 'fail_option', 'a misspelt option', ex, '<out>', [U {'Restartz', 3}], 'inputs', in);
R = o2Add(R, 'fail_multiplier', 'SEMultiplier of -1', ex, '<out>', [U {'SEMultiplier', -1}], 'inputs', in);
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
recs = cell(1, numel(R));
for i = 1:numel(R)
    recs{i} = o2Run(tmp, here, R{i}, struct());
    state = 'ok';
    if ~isempty(recs{i}.error), state = recs{i}.error.identifier; end
    fprintf('REF m7d cli %-24s %s\n', R{i}.id, state);
end
out = struct();
out.runs = recs;
end

% =============================================================================
% Work package M7-B of the Python port: the criteria 'c' and 's', wtp, a criterion per model.
function refM7B(p)
% Reference numbers for the C-error, the S-error and the willingness to pay, in tests/reference/m7b.
% The specifications are in specs.json of that folder (written by make_specs.py there).
%   evaluate.json  dce_evaluate of stored designs: the result with the fields of this feature, the
%                  report, the exported files, and what dce_check says about the specification
%   check.json     dce_check of more specifications: what it says about wtp, or the error
%   gradient.json  dd_crit and dd_critgrad as the search calls them (surrogates and draws of
%                  dd_searchmodel and dd_draws): value, gradient, value after changes of the design
%   design.json    dce_design at small effort; default.json: at the default effort, with the seconds
%   panel.json     dce_design for panel models, with the blocks that MATLAB made on the way
%   ngene.json     dce_ngene of scripts that ask for these criteria, with and without 'Emulate'
%   cli.json       runs of dce_cli
% Runs when 'Only' is empty or matches 'm7b:<part>': dce_dev_reference('Only', '^m7b', 'Search', false,
% 'Out', folder) writes all parts, 'Only', 'm7b:check' one (besides errors.json and INDEX.json).
parts = {'evaluate', 'check', 'gradient', 'design', 'default', 'panel', 'ngene', 'cli'};
on = cellfun(@(q) isempty(p.Only) || ~isempty(regexp(['m7b:' q], p.Only, 'once')), parts);
if ~any(on)
    return
end
want = cell2struct(num2cell(on(:)), parts(:), 1);
here = fileparts(mfilename('fullpath'));
S = jsondecode(fileread(fullfile(here, 'tests', 'reference', 'm7b', 'specs.json')));
out = fullfile(p.Out, 'm7b');
if ~isfolder(out), mkdir(out); end
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
head = struct('toolbox', dd_version(), 'matlab', version, 'threads', maxNumCompThreads);
E = aslist(S.evaluate);

if want.evaluate
    t0 = tic;
    g = head;
    g.runs = cell(1, numel(E));
    for i = 1:numel(E)
        e = E{i};
        rec = struct('id', e.id, 'check', m7Check(e.spec));
        C = dd_compile(e.spec);
        a = nv(e.options);
        tags = reshape(cellstr(e.designs), 1, []);
        rec.designs = cell(1, numel(tags));
        for q = 1:numel(tags)
            [V, y] = valuesOf(C, m7Design(C, tags{q}));
            b = a;
            if ~isempty(y), b = [{'Blocks', y} a]; end
            r = dce_evaluate(e.spec, V, 'Verbose', 0, b{:});
            z = o1Item(r, tags{q}, q == numel(tags) || q == 2, tmp, e.sheets && q == 2, true);
            z.models = m7Models(r);
            rec.designs{q} = z;
        end
        g.runs{i} = rec;
    end
    writeJson(fullfile(out, 'evaluate.json'), g, true);
    fprintf('REF m7b evaluate: %d specifications  %6.1f s\n', numel(E), toc(t0));
end

if want.check
    L = aslist(S.check);
    g = head;
    g.runs = cell(1, numel(L));
    for i = 1:numel(L)
        g.runs{i} = struct('id', L{i}.id, 'check', m7Check(L{i}.spec));
    end
    writeJson(fullfile(out, 'check.json'), g, true);
    fprintf('REF m7b check: %d specifications\n', numel(L));
end

if want.gradient
    t0 = tic;
    g = head;
    g.options = struct('BayesDraws', 16, 'RandomDraws', 32, 'LaplaceDraws', 8, 'PanelBayesDraws', 4, 'DrawType', 'halton', 'Seed', 3);
    a = nv(g.options);
    g.runs = {};
    for i = 1:numel(E)
        if ~E{i}.gradient, continue; end
        C = dd_compile(E{i}.spec);
        o = dd_options(C.spec, 'Verbose', 0, a{:});
        Cs = dd_searchmodel(C, o);
        [DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0);
        rec = struct('id', E{i}.id);
        D = m7Design(C, 'initial');
        other = m7Design(C, 'random');
        rec.D = arr(D);
        rec.changed = {};
        for q = 1:5                      % q rows of the other design in the place of the first q rows
            D2 = D;
            D2(1:q, :) = other(1:q, :);
            rec.changed{q} = arr(D2);
        end
        rec.models = cell(1, C.M);
        for m = 1:C.M
            Mm = Cs.model(m);
            inf1 = @(Dq, rr) m7Info(Mm, Dq, DR(m), rr);
            It = inf1(D, 1:DR(m).R);
            [f, fr] = dd_crit(It, Mm, Mm.crit, DR(m));
            [G, exact] = dd_critgrad(It, Mm, Mm.crit, DR(m));
            w = struct('crit', Mm.crit, 'stat', Mm.stat, 'type', Mm.type, 'f', f, 'exact', exact);
            w.fr = arr(fr);
            w.G = arr(G);
            w.changed = arr(arrayfun(@(q) dd_crit(inf1(unarr(rec.changed{q}), 1:DR(m).R), Mm, Mm.crit, DR(m)), 1:5));
            few = 1:min(3, DR(m).R);     % as in the screening of moves: for the Laplace surrogate one average page
            w.few = dd_crit(inf1(D, few), Mm, Mm.crit, DR(m), few);
            four = 1:min(4, DR(m).R);
            w.four = dd_crit(inf1(D, four), Mm, Mm.crit, DR(m), four);
            [A, wk, idx] = dd_critvec(Mm, Mm.crit, DR(m));
            w.A = [];
            if any(strcmp(Mm.crit, {'c', 's'}))
                w.A = arr(A);
                w.w = arr(wk);
                w.idx = arr(idx);
            end
            rec.models{m} = w;
        end
        g.runs{end + 1} = rec;
    end
    writeJson(fullfile(out, 'gradient.json'), g, true);
    fprintf('REF m7b gradient: %d specifications  %6.1f s\n', numel(g.runs), toc(t0));
end

for part = {'design', 'default'}
    if ~want.(part{1}), continue; end
    t0 = tic;
    L = aslist(S.(part{1}));
    g = head;
    g.runs = cell(1, numel(L));
    for i = 1:numel(L)
        g.runs{i} = s4Design(L{i}.id, L{i}.spec, L{i}.options, false);
        fprintf('REF m7b %s %-34s %6.1f s\n', part{1}, L{i}.id, g.runs{i}.seconds);
    end
    writeJson(fullfile(out, [part{1} '.json']), g, true);
    fprintf('REF m7b %s: %d runs  %6.1f s\n', part{1}, numel(L), toc(t0));
end

if want.panel
    L = aslist(S.panel);
    g = head;
    g.runs = cell(1, numel(L));
    for i = 1:numel(L)
        rec = s4Design(L{i}.id, L{i}.spec, L{i}.options, false);
        rec.blocked = m7Blocked(L{i}.spec, L{i}.options);
        g.runs{i} = rec;
        fprintf('REF m7b panel %-28s %6.1f s  %d blockings\n', L{i}.id, rec.seconds, numel(rec.blocked));
    end
    writeJson(fullfile(out, 'panel.json'), g, true);
end

if want.ngene
    L = aslist(S.ngene);
    g = cell(1, numel(L));
    for i = 1:numel(L)
        rec = struct('id', L{i}.id, 'script', L{i}.script);
        rec.runs = cell(1, 2);
        for em = [false true]
            run = struct('emulate', em);
            try
                [spec, notes] = dce_ngene(L{i}.script, 'Emulate', em);
                run.spec = spec;
                run.notes = reshape(notes, 1, []);
                run.hash = dd_spechash(spec);
                try
                    C = dd_compile(spec);
                    run.compiledNotes = reshape(C.notes, 1, []);
                    run.crit = {C.model.crit};
                    run.stat = {C.model.stat};
                catch err
                    run.compileError = errOut(err);
                end
            catch err
                run.error = errOut(err);
            end
            rec.runs{em + 1} = run;
        end
        g{i} = rec;
    end
    writeJson(fullfile(out, 'ngene.json'), g, true);
    fprintf('REF m7b ngene: %d scripts\n', numel(L));
end

if want.cli
    L = aslist(S.cli);
    ids = cellfun(@(e) e.id, E, 'UniformOutput', false);
    g = head;
    R = {};
    for i = 1:numel(L)
        folder = '<out>';
        args = reshape(aslist(L{i}.args), 1, []);
        if strcmp(args{1}, 'Check'), folder = ''; end
        R = o2Add(R, L{i}.id, '', E{strcmp(L{i}.spec, ids)}.spec, folder, args);
    end
    g.runs = cellfun(@(r) o2Run(tmp, here, r, struct()), R, 'UniformOutput', false);
    writeJson(fullfile(out, 'cli.json'), g, true);
    fprintf('REF m7b cli: %d runs\n', numel(R));
end
end

function s = m7Check(spec)
% dce_check with the fields of this feature, or its error.
try
    info = dce_check(spec);
catch err
    s = struct('error', errOut(err));
    return
end
s = checkOut(info);
for m = 1:numel(info.models)
    mm = info.models{m};
    s.models{m}.criterion = mm.criterion;
    s.models{m}.costCoefficient = mm.costCoefficient;
    s.models{m}.wtp = reshape(mm.wtp, 1, []);
end
end

function D = m7Design(C, kind)
D = s2Random(C);
switch kind
    case 'initial'
        try
            D = dd_initial(C, RandStream('mt19937ar', 'Seed', 21));
        catch
            D = flipud(D);
        end
    case 'singular'
        D = repmat(D(1, :), C.S, 1);         % every task the same: nothing is identified
end
end

function w = m7Models(r)
% The fields of the models of a result that this feature added; the order of all fields.
w = cell(1, numel(r.models));
for m = 1:numel(r.models)
    mm = r.models(m);
    q = struct();
    for f = {'SerrorFixed', 'Sweakest', 'costCoefficient', 'Serror', 'SerrorStat', 'CerrorStat', 'criterionName'}
        q.(f{1}) = mm.(f{1});
    end
    q.CerrorFixed = arr(mm.CerrorFixed);
    q.Cerror = arr(mm.Cerror);
    q.wtp = struct('columns', {mm.wtp.Properties.VariableNames});
    for f = mm.wtp.Properties.VariableNames
        v = mm.wtp.(f{1});
        if iscell(v), q.wtp.(f{1}) = reshape(v, 1, []); else, q.wtp.(f{1}) = arr(v); end
    end
    q.fields = reshape(fieldnames(mm), 1, []);
    w{m} = q;
end
end

function It = m7Info(Mm, D, d, rr)
% Information of a design for the prior draws rr, as dd_localsearch adds it up.
I = dd_rowinfo(Mm, dd_X(Mm, D), d);
It = sum(I(:, :, :, rr), 3);
end

function blocked = m7Blocked(spec, opts)
% The designs that dce_design blocks for a specification with panel models, with the blocks that it
% makes: its steps up to the candidates (dce_design.m; as in l2Run, without the branches that these
% runs do not reach).
a = nv(opts);
C = dd_compile(spec);
o = dd_options(C.spec, 'Verbose', 0, a{:});
Cs = dd_searchmodel(C, o);
[DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0);
o.method = 'swap';
act = find(C.w > 0)';
panelIdx = act(strcmp({C.model(act).type}, 'rppanel'));
oRef = o;
oRef.Kicks = ceil(o.Kicks / 6);
oRef.Checkpoint = '';
blocked = {};
D0 = [];
if numel(act) > 1 && (isempty(o.Normalize) || o.Normalize)
    ref = ones(C.M, 1);
    for m = act
        Cm = Cs;
        Cm.w = zeros(C.M, 1);
        Cm.w(m) = 1;
        cm = dd_search(Cm, DR, oRef, D0, max(2, ceil(o.Restarts / 3)), []);
        ref(m) = cm(1).f;
        [Db, yb] = l2Block(C, cm(1).D, o);
        blocked{end + 1} = struct('in', arr(cm(1).D), 'D', arr(Db), 'y', arr(yb)); %#ok<AGROW>
    end
    Cs.w = C.w ./ ref;
elseif numel(act) > 1
    c0 = dd_search(Cs, DR, oRef, D0, max(1, ceil(o.Restarts / 4)), []);
    [Dk, yk] = l2Block(C, c0(1).D, o);
    blocked{end + 1} = struct('in', arr(c0(1).D), 'D', arr(Dk), 'y', arr(yk));
    mk = dd_measures(C, Dk, yk, o);
    kappa = ones(C.M, 1);
    for m = panelIdx
        fsur = dd_crit(dd_designinfo(Cs, m, Dk, [], DR(m), o), Cs.model(m), Cs.model(m).crit, DR(m));
        kappa(m) = mk.models(m).criterion / fsur;
    end
    Cs.w = C.w .* kappa;
    D0 = c0(1).D;
end
cand = dd_search(Cs, DR, o, D0, [], []);
for i = 1:min(o.Candidates, numel(cand))
    [Db, yb] = l2Block(C, cand(i).D, o);
    blocked{end + 1} = struct('in', arr(cand(i).D), 'D', arr(Db), 'y', arr(yb)); %#ok<AGROW>
end
end

% =============================================================================
% Integration of the work packages M7-B, M7-C and M7-D of the Python port: their features together.
function refInt(here, p)
%REFINT Reference numbers for what no work package could compare alone, folder <Out>/int.
%   noise.json    evaluations of panel models whose criterion is the C-error or the S-error (Halton draws),
%                 with the noise figure, the report and the exported files; two cases over many seeds with the
%                 default integration (compared statistically)
%   cov.json      priorCovariance with these criteria: dce_check, the prior draws and the vectors of the
%                 criterion for the specification and its search models, evaluations, searches
%   update.json   dce_update for specifications with these criteria and with wtp, in the format of m7d/update.json
%   cli.json      runs of dce_cli, in the format of o2/cli.json
%   Alone: dce_dev_reference('Only', '^int', 'Search', false, 'Out', folder), or one part with 'Only', 'int:cov'.
parts = {'noise', 'cov', 'update', 'cli'};
on = cellfun(@(q) isempty(p.Only) || ~isempty(regexp(['int:' q], p.Only, 'once')), parts);
if ~any(on), return; end
folder = fullfile(p.Out, 'int');
if ~isfolder(folder), mkdir(folder); end
made = {@() intNoise(), @() intCov(), @() intUpdate(), @() intCli(here)};
for i = find(on)
    t0 = tic;
    out = struct('toolbox', dd_version(), 'matlab', version);
    r = made{i}();
    f = fieldnames(r);
    for k = 1:numel(f), out.(f{k}) = r.(f{k}); end
    writeJson(fullfile(folder, [parts{i} '.json']), out, true);
    fprintf('REF int %-9s written, %.1f s\n', parts{i}, toc(t0));
end
end

function s = intTwice(s, c1, c2)
% The model of s listed twice, each entry with its own criterion.
m = s.model;
s = rmfield(s, 'model');
a = m; a.name = 'first'; a.criterion = c1;
b = m; b.name = 'second'; b.criterion = c2;
s.models = {a, b};
end

function w = intEvaluate(id, spec, V, y, opts, tmp, sheets)
ea = opts;
if ~isempty(y), ea = [{'Blocks', y} ea]; end
r = dce_evaluate(spec, V, 'Verbose', 0, ea{:});
w = o1Item(r, id, true, tmp, sheets, true);
w.id = id;
w.spec = spec;
w.blocks = arr(y);
w.options = simPairs(opts);
w.models = m7Models(r);
end

function out = intNoise()
tmp = tempname; mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
[n, V, y] = m7cNoiseSpec();
n.wtp = struct('cost', 'bp');
H = {'DrawType', 'halton', 'PanelIntegration', 'prior', 'EvalRandomDraws', 200};
S = {'PanelExactMax', 1, 'EvalPanelRespondents', 150};
c = n; c.criterion = 'c';
s = n; s.criterion = 's';
bc = c; bc.model.priors.bp = 'N(-0.4,0.08)'; bc.model.priors.bx = 'N(0.5,0.2)';
bs = bc; bs.criterion = 's';
bcm = bc; bcm.model.stat = 'mean';
bsm = bs; bsm.model.stat = 'mean';
rel = c; rel.wtp.weights = 'relative';
mix = n;
mix.models = {struct('name', 'MNL', 'type', 'mnl', 'utility', n.model.utility, 'priors', n.model.priors, 'criterion', 'd'), ...
    setfield(setfield(n.model, 'name', 'MXL'), 'criterion', 's')}; %#ok<SFLD>
mix = rmfield(mix, 'model');
R = {'c', c, H; 's', s, H; 'c_four', c, [H {'EvalNoiseReps', 4}]; 's_one', s, [H {'EvalNoiseReps', 1, 'Seed', 5}]; 's_off', s, [H {'EvalNoiseReps', 0}]; ...
    'c_simulated', c, [H S]; 's_simulated', s, [H S]; 'c_relative', rel, [H S]; 'bayes_c', bc, [H {'PanelBayesDraws', 5}]; 'bayes_s', bs, [H {'PanelBayesDraws', 5}]; ...
    'bayes_c_mean', bcm, [H S {'PanelBayesDraws', 4, 'EvalNoiseReps', 3}]; 'bayes_s_mean', bsm, [H S {'PanelBayesDraws', 4}]; ...
    'sum_cs', intTwice(n, 'c', 's'), [H S]; 'sum_ds', intTwice(n, 'd', 's'), [H S]; 'mnl_d_panel_s', mix, [H S]};
runs = cell(1, size(R, 1));
for i = 1:size(R, 1)
    runs{i} = intEvaluate(R{i, 1}, R{i, 2}, V, y, R{i, 3}, tmp, i <= 2);
end
% a repetition that is not finite, as in m7cNoise, with the S-error as the criterion
f = struct('alternatives', {{'a', 'b'}}, 'rows', 3, 'balance', 'none', 'dominance', false, 'criterion', 's');
f.attributes.x = [0 1 2];
f.model = struct('type', 'rppanel', 'utility', struct('a', 'bx*x', 'b', 'bx*x'), 'priors', struct('bx', 0.6), 'random', struct('bx', 'normal(0.5)'));
Vf = [0 2; 2 1; 1 0];
for seed = 1:60
    af = [H {'PanelExactMax', 1, 'EvalPanelRespondents', 2, 'EvalNoiseReps', 3, 'Seed', seed}];
    r = dce_evaluate(f, Vf, 'Verbose', 0, af{:});
    pg = r.models.panelIntegration;
    if ~isempty(pg.repetitions) && any(~isfinite(pg.repetitions.criterion)) && any(isfinite(pg.repetitions.criterion(2:end)))
        runs{end + 1} = intEvaluate('not_finite', f, Vf, [], af, tmp, false); %#ok<AGROW>
        break
    end
end
out = struct();
out.runs = runs;
L = {'listed_c', c, {}; 'simulated_s', s, {'PanelExactMax', 1, 'EvalPanelRespondents', 500}};
recs = cell(1, size(L, 1));
for i = 1:size(L, 1)
    w = struct('id', L{i, 1});
    w.spec = L{i, 2};
    w.values = arr(V);
    w.blocks = arr(y);
    w.options = simPairs(L{i, 3});
    seeds = 101:140;
    v = zeros(numel(seeds), 1);
    for k = 1:numel(seeds)
        r = dce_evaluate(L{i, 2}, V, 'Blocks', y, 'Verbose', 0, 'EvalNoiseReps', 0, 'Seed', seeds(k), L{i, 3}{:});
        v(k) = r.models.criterion;
    end
    w.criterion = arr(v);
    recs{i} = w;
end
out.seeds = recs;
end

function S = intCovSpecs()
% Specifications with a correlated prior, by name.
[g, nm, sd, R] = m7dSpec('dummy');
V = R .* (sd' * sd);
[x, nx, sx, Rx] = m7dSpec('mixed');
x.wtp = struct('cost', 'bp');
Vx = Rx .* (sx' * sx);
[l, nl, sl, Rl] = m7dSpec('lognormal');
cv = m7dWith(g, nm([4 1 5 2 3]), V([4 1 5 2 3], [4 1 5 2 3]));
S = struct();
S.c = setfield(cv, 'criterion', 'c'); %#ok<*SFLD>
S.s = setfield(cv, 'criterion', 's');
S.c_mean = S.c; S.c_mean.model.stat = 'mean';
S.s_mean = S.s; S.s_mean.model.stat = 'mean';
S.c_relative = S.c; S.c_relative.wtp = struct('cost', 'b_cost', 'parameters', {{'b_q[2]', 'b_acc'}}, 'weights', 'relative');
S.s_fixed = S.s; S.s_fixed.model.stat = 'fixed';
S.c_part = setfield(m7dWith(g, nm([5 2]), V([5 2], [5 2])), 'criterion', 'c');
S.c_part.model.priors.b_cost = 'U(-0.05, -0.01)';
S.sum_dc = intTwice(cv, 'd', 'c');
S.sum_ds = intTwice(cv, 'd', 's');
S.cross_c = setfield(m7dWith(x, nx([3 2 1]), Vx([3 2 1], [3 2 1])), 'criterion', 'c');
S.cross_c.model.type = 'rp';
S.lognormal_s = setfield(m7dWith(l, nl, Rl .* (sl' * sl)), 'criterion', 's');
S.panel_c = setfield(S.cross_c, 'model', setfield(S.cross_c.model, 'type', 'rppanel'));
S.panel_s = setfield(S.panel_c, 'criterion', 's');
end

function out = intCov()
tmp = tempname; mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
S = intCovSpecs();
ids = fieldnames(S);
[Vd, yd] = m7dCards('dummy');
[Vm, ym] = m7dCards('mixed');
ho = {'DrawType', 'halton', 'PanelIntegration', 'prior', 'EvalBayesDraws', 256, 'EvalRandomDraws', 64, 'PanelExactMax', 8, 'EvalPanelRespondents', 100};
runs = cell(1, numel(ids));
for i = 1:numel(ids)
    spec = jsondecode(jsonencode(S.(ids{i})));
    C = dd_compile(spec);
    if size(Vd, 1) == C.S, D = Vd; y = yd; else, D = Vm; y = ym; end
    w = intEvaluate(ids{i}, spec, D, y, ho, tmp, i <= 2);
    w.check = m7Check(spec);
    w.searchModels = {};
    for sg = {'', 'mnl', 'laplace', 'rp'}
        if isempty(sg{1})
            Cs = C;
        elseif strcmp(C.model(1).type, 'rppanel')
            Cs = dd_searchmodel(C, dd_options(C.spec, 'PanelSurrogate', sg{1}, 'LaplaceDraws', 8));
        else
            continue
        end
        [d, Cs] = dd_draws(Cs, 32, 8, 3, 'halton');
        q = struct('surrogate', sg{1});
        q.models = cell(1, C.M);
        for m = 1:C.M
            [A, wk, idx] = dd_critvec(Cs.model(m), Cs.model(m).crit, d(m));
            q.models{m} = struct('crit', Cs.model(m).crit, 'stat', Cs.model(m).stat, 'A', arr(A), 'w', arr(wk), 'idx', arr(idx));
        end
        w.searchModels{end + 1} = q;
    end
    runs{i} = w;
end
out.runs = runs;
so = struct('DrawType', 'halton', 'Restarts', 2, 'Kicks', 4, 'BayesDraws', 32, 'EvalBayesDraws', 128, 'BlockRestarts', 3);
out.searches = {};
for id = {'c', 's', 'c_relative', 's_mean', 'sum_dc', 'sum_ds'}
    for seed = 1:3
        o = so; o.Seed = seed;
        out.searches{end + 1} = s4Design(id{1}, jsondecode(jsonencode(S.(id{1}))), o, true);
    end
end
out.panel = {};
o = struct('DrawType', 'halton', 'PanelIntegration', 'prior', 'Restarts', 2, 'Kicks', 3, 'BayesDraws', 16, 'LaplaceDraws', 8, 'PanelBayesDraws', 4, ...
    'EvalRandomDraws', 64, 'BlockRestarts', 3, 'Seed', 1);
for id = {'panel_c', 'panel_s'}
    spec = jsondecode(jsonencode(S.(id{1})));
    rec = s4Design(id{1}, spec, o, true);
    rec.blocked = m7Blocked(spec, o);
    out.panel{end + 1} = rec;
end
end

function out = intUpdate()
[g, nm, sd, Rg] = m7dSpec('dummy');
V = Rg .* (sd' * sd);
[Vd, yd] = m7dCards('dummy');
od = m7dCsv(Vd, yd, {'a_quality', 'a_access', 'a_cost', 'b_quality', 'b_access', 'b_cost'});
H = {'DrawType', 'halton', 'EvalBayesDraws', 256, 'BayesDraws', 32, 'BlockRestarts', 3, 'Restarts', 2, 'Kicks', 3};
N = [H {'Search', false}];
b1 = [0.15 1.05 0.55 -0.05 -0.25];
J = @(varargin) {'est.json', m7dEst(varargin{:})};
E = J(nm, b1, 'covariance', V);
c = setfield(g, 'criterion', 'c');
s = setfield(g, 'criterion', 's');
rel = c; rel.wtp = struct('cost', 'b_cost', 'parameters', {{'b_q[2]', 'b_acc'}}, 'weights', 'relative');
R = {};
for seed = 1:3
    R = m7dAdd(R, sprintf('c_%d', seed), 'the C-error, covariance matrix', c, E, od, H{:}, 'Seed', seed);
    R = m7dAdd(R, sprintf('s_%d', seed), 'the S-error, covariance matrix', s, E, od, H{:}, 'Seed', seed);
end
R = m7dAdd(R, 'c_relative', 'relative weights on two ratios', rel, E, od, H{:});
R = m7dAdd(R, 'c_se', 'standard errors only', c, J(nm, b1, 'se', sd), od, H{:});
R = m7dAdd(R, 'c_fixed', 'fixed priors', c, E, od, H{:}, 'Priors', 'fixed');
R = m7dAdd(R, 's_plain', 'estimates alone become fixed priors', s, J(nm, b1), od, H{:});
R = m7dAdd(R, 's_wide', 'SEMultiplier 2, no search', s, E, od, N{:}, 'SEMultiplier', 2);
R = m7dAdd(R, 'c_no_old', 'no old design', c, E, '', H{:});
q = c; q.model.stat = 'mean';
R = m7dAdd(R, 'c_mean', 'the statistic is given', q, E, od, H{:});
q = s; q.model.stat = 'fixed';
R = m7dAdd(R, 's_stat_fixed', 'stat fixed in the specification', q, E, od, H{:});
R = m7dAdd(R, 'sum_dc', 'a weighted sum of D-error and C-error', intTwice(g, 'd', 'c'), E, od, H{:});
R = m7dAdd(R, 'sum_ds_one', 'only the second model gets the estimates', intTwice(g, 'd', 's'), E, od, H{:}, 'Model', 2);
q = g; q.wtp = 'b_cost';
R = m7dAdd(R, 'd_wtp', 'the D-error, wtp as a name', q, E, od, H{:});
q = g; q.model.wtp = struct('cost', 'b_cost', 'parameters', {{'b_acc'}}, 'weights', 3);
R = m7dAdd(R, 'd_model_wtp', 'wtp of the model', q, E, od, N{:});
mp = struct('coefficient', 'b_cost', 'estimate', 'minus cost in tens', 'scale', -0.1);
k = [1 1 1 -10 1];
R = m7dAdd(R, 'c_map', 'the cost coefficient by a map', c, J({nm{1:3}, 'minus cost in tens', nm{5}}, b1 .* k, 'covariance', V .* (k' * k), 'map', mp), od, H{:});
[x, nx, sx, Rx] = m7dSpec('mixed');
x.wtp = struct('cost', 'bp');
[Vm, ym] = m7dCards('mixed');
om = m7dCsv(Vm, ym, {'a_x', 'a_p', 'b_x', 'b_p'});
Ex = J(nx, [0.6 -0.5 0.5], 'covariance', Rx .* (sx' * sx));
P = [N {'PanelIntegration', 'prior', 'EvalRandomDraws', 64, 'PanelBayesDraws', 4}];
R = m7dAdd(R, 'panel_c', 'a panel model, evaluated only', setfield(x, 'criterion', 'c'), Ex, om, P{:});
R = m7dAdd(R, 'panel_s', 'a panel model, evaluated only', setfield(x, 'criterion', 's'), Ex, om, P{:});
[sm, ns] = deal(m7dSpec('small'), {'bx', 'bp'});
sm.criterion = 'c'; sm.wtp = struct('cost', 'bp');
best = dce_design(setfield(sm, 'model', setfield(sm.model, 'priors', struct('bx', 0.9, 'bp', -0.4))), 'Verbose', 0, 'Method', 'exhaustive');
ob = m7dCsv(best.design{:, 3:end}, best.blocks, {'a_x', 'a_p', 'b_x', 'b_p'});
R = m7dAdd(R, 'small_kept', 'the best design for the C-error is kept', sm, J(ns, [0.9 -0.4]), ob, H{:});
% ---- errors
up = b1; up(4) = 0.05;
R = m7dAdd(R, 'fail_c_sign', 'a positive cost estimate', c, J(nm, up, 'se', sd), od, H{:});
q = g; q.wtp = 'b_cost';
R = m7dAdd(R, 'fail_d_wtp_sign', 'a positive cost estimate, declared cost', q, J(nm, up, 'se', sd), od, H{:});
R = m7dAdd(R, 'fail_s_zero', 'every estimate is zero', s, J(nm, zeros(1, 5)), od, H{:});
q = rel;
R = m7dAdd(R, 'fail_relative_zero', 'a ratio of zero with relative weights', q, J(nm, [0.15 0 0.55 -0.05 -0.25]), od, H{:});
out.runs = m7dRuns(R);
end

function out = intCli(here)
tmp = tempname; mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
S = intCovSpecs();
[g, nm, sd, Rg] = m7dSpec('dummy');
[Vd, yd] = m7dCards('dummy');
[Vm, ym] = m7dCards('mixed');
cards = {'cards.csv', m7dCsv(Vd, yd, {'a_quality', 'a_access', 'a_cost', 'b_quality', 'b_access', 'b_cost'})};
panel = {'cards.csv', m7dCsv(Vm, ym, {'a_x', 'a_p', 'b_x', 'b_p'})};
est = {'est.json', m7dEst(nm, [0.15 1.05 0.55 -0.05 -0.25], 'covariance', Rg .* (sd' * sd))};
H = {'DrawType', 'halton', 'EvalBayesDraws', 256, 'BayesDraws', 32, 'BlockRestarts', 3, 'Restarts', 2, 'Kicks', 3};
U = [{'Update', '<in>/est.json', 'Start', '<in>/cards.csv'} H];
P = {'Evaluate', '<in>/cards.csv', 'DrawType', 'halton', 'PanelIntegration', 'prior', 'EvalRandomDraws', 64, 'PanelBayesDraws', 4};
R = {};
R = o2Add(R, 'check_c', 'correlated prior and the C-error', S.c, '', {'Check', true});
R = o2Add(R, 'check_sum', 'correlated priors of two models, two criteria', S.sum_dc, '', {'Check', true});
R = o2Add(R, 'check_panel_s', 'a panel model', S.panel_s, '', {'Check', true});
R = o2Add(R, 'evaluate_c', 'an evaluation', S.c, '<out>', {'Evaluate', '<in>/cards.csv', 'DrawType', 'halton', 'EvalBayesDraws', 256}, 'inputs', {cards});
R = o2Add(R, 'evaluate_panel_c', 'the noise figure of the C-error', S.panel_c, '<out>', P, 'inputs', {panel});
R = o2Add(R, 'evaluate_panel_s', 'the noise figure of the S-error', S.panel_s, '<out>', [P {'EvalNoiseReps', 4}], 'inputs', {panel});
R = o2Add(R, 'update_c', 'an update for the C-error', setfield(g, 'criterion', 'c'), '<out>', U, 'inputs', {est, cards});
R = o2Add(R, 'update_s', 'an update for the S-error', setfield(g, 'criterion', 's'), '<out>', U, 'inputs', {est, cards});
R = o2Add(R, 'update_sum', 'an update for a weighted sum', intTwice(g, 'd', 'c'), '<out>', U, 'inputs', {est, cards});
recs = cell(1, numel(R));
for i = 1:numel(R)
    recs{i} = o2Run(tmp, here, R{i}, struct());
    state = 'ok';
    if ~isempty(recs{i}.error), state = recs{i}.error.identifier; end
    fprintf('REF int cli %-24s %s\n', R{i}.id, state);
end
out = struct();
out.runs = recs;
end

% =============================================================================
% The mixed logit check (result.mxlCheck) for the Python port: dd_mxlcheck, dd_mxlcompanion, dd_mxltext, the guard.
function refMxl(cases, p, here)
%REFMXL Reference numbers for mxlcheck.py and for the guard in design.py, folder <Out>/mxl.
%   model.json    the companion model as compiled (every field that the evaluation reads), the rule and the range of
%                 every spread, for all public specifications with multinomial logits only and for those of mxSpecs
%   check.json    dd_mxlcheck for given designs with given blocks; for some of them the information matrix and the
%                 estimate that contains the simulation error (mxRaw, a copy of the local functions of dd_mxlcheck);
%                 the numbers of respondents in words (dd_people); values of MxlCheck and MxlSpread with what
%                 dd_options makes of them
%   guard.json    whole searches with 'MxlCheck', 'guard' and without it, with every distinct design of the search and
%                 the blocks that dce_design gives it, so that Python can follow the guard with MATLAB's blocks;
%                 updates after a pilot with the guard
%   cli.json      runs of dce_cli, in the format of o2/cli.json
%   files.json    evaluations and searches with the report, the advice and the exported files (o1Item)
%   Alone: dce_dev_reference('Only', '^mxl', 'Search', false, 'Out', folder), or one part with 'Only', 'mxl:guard'.
parts = {'model', 'check', 'guard', 'cli', 'files'};
on = cellfun(@(q) isempty(p.Only) || ~isempty(regexp(['mxl:' q], p.Only, 'once')), parts);
if ~any(on), return; end
folder = fullfile(p.Out, 'mxl');
if ~isfolder(folder), mkdir(folder); end
made = {@() mxModel(cases), @() mxCheck(cases, p, here), @() mxGuard(), @() mxCli(here), @() mxFiles()};
for i = find(on)
    t0 = tic;
    out = struct('toolbox', dd_version(), 'matlab', version);
    r = made{i}();
    f = fieldnames(r);
    for k = 1:numel(f), out.(f{k}) = r.(f{k}); end
    writeJson(fullfile(folder, [parts{i} '.json']), out, true);
    fprintf('REF mxl %-9s written, %.1f s\n', parts{i}, toc(t0));
end
end

function S = mxSpecs()
% Small specifications, by name; as a file of JSON would give them.
s = struct('name', 'coded', 'rows', 12, 'blocks', 3);
s.alternatives = {'a', 'b', 'sq'};
s.attributes = struct('q', [0 1 2], 'e', [0 1 2], 'acc', [0 1], 'cost', [0 10 20 40]);
s.altLevels = struct('a', struct('cost', [10 20 40]), 'b', struct('cost', [10 20 40]));
s.fixed.sq = struct('q', 0, 'e', 0, 'acc', 0, 'cost', 0);
u = 'b_q.dummy*q + b_e.effects*e + b_acc*acc + b_cost*cost + b_ac*acc*cost';
s.model = struct('type', 'mnl', 'utility', struct('a', u, 'b', u, 'sq', ['asc + ' u]), ...
    'priors', struct('b_q', [0.2 0.8], 'b_e', [0.1 0.6], 'b_acc', 0, 'b_cost', -0.03, 'b_ac', 0.004, 'asc', 0.5));
S = struct();
S.coded = s;                            % dummy and effects coding, an interaction, a zero prior, a status quo
S.bayes = s;
S.bayes.model.priors.b_e = {0.1, 'N(0.6, 0.1)'};
S.bayes.model.priors.b_acc = 'U(0, 0.4)';
S.design_unit = setfield(s, 'panelUnit', 'design'); %#ok<*SFLD>
S.known = s;
S.known.exclude = {'b_acc', 'b_cost', 'asc'};
S.known.excludeMode = 'known';
S.nuisance = S.known;
S.nuisance.excludeMode = 'nuisance';
S.two = rmfield(s, 'model');            % two multinomial logits: the first one counts
m2 = s.model;
m2.name = 'second';
m2.priors.b_cost = -0.06;
m1 = setfield(s.model, 'name', 'first');
S.two.models = {m1, m2};
S.two.weights = [1 2];
% a labelled design: the coefficients are specific to the alternatives
l = struct('name', 'labelled', 'rows', 12, 'blocks', 2);
l.alternatives = {'car', 'bus'};
l.attributes = struct('time', [40 50 60], 'fare', [1 2 3], 'seat', [0 1]);
l.model = struct('type', 'mnl', 'utility', struct('car', 'b_time*time + b_seat*seat', 'bus', 'asc + b_bus*time + b_fare*fare + b_seat*seat'), ...
    'priors', struct('b_time', -0.001, 'b_bus', -0.05, 'b_fare', -0.4, 'b_seat', 0.3, 'asc', 0.1));
S.labelled = l;
S.labelled_known = l;
S.labelled_known.exclude = {'b_fare'};
S.labelled_known.excludeMode = 'known';
S.all_known = l;                        % no coefficient is random: no check
S.all_known.exclude = {'b_time', 'b_bus', 'b_fare', 'b_seat'};
S.all_known.excludeMode = 'known';
S.one_level = l;                        % one level where the coefficient is: the range of all alternatives counts
S.one_level.attributes = struct('time', [40 50 60], 'fare', [1 2 3], 'seat', [0 1], 'wait', [5 10]);
S.one_level.fixed.car = struct('wait', 5);
S.one_level.model.utility.car = [l.model.utility.car ' + b_wait*wait'];
S.one_level.model.utility.bus = [l.model.utility.bus ' + b_wbus*wait'];
S.one_level.model.priors.b_wait = -0.05;
S.one_level.model.priors.b_wbus = -0.1;
% two alternatives, two tasks for each respondent and no priors: identified only through the differences between blocks
g = struct('name', 'pairs', 'rows', 18, 'blocks', 9);
g.alternatives = {'a', 'b'};
g.attributes = struct('x', [0 1], 'z', [0 1], 'p', [0 1], 'w', [0 1 2]);
ug = 'bx*x + bz*z + bp*p + bw*w';
g.model = struct('type', 'mnl', 'utility', struct('a', ug, 'b', ug), 'priors', struct('bx', 0, 'bz', 0, 'bp', 0, 'bw', 0));
S.pairs = g;
S.pairs24 = setfield(setfield(g, 'rows', 24), 'blocks', 12);
S.pairs12 = setfield(setfield(g, 'rows', 12), 'blocks', 6);
S.pairs_priors = g;
S.pairs_priors.model.priors = struct('bx', 0.4, 'bz', -0.3, 'bp', 0.2, 'bw', 0.5);
S.pairs_bayes = g;
S.pairs_bayes.model.priors = struct('bx', 'U(-0.1, 0.1)', 'bz', 0, 'bp', 0, 'bw', 'N(0, 0.1)');
% one task for each respondent: no design identifies the spreads; three tasks: too few sequences
n = struct('name', 'single', 'rows', 6, 'blocks', 6);
n.alternatives = {'a', 'b'};
n.attributes = struct('x', [0 1 2], 'z', [0 1]);
n.model = struct('type', 'mnl', 'utility', struct('a', 'bx*x + bz*z', 'b', 'bx*x + bz*z'), 'priors', struct('bx', 0, 'bz', 0));
S.single = n;
S.too_few = setfield(setfield(n, 'rows', 3), 'blocks', 3);
f = fieldnames(S);
for i = 1:numel(f)
    S.(f{i}) = jsondecode(jsonencode(S.(f{i})));
end
end

function [ids, specs] = mxPublic(cases)
% The public specifications that compile and have multinomial logits only.
ids = {};
specs = {};
for i = 1:numel(cases)
    spec = cases{i}.spec;
    if isfield(spec, 'type') && ~isempty(spec.type) && ~strcmpi(spec.type, 'efficient'), continue; end
    try
        C = dd_compile(spec);
    catch
        continue
    end
    if ~all(strcmp({C.model.type}, 'mnl')), continue; end
    ids{end + 1} = cases{i}.id; %#ok<AGROW>
    specs{end + 1} = spec; %#ok<AGROW>
end
end

function out = mxModel(cases)
[ids, specs] = mxPublic(cases);
S = mxSpecs();
f = fieldnames(S);
ids = [ids, f'];
specs = [specs, struct2cell(S)'];
recs = {};
for i = 1:numel(ids)
    C = dd_compile(specs{i});
    spreads = {[0.5 0.25]};
    if isfield(S, ids{i}), spreads = {[0.5 0.25], [1 0], [0 0.1]}; end
    for k = 1:numel(spreads)
        [Mm, rule, range] = dd_mxlcompanion(C, spreads{k});
        q = struct('id', ids{i}, 'spread', spreads{k});
        if k == 1, q.spec = specs{i}; end
        for g = {'type', 'P', 'Pr', 'Pt', 'Peff', 'isBayes', 'stat', 'exMode', 'crit'}
            q.(g{1}) = Mm.(g{1});
        end
        for g = {'parNames', 'parBase', 'thNames', 'thBase'}
            q.(g{1}) = reshape(Mm.(g{1}), 1, []);
        end
        for g = {'b0', 'bdist', 'rdist', 'rsign', 's0', 'sdist', 'sa', 'sb', 'ridx', 'eff', 'xs'}
            q.(g{1}) = arr(Mm.(g{1}));
        end
        q.rule = reshape(rule, 1, []);
        q.range = arr(range);
        [lo, hi] = dd_regrange(C, C.model(1), true);
        q.lo = arr(lo);
        q.hi = arr(hi);
        recs{end + 1} = q; %#ok<AGROW>
    end
end
out = struct();
out.models = recs;
end

function q = mxOne(id, spec, D, y, opts, raw)
% dd_mxlcheck for one design (level indices) and its blocks.
C = dd_compile(spec);
o = dd_options(C.spec, 'Verbose', 0, opts{:});
q = struct('id', id);
q.spec = spec;
q.D = arr(D);
q.blocks = arr(y);
q.options = reshape(opts, 1, []);
mc = dd_mxlcheck(C, D, y, o);
q.check = o1Typed(mc);
q.text = dd_mxltext(mc);
q.repeated = 0;
if ~isempty(mc) && isempty(mc.reason)
    q.repeated = mxRaw(C, D, y, o, mc);
    if raw
        [~, I, Ip] = mxRaw(C, D, y, o, mc);
        q.I = arr(I);
        q.Ip = arr(Ip);
    end
end
end

function [level, I, Ip] = mxRaw(C, D, y, o, mc)
% How often the evaluation behind a check was repeated, and its information (a copy of the local functions of dd_mxlcheck).
Mm = dd_mxlcompanion(C, o.MxlSpread);
if strcmp(C.panelUnit, 'block') && ~isempty(y)
    groups = arrayfun(@(b) find(y == b), unique(y(:))', 'UniformOutput', false);
else
    groups = {(1:size(D, 1))'};
end
T = cellfun(@numel, groups);
B = numel(groups);
X = dd_X(Mm, D);
list = Mm.J .^ T;
list(list > floor(20000 / B)) = 0;
fill = 1;
if any(list > 0), fill = max(1, min(128, floor(5000 / sum(list)))); end
level = round(log2(mc.evaluation.drawsPerSet / (8 * fill)) / 2);      % (drawsPerSet is that of the listed blocks where there are any)
if nargout < 2, return; end
Rh = 8 * 4^level;
n = round(min(8000, max(4000, 8000 * 200 / (mean(T) * Mm.Pr))));
n = max(2 * Mm.Pt, ceil(n / 2^level / B));
pts = @(n, dim, skip) min(max(mod((skip + (1:n))' .* sqrt(mxPrimes(dim)), 1), 1e-10), 1 - 1e-10);
nrm = @(u) -sqrt(2) * erfcinv(2 * u)';
d = struct('B', Mm.b0, 'Sg', Mm.s0(Mm.ridx), 'nIS', Rh, 'fill', false, 'etaSim', [], 'uSim', [], 'zIS', []);
z = nrm(pts(2^16, 2 * Mm.Pr, 0));
d.zIS = cat(3, z(1:Mm.Pr, :), z(Mm.Pr + 1:end, :));
I = zeros(Mm.Pt);
Ip = I;
skip = 0;
for g = 1:B
    d.nIS = Rh * fill;
    if list(g) == 0
        d.nIS = Rh;
        u = pts(n, Mm.Pr + T(g), skip);
        d.etaSim = nrm(u(:, 1:Mm.Pr));
        d.uSim = u(:, Mm.Pr + 1:end);
        skip = skip + n;
    end
    [Ig, ~, dg] = dd_panelinfo(Mm, X(:, :, groups{g}), d, 1, list(g));
    I = I + Ig;
    Ip = Ip + dg.pooled;
end
if mc.identified && dd_crit(I, Mm, 'd') ~= mc.Derror
    error('dce:dev:copy', 'mxRaw does not compute what dd_mxlcheck does.');
end
end

function q = mxPrimes(n)
q = primes(max(20, ceil(n * (log(n + 1) + 3) * 1.3)));
q = q(1:n);
end

function out = mxCheck(cases, p, here)
out = struct();
recs = {};
blocksOf = @(C) ceil((1:C.S)' * max(C.B, 1) / C.S);
% ---- the public specifications: a random design, and the reference design with its blocks
[ids, specs] = mxPublic(cases);
for i = 1:numel(ids)
    C = dd_compile(specs{i});
    try
        D = s2Random(C);
    catch
        D = [];
    end
    if ~isempty(D)
        recs{end + 1} = mxOne([ids{i} '-random'], specs{i}, D, blocksOf(C), {}, mod(i, 4) == 1); %#ok<AGROW>
    end
    file = fullfile(p.Out, 'designs', [ids{i} '.json']);
    if ~isfile(file), file = fullfile(here, 'tests', 'reference', 'designs', [ids{i} '.json']); end
    if isfile(file)
        g = jsondecode(fileread(file));
        if isfield(g, 'values')
            recs{end + 1} = mxOne([ids{i} '-search'], specs{i}, dd_tolevels(C, unarr(g.values), 'the design'), reshape(unarr(g.blocks), [], 1), {}, false); %#ok<AGROW>
        end
    end
end
% ---- small specifications and the shapes of a design
S = mxSpecs();
for id = {'coded', 'bayes', 'design_unit', 'known', 'nuisance', 'two', 'labelled', 'labelled_known', 'all_known', 'one_level', 'single', 'too_few'}
    C = dd_compile(S.(id{1}));
    recs{end + 1} = mxOne(id{1}, S.(id{1}), s2Random(C), blocksOf(C), {}, true); %#ok<AGROW>
end
c = S.coded;
D = s2Random(dd_compile(c));
T = {'no_blocks', [], {}; 'one_block', ones(12, 1), {}; 'unequal', [ones(9, 1); 2; 2; 2], {}; 'labels', [5 5 5 5 2 2 2 2 9 9 9 9]', {}; ...
    'spread', blocksOf(dd_compile(c)), {'MxlSpread', [0.25 0.1]}; 'spread_relative', blocksOf(dd_compile(c)), {'MxlSpread', [1 0]}; ...
    'spread_text', blocksOf(dd_compile(c)), {'MxlSpread', '[0.3, 0.5]'}; 'spread_simulated', ones(12, 1), {'MxlSpread', [2 1]}; ...
    'guard_is_report', blocksOf(dd_compile(c)), {'MxlCheck', 'guard'}; 'seed', ones(12, 1), {'Seed', 77, 'DrawType', 'halton'}; ...
    'off', blocksOf(dd_compile(c)), {'MxlCheck', 'off'}};
for i = 1:size(T, 1)
    recs{end + 1} = mxOne(['coded-' T{i, 1}], c, D, T{i, 2}, T{i, 3}, any(strcmp(T{i, 1}, {'no_blocks', 'unequal'}))); %#ok<AGROW>
end
long = S.labelled;                      % at most 100 tasks for a respondent
long.rows = 101;
DL = s2Random(dd_compile(long));
recs{end + 1} = mxOne('tasks_101', long, DL, ones(101, 1), {}, false);
long.rows = 100;
recs{end + 1} = mxOne('tasks_100', long, DL(1:100, :), ones(100, 1), {}, false);
long.rows = 101;
recs{end + 1} = mxOne('tasks_101_blocks', long, DL, [ones(51, 1); 2 * ones(50, 1)], {}, false);
% one task repeated: nothing at all is known about some parameters
recs{end + 1} = mxOne('coded-one_task', c, repmat(D(1, :), 12, 1), blocksOf(dd_compile(c)), {}, true);
% a mixed logit of its own: no check
w = S.pairs_priors;
w.model.type = 'rppanel';
w.model.random = struct('bx', 'normal(0.3)');
recs{end + 1} = mxOne('own_mixed_logit', w, s2Random(dd_compile(w)), blocksOf(dd_compile(w)), {}, false);
% ---- designs for which the evaluation is repeated: two tasks for each respondent
rs = RandStream('mt19937ar', 'Seed', 20270102);
count = zeros(2, 3);                    % not identified and identified, after 0, 1 and 2 repetitions
for id = {'pairs', 'pairs24', 'pairs12', 'pairs_priors', 'single'}
    for group = {'block', 'design'}
        s = S.(id{1});
        s.panelUnit = group{1};
        C = dd_compile(s);
        for k = 1:5
            if count(1, 3) >= 4 && count(2, 1) >= 4 && count(2, 2) >= 1, break; end     % enough of each kind that occurs
            all2 = cell(1, C.K);
            for a = 1:C.K, all2{a} = randi(rs, C.L(a), C.S, 1); end
            D = cell2mat(all2);
            q = mxOne(sprintf('%s-%s-%d', id{1}, group{1}, k), s, D, blocksOf(C), {}, k <= 2);
            if ~isstruct(q.check), continue; end
            a = 1 + q.check.identified.data;
            if count(a, q.repeated + 1) < 4
                count(a, q.repeated + 1) = count(a, q.repeated + 1) + 1;
                recs{end + 1} = q; %#ok<AGROW>
            end
        end
    end
end
fprintf('REF mxl check: not identified after 0, 1, 2 repetitions %s; identified %s\n', mat2str(count(1, :)), mat2str(count(2, :)));
out.runs = recs;
v = [0 1 57 12214 99999.4 999999 999999.6 1e6 1.96e6 12345678 999.4e6 999.6e6 1e9 5.6e10 1.234e15 Inf];
out.people = struct('n', arr(v));
out.people.text = arrayfun(@dd_people, v, 'UniformOutput', false);
% ---- the options
T = {'MxlCheck', 'report'; 'MxlCheck', 'OFF'; 'MxlCheck', 'Guard'; 'MxlCheck', 'yes'; 'MxlCheck', true; 'MxlCheck', ''; 'MxlCheck', 1; 'MxlCheck', []; ...
    'MxlSpread', [0.3 0.1]; 'MxlSpread', [1 0]; 'MxlSpread', [0 0.25]; 'MxlSpread', '0.5 0.25'; 'MxlSpread', '[0.3, 0.1]'; 'MxlSpread', ' 1;0 '; ...
    'MxlSpread', '0.5,0.25'; 'MxlSpread', '1e-1 .2'; 'MxlSpread', 0.5; 'MxlSpread', [0 0]; 'MxlSpread', [-1 0.2]; 'MxlSpread', '0.5'; ...
    'MxlSpread', 'half'; 'MxlSpread', '0.5 x'; 'MxlSpread', '1 2 3'; 'MxlSpread', ''; 'MxlSpread', 'inf 1'; 'MxlSpread', [1 2 3]; 'MxlSpread', [true true]; 'MxlSpread', []};
ops = cell(1, size(T, 1));
for i = 1:size(T, 1)
    q = struct('name', T{i, 1}, 'value', T{i, 2}, 'identifier', '', 'message', '', 'result', []);
    try
        o = dd_options(struct(), T{i, 1}, T{i, 2});
        q.result = o.(T{i, 1});
    catch err
        q.identifier = err.identifier;
        q.message = err.message;
    end
    ops{i} = q;
end
out.options = ops;
end

function q = mxSearch(id, spec, opts)
% dce_design without and with the guard, and the designs that the guard can look at, with their blocks.
q = struct('id', id, 'spec', spec, 'options', opts);
q.report = mxResult(spec, opts);
opts.MxlCheck = 'guard';
q.guard = mxResult(spec, opts);
q.candidates = {};
if isfield(spec, 'model') && ~isfield(opts, 'DrawType')     % one model with fixed priors: dce_design does nothing between the search and the guard
    q.candidates = mxCandidates(spec, opts, []);
end
end

function s = mxResult(spec, opts)
a = nv(opts);
r = dce_design(spec, 'Verbose', 0, a{:});
s = s4Result(r);
s.check = o1Typed(r.mxlCheck);
s.text = dd_mxltext(r.mxlCheck);
end

function w = mxCandidates(spec, opts, D0)
% The distinct designs of the search of dce_design, best first, each with the blocks that dce_design gives it (sorted
% by block). For a specification with fixed priors: with Bayesian priors dce_design goes on from them.
[C, Cs, DR, o, pool] = s4Setup(spec, opts);
cand = dd_search(Cs, DR, o, D0, [], pool);
w = cell(1, numel(cand));
for i = 1:numel(cand)
    [D, y] = l2Block(C, cand(i).D, o);
    w{i} = struct('f', cand(i).f, 'D', arr(cand(i).D), 'sorted', arr(D), 'blocks', arr(y));
end
end

function out = mxGuard()
S = mxSpecs();
o = struct('Kicks', 20, 'Restarts', 6, 'Parallel', false, 'BlockRestarts', 5);
few = struct('Kicks', 1, 'Restarts', 2, 'Parallel', false, 'BlockRestarts', 2);
small = struct('Kicks', 4, 'Restarts', 2, 'Parallel', false, 'BlockRestarts', 3);
two = setfield(o, 'Candidates', 2);         % fewer candidates than starts, so that the guard goes on to designs held in reserve
ho = setfield(setfield(setfield(small, 'DrawType', 'halton'), 'BayesDraws', 32), 'EvalBayesDraws', 128);
J = {'binds_18', S.pairs, o; 'binds_24', S.pairs24, o; 'binds_12', S.pairs12, o; 'seed2', S.pairs, setfield(o, 'Seed', 2); ...
    'seed3', S.pairs, setfield(o, 'Seed', 3); 'seed4', S.pairs24, setfield(o, 'Seed', 4); 'reserve_24', S.pairs24, setfield(two, 'Seed', 2); ...
    'reserve_12', S.pairs12, setfield(two, 'Restarts', 12); 'kept', S.coded, small; 'kept_labelled', S.labelled, small; 'kept_two_models', S.two, small; ...
    'priors', S.pairs_priors, small; 'nothing_passes', S.single, few; 'too_few', S.too_few, few; 'bayes', S.bayes, ho};
runs = cell(1, size(J, 1));
for i = 1:size(J, 1)
    t0 = tic;
    runs{i} = mxSearch(J{i, 1}, J{i, 2}, J{i, 3});
    g = runs{i}.guard.check.guard;
    fprintf('REF mxl guard %-16s best identified %d; checked %d, passed %d, changed %d, loss %.3g  %5.1f s\n', J{i, 1}, runs{i}.report.check.identified.data, ...
        g.designsChecked.data, g.passed.data, g.changedDesign.data, g.loss.data, toc(t0));
end
out = struct();
out.runs = runs;
% ---- an update after a pilot: the old cards are the best design and do not identify the mixed logit
ups = {};
for i = 1:size(J, 1)
    r = runs{i};
    if ~strncmp(J{i, 1}, 'binds', 5) && ~strncmp(J{i, 1}, 'seed', 4) || ~r.guard.check.guard.changedDesign.data, continue; end
    spec = J{i, 2};
    C = dd_compile(spec);
    est = struct('names', {C.model.parNames}, 'estimates', zeros(1, 4), 'se', 0.1 * ones(1, 4));
    nm = strrep(C.colName, '.', '_');
    old = array2table([(1:C.S)' unarr(r.report.blocks) unarr(r.report.values)], 'VariableNames', [{'Task', 'Block'} nm]);
    for how = {'guard', 'report'}
        a = nv(setfield(J{i, 3}, 'MxlCheck', how{1}));
        u = dce_update(spec, est, old, 'Priors', 'fixed', 'Verbose', 0, a{:});
        q = struct('id', [J{i, 1} '-' how{1}], 'spec', spec, 'options', setfield(J{i, 3}, 'MxlCheck', how{1}));
        q.estimates = struct('names', {reshape(est.names, 1, [])}, 'estimates', est.estimates, 'se', est.se);
        q.blocks = r.report.blocks;
        q.values = r.report.values;
        q.out = m7dOut(u);
        q.oldCheck = o1Typed(u.old.mxlCheck);
        q.newCheck = o1Typed(u.new.mxlCheck);
        q.candidates = mxCandidates(u.spec, q.options, unarr(r.report.levels));
        ups{end + 1} = q; %#ok<AGROW>
        fprintf('REF mxl update %-20s kept %d, notes %d\n', q.id, u.kept, numel(u.notes));
    end
end
out.updates = ups;
end

function t = mxCards(spec, D, y)
% The text of a csv file with a design (level indices) and its blocks.
C = dd_compile(spec);
V = mxValues(C, D);
t = m7dCsv(V, y, strrep(C.colName, '.', '_'));
end

function V = mxValues(C, D)
V = zeros(size(D));
for k = 1:C.K
    V(:, k) = C.LV{k}(D(:, k));
end
end

function out = mxCli(here)
tmp = tempname; mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
S = mxSpecs();
card = @(s) {'cards.csv', mxCards(s, s2Random(dd_compile(s)), ceil((1:s.rows)' * s.blocks / s.rows))};
E = {'Evaluate', '<in>/cards.csv'};
G = {'Restarts', 2, 'Kicks', 4, 'BlockRestarts', 3};
n0 = rmfield(S.coded, 'blocks');         % no blocks: nothing depends on the blocking search
bad = S.single;
bad.search = struct('MxlCheck', 'off');
spread = S.coded;
spread.search = struct('MxlSpread', [0.25 0.1]);
pilot = '<root>/examples/pilot.json';
R = {};
R = o2Add(R, 'evaluate', 'an evaluation', S.coded, '<out>', E, 'inputs', {card(S.coded)});
R = o2Add(R, 'evaluate_spread', 'the spreads as one word', S.coded, '<out>', [E {'MxlSpread', '0.25 0.1'}], 'inputs', {card(S.coded)});
R = o2Add(R, 'evaluate_spread_brackets', 'the spreads in brackets', S.coded, '<out>', [E {'MxlSpread', '[1,0]'}], 'inputs', {card(S.coded)});
R = o2Add(R, 'evaluate_spread_search', 'the spreads in the search block of the specification', spread, '<out>', E, 'inputs', {card(spread)});
R = o2Add(R, 'evaluate_off', 'without the check', S.coded, '<out>', [E {'MxlCheck', 'off'}], 'inputs', {card(S.coded)});
R = o2Add(R, 'evaluate_off_search', 'without the check, in the specification', bad, '<out>', E, 'inputs', {card(bad)});
R = o2Add(R, 'evaluate_guard', 'guard does what report does', S.labelled, '<out>', [E {'MxlCheck', 'guard'}], 'inputs', {card(S.labelled)});
R = o2Add(R, 'evaluate_bayes', 'Bayesian priors', S.bayes, '<out>', [E {'DrawType', 'halton', 'EvalBayesDraws', 64}], 'inputs', {card(S.bayes)});
R = o2Add(R, 'evaluate_not_identified', 'no usable information on the spreads', S.single, '<out>', E, 'inputs', {card(S.single)});
R = o2Add(R, 'evaluate_too_few', 'too few choice sequences', S.too_few, '<out>', E, 'inputs', {card(S.too_few)});
R = o2Add(R, 'evaluate_verbose', 'Verbose 1 prints the report with the check', S.two, '<out>', [E {'Verbose', 1}], 'inputs', {card(S.two)});
R = o2Add(R, 'generate', 'a design without blocks', n0, '<out>', G);
R = o2Add(R, 'generate_guard', 'the guard, a design without blocks', n0, '<out>', [G {'MxlCheck', 'GUARD'}]);
R = o2Add(R, 'generate_off', 'without the check', n0, '<out>', [G {'MxlCheck', 'off'}]);
R = o2Add(R, 'simulate', 'an evaluation with a simulation', S.labelled, '<out>', [E {'Simulate', true, 'Respondents', 300, 'Replications', 20}], 'inputs', {card(S.labelled)});
R = o2Add(R, 'fail_check', 'a value that MxlCheck cannot take', pilot, '<out>', {'MxlCheck', 'yes'});
R = o2Add(R, 'fail_check_true', 'MxlCheck true', pilot, '<out>', {'MxlCheck', true});
R = o2Add(R, 'fail_spread_one', 'one number', pilot, '<out>', {'MxlSpread', 0.5});
R = o2Add(R, 'fail_spread_text', 'no numbers', pilot, '<out>', {'MxlSpread', 'half a unit'});
R = o2Add(R, 'fail_spread_zero', 'both numbers zero', pilot, '<out>', {'MxlSpread', '0 0'});
R = o2Add(R, 'fail_spread_negative', 'a negative number', pilot, '<out>', [E {'MxlSpread', '-1 0.2'}], 'inputs', {card(S.coded)});
recs = cell(1, numel(R));
for i = 1:numel(R)
    recs{i} = o2Run(tmp, here, R{i}, struct());
    state = 'ok';
    if ~isempty(recs{i}.error), state = recs{i}.error.identifier; end
    fprintf('REF mxl cli %-24s %s\n', R{i}.id, state);
end
out = struct();
out.runs = recs;
end

function out = mxFiles()
tmp = tempname; mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
S = mxSpecs();
big = S.coded;                          % one small prior: many times the respondents of the multinomial logit
big.model.priors.b_ac = 0.05;
big.model.priors.b_cost = -0.05;
far = S.labelled;                       % spreads that need millions of respondents
L = {'coded', S.coded, {}; 'bayes', S.bayes, {'DrawType', 'halton', 'EvalBayesDraws', 64}; 'known', S.known, {}; 'nuisance', S.nuisance, {}; 'two', S.two, {}; ...
    'labelled', S.labelled, {}; 'single', S.single, {}; 'too_few', S.too_few, {}; 'many', big, {'MxlSpread', [0.1 0.05]}; 'millions', far, {'MxlSpread', [0.001 0.001]}; ...
    'off', S.coded, {'MxlCheck', 'off'}};
runs = cell(1, size(L, 1));
for i = 1:size(L, 1)
    s = L{i, 2};
    C = dd_compile(s);
    V = mxValues(C, s2Random(C));
    y = ceil((1:C.S)' * C.B / C.S);
    r = dce_evaluate(s, V, 'Blocks', y, 'Verbose', 0, L{i, 3}{:});
    w = o1Item(r, L{i, 1}, true, tmp, true, true);
    w.id = L{i, 1};
    w.spec = s;
    w.blocks = arr(y);
    w.options = reshape(L{i, 3}, 1, []);
    w.models = m7Models(r);
    w.check = o1Typed(r.mxlCheck);
    runs{i} = w;
end
% ---- results of the guard: the lines and the advice for the three ways it can end
o = {'Verbose', 0, 'Kicks', 20, 'Restarts', 6, 'Parallel', false, 'BlockRestarts', 5, 'MxlCheck', 'guard'};
few = {'Verbose', 0, 'Kicks', 1, 'Restarts', 2, 'Parallel', false, 'BlockRestarts', 2, 'MxlCheck', 'guard'};
L = {'guard_kept', S.coded, few; 'guard_18', S.pairs, o; 'guard_24', S.pairs24, o; 'guard_12', S.pairs12, o; 'guard_nothing', S.single, few; 'guard_too_few', S.too_few, few};
for i = 1:size(L, 1)
    r = dce_design(L{i, 2}, L{i, 3}{:});
    w = o1Item(r, L{i, 1}, true, tmp, true, true);
    w.id = L{i, 1};
    w.spec = L{i, 2};
    w.options = reshape(L{i, 3}, 1, []);
    w.models = m7Models(r);
    w.check = o1Typed(r.mxlCheck);
    runs{end + 1} = w; %#ok<AGROW>
end
out = struct();
out.runs = runs;
end
