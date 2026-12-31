function T = bench_speed(varargin)
%BENCH_SPEED Timing set of the design search, and a check that designs stay the same.
%
%   T = BENCH_SPEED() runs dce_design on seven gold specifications of
%   tests/ai_tasks/tasks.json (t01 small with fixed priors, t05 Bayesian
%   priors, t06 constraints, t08 labelled alternatives, t09 panel mixed
%   logit, t10 two models, t23 large) with fixed numbers of starts and rounds
%   and seed 1. With these the search does the same work on every computer and
%   in every version of the toolbox that returns the same designs, so the
%   seconds can be compared.
%
%   T = BENCH_SPEED('Set', 'designs') runs a wider and quicker set that goes
%   through every branch of the search: fixed and Bayesian priors (mean and
%   median), a panel model with each surrogate, a cross-sectional mixed logit,
%   two models, constraints, a limit on the choice probabilities, level
%   frequencies with room (whole tasks are replaced), Schedule 'adaptive', a
%   starting design, the A-error, the C-error and the S-error (also next to
%   the D-error in one search), parameters left out of the criterion,
%   FullCheck. Run it before and after a change of
%   the search and compare the tables: isequal(T1.Levels, T2.Levels) says
%   whether the designs are the same, T1.Objective == T2.Objective and
%   T1.Evaluations == T2.Evaluations whether the search took the same path.
%
%   Options (name, value):
%     'Set'     'timing' (default) or 'designs'
%     'Cases'   names of the cases to run (default: all of the set)
%     'Seeds'   seeds (default 1; 'designs': 1:3)
%     'Repeat'  runs of every case and seed (default 1); the table has one
%               row per run, in the order case, seed, run
%     'File'    write the table (without the level matrices) as CSV
%
%   Columns: Case, Seed, Run, Seconds (of dce_design), SearchSeconds (inside
%   the main search; NaN where the toolbox does not report it), Evaluations
%   (moves whose criterion was computed), Moves (moves made), Objective,
%   Design (checksum of the level matrix and the blocks), Levels (the level
%   matrix, rows sorted by block as in the result).
%
%   Timing needs a quiet computer: one MATLAB at a time, one thread
%   (maxNumCompThreads(1)), several runs, the median.

p = struct('Set', 'timing', 'Cases', {{}}, 'Seeds', [], 'Repeat', 1, 'File', '');
for i = 1:2:numel(varargin)
    name = char(varargin{i});
    hit = strcmpi(name, fieldnames(p));
    if ~any(hit)
        error('dce:bench:option', 'Unknown option ''%s''.', name);
    end
    f = fieldnames(p);
    p.(f{hit}) = varargin{i + 1};
end
here = fileparts(mfilename('fullpath'));
tasks = jsondecode(fileread(fullfile(here, 'ai_tasks', 'tasks.json')));
if ~iscell(tasks)
    tasks = num2cell(tasks);
end
ids = cellfun(@(t) t.id(1:3), tasks, 'UniformOutput', false);
gold = @(id) tasks{strcmp(ids, id)}.gold;

switch lower(char(p.Set))
    case 'timing'
        % name, specification, options
        cases = {
            't01_small',     gold('t01'), {'Restarts', 12, 'Kicks', 240}
            't05_bayes',     gold('t05'), {'Restarts', 4,  'Kicks', 12}
            't06_constr',    gold('t06'), {'Restarts', 12, 'Kicks', 240}
            't08_labelled',  gold('t08'), {'Restarts', 12, 'Kicks', 240}
            't09_panel',     gold('t09'), {'Restarts', 4,  'Kicks', 30}
            't10_twomodels', gold('t10'), {'Restarts', 4,  'Kicks', 30}
            't23_large',     gold('t23'), {'Restarts', 4,  'Kicks', 60}};
        if isempty(p.Seeds), p.Seeds = 1; end
    case 'designs'
        cases = designCases(gold);
        if isempty(p.Seeds), p.Seeds = 1:3; end
    otherwise
        error('dce:bench:option', 'Set must be ''timing'' or ''designs''.');
end
if ~isempty(p.Cases)
    want = cellstr(p.Cases);
    keep = false(size(cases, 1), 1);
    for i = 1:numel(want)
        hit = strncmpi(cases(:, 1), want{i}, numel(want{i}));
        if ~any(hit)
            error('dce:bench:option', 'Unknown case ''%s''. Cases: %s.', want{i}, strjoin(cases(:, 1)', ', '));
        end
        keep = keep | hit;
    end
    cases = cases(keep, :);
end

n = size(cases, 1) * numel(p.Seeds) * p.Repeat;
T = table('Size', [n 10], 'VariableTypes', {'string', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'string', 'cell'}, ...
    'VariableNames', {'Case', 'Seed', 'Run', 'Seconds', 'SearchSeconds', 'Evaluations', 'Moves', 'Objective', 'Design', 'Levels'});
% one short search first, so that no case pays for loading the functions
dce_design(cases{1, 2}, 'Verbose', 0, 'Parallel', false, 'Restarts', 1, 'Kicks', 2);
i = 0;
for c = 1:size(cases, 1)
    for seed = p.Seeds(:)'
        for run = 1:p.Repeat
            i = i + 1;
            opt = cases{c, 3};
            if any(strcmp(opt, 'Start')) && isa(opt{find(strcmp(opt, 'Start')) + 1}, 'function_handle')
                k = find(strcmp(opt, 'Start')) + 1;
                opt{k} = opt{k}(seed);
            end
            t = tic;
            r = dce_design(cases{c, 2}, 'Verbose', 0, 'Parallel', false, 'Seed', seed, opt{:});
            T.Seconds(i) = toc(t);
            T.Case(i) = cases{c, 1};
            T.Seed(i) = seed;
            T.Run(i) = run;
            T.SearchSeconds(i) = NaN;
            if isstruct(r.search.schedule) && isfield(r.search.schedule, 'seconds')
                T.SearchSeconds(i) = r.search.schedule.seconds;
            end
            T.Evaluations(i) = r.search.evaluations;
            T.Moves(i) = r.search.moves;
            T.Objective(i) = r.objective;
            T.Design(i) = checksum([r.levels(:); r.blocks(:)]);
            T.Levels{i} = [r.blocks r.levels];
            fprintf('%-16s seed %d run %d  %7.2f s (search %7.2f s)  %8d evaluations  objective %.10g  design %s\n', ...
                T.Case(i), seed, run, T.Seconds(i), T.SearchSeconds(i), T.Evaluations(i), T.Objective(i), T.Design(i));
        end
    end
end
if ~isempty(p.File)
    writetable(removevars(T, 'Levels'), p.File);
    d = dir(p.File);
    fprintf('Results saved to: %s\n', fullfile(d(1).folder, d(1).name));
end
end

% =============================================================================
function cases = designCases(gold)
% Small searches that together use every branch of the local search, of the
% row exchange and of the schedule.
t01 = gold('t01');
t05 = gold('t05');
t09 = gold('t09');
quick = {'Restarts', 4, 'Kicks', 24};

room = t01;                                  % level frequencies with room: whole tasks are replaced
room.frequency.trees = struct('min', 5, 'max', 11);
room.frequency.cost = struct('min', 3, 'max', 9);

none = gold('t06');                          % no level balance at all, with constraints
none.balance = 'none';

med = t05;                                   % median over prior draws: the bound only ranks the moves
med.model.stat = 'median';

aerr = gold('t08');
aerr.criterion = 'a';

nuis = t01;                                  % a constant outside the criterion (nuisance parameter)
nuis.constants = false;

known = t05;                                 % a parameter treated as known, Bayesian priors
known.exclude = {'asc_sq'};
known.excludeMode = 'known';

rp = t09;                                    % cross-sectional mixed logit
rp.model.type = 'rp';

bayesPanel = t09;                            % panel model with Bayesian priors
bayesPanel.model.priors.b_q = 'N(0.50, 0.15)';
bayesPanel.model.priors.b_cost = 'N(-0.03, 0.01)';

hotel = struct('alternatives', {{'hotel1', 'hotel2'}}, 'rows', 18, 'blocks', 3);   % dummy coding, a scenario variable, constraints
hotel.attributes = struct('purpose', [0 1], 'price', [240 180 120], 'stars', [1 3 5], 'meals', [0 1 2], 'pool', [0 1]);
hotel.scenario = {'purpose'};
u = 'b_price*price + b_stars.dummy*stars + b_meals.dummy*meals + b_pool.dummy*pool + b_pp*price*purpose';
hotel.model.utility = struct('hotel1', u, 'hotel2', u);
hotel.model.priors = struct('b_price', -0.02, 'b_stars', [0.4 0.7], 'b_meals', [0.3 0.8], 'b_pool', 0.3);
hotel.reject = {'hotel1.price == 120 & hotel1.stars == 5', 'hotel2.price == 120 & hotel2.stars == 5'};

cerr = t01;                                  % C-error (willingness to pay) and S-error (sample size): general functions
cerr.criterion = 'c';
cerr.wtp = 'b_cost';
serr = t01;
serr.criterion = 's';
mD = t01.model;                              % the same model with two criteria: quick and general path in one search
mD.name = 'D';
mC = t01.model;
mC.name = 'C';
mC.criterion = 'c';
dc = rmfield(t01, 'model');
dc.models = {mD, mC};
dc.weights = [1 1];
dc.wtp = 'b_cost';
bayesC = t05;                                % Bayesian C-error (median over the prior draws)
bayesC.criterion = 'c';
bayesC.wtp = 'b_cost';

cases = {
    'fixed',          t01,          quick
    'bayes',          t05,          {'Restarts', 2, 'Kicks', 6}
    'bayes_median',   med,          {'Restarts', 2, 'Kicks', 6}
    'bayes_known',    known,        {'Restarts', 2, 'Kicks', 6}
    'bayes_fullcheck', t05,         {'Restarts', 2, 'Kicks', 4, 'FullCheck', true, 'BayesDraws', 32}
    'constraints',    gold('t06'),  quick
    'hotel',          hotel,        quick
    'labelled',       gold('t08'),  quick
    'maxprob',        gold('t19'),  quick
    'a_error',        aerr,         quick
    'c_error',        cerr,         quick
    's_error',        serr,         quick
    'd_plus_c',       dc,           {'Restarts', 3, 'Kicks', 12}
    'bayes_c',        bayesC,       {'Restarts', 2, 'Kicks', 6}
    'nuisance',       nuis,         quick
    'room',           room,         quick
    'no_balance',     none,         quick
    'room_rowonly',   room,         {'Restarts', 4, 'Kicks', 24, 'Method', 'rowexchange'}
    'room_bayes',     setfield(t05, 'balance', 'none'), {'Restarts', 2, 'Kicks', 4} %#ok<SFLD>
    'panel',          t09,          {'Restarts', 3, 'Kicks', 12}
    'panel_mnl',      t09,          {'Restarts', 3, 'Kicks', 12, 'PanelSurrogate', 'mnl'}
    'panel_rp',       t09,          {'Restarts', 2, 'Kicks', 4, 'PanelSurrogate', 'rp', 'PanelPolish', 0}
    'panel_bayes',    bayesPanel,   {'Restarts', 2, 'Kicks', 6, 'PanelBayesDraws', 4, 'EvalPanelRespondents', 1000}
    'rp',             rp,           {'Restarts', 2, 'Kicks', 4}
    'two_models',     gold('t10'),  {'Restarts', 3, 'Kicks', 12}
    'adaptive',       t01,          {'Restarts', 6, 'Kicks', 36, 'Schedule', 'adaptive'}
    'start',          t01,          {'Restarts', 3, 'Kicks', 24, 'Start', @(seed) startDesign(t01, seed)}
    'large',          gold('t23'),  {'Restarts', 2, 'Kicks', 8}};
end

function D = startDesign(spec, seed)
% A design of the same specification from a short search with another seed.
r = dce_design(spec, 'Verbose', 0, 'Parallel', false, 'Seed', 100 + seed, 'Restarts', 1, 'Kicks', 0);
D = r.design;
end

function h = checksum(v)
% Order-dependent checksum of a vector of small integers (polynomial hash).
q = 4294967291;                              % largest prime below 2^32
h = 7;
for i = 1:numel(v)
    h = mod(h * 1000003 + double(v(i)) + 1, q);
end
h = string(sprintf('%08x', h));
end
