function [cand, log, nLeftOut, info] = dd_search(C, DR, o, D0, nRestarts, pool)
%DD_SEARCH Multi-start search. Internal.
%   1. Each start: a random feasible design (start 1 uses D0 when given) and a
%      local optimisation.
%   2. The best starts go on: the design is perturbed by a few random
%      exchanges, optimised again, and kept if it is better (iterated local
%      search). The four best designs get a quarter of o.Kicks such rounds, the
%      two that are then best another quarter, and the best of all the rest; each
%      stage ends early when half of its rounds in a row bring nothing.
%      Local optima are many and the good ones lie close to each other, so the
%      same time spent on new random starts gains much less.
%   3. The o.Candidates best designs are optimised once more, now with a look
%      at every move that could still improve them (see dd_localsearch).
%   Every start, and every start in every stage of 2, draws from its own
%   substream of one generator, so the result does not depend on whether they
%   run in parallel.
%
%   The local optimisation follows o.method:
%     'swap'         exchanges within columns and level changes (dd_localsearch)
%     'rowexchange'  replacement of whole tasks from the candidate pool
%     'both'         the two in turn until neither finds an improvement
%   cand: distinct designs sorted by objective (fields D, f). log: per start.
%   Starts for which dd_initial finds no design within the constraints and level
%   frequencies are left out (nLeftOut: how many). It is an error when that
%   happens to the first third of them, at least four (each takes long to fail).
%   info: how the rounds were shared (schedule, rounds, kickRounds, agreed,
%   extended, chains) and the seconds that the search took.
%
%   dd_fastplan prepares, once for the search, what the local searches would
%   otherwise work out again at every call (C.fast).

tSearch = tic;
if nargin < 5 || isempty(nRestarts)
    nRestarts = o.Restarts;
end
if nargin < 6
    pool = [];
end
nW = 0;
if isequal(o.Parallel, true) || (ischar(o.Parallel) && strcmpi(o.Parallel, 'on'))
    if exist('gcp', 'file') ~= 2
        dd_err('options:parallel', 'Parallel = true needs the Parallel Computing Toolbox. Leave Parallel at ''auto'' or set it to false.');
    end
    p = gcp();
    nW = p.NumWorkers;
elseif ischar(o.Parallel) && strcmpi(o.Parallel, 'auto')
    % without the Parallel Computing Toolbox (or a licence for it) there is no
    % pool to use, and the starts run one after another
    try
        p = gcp('nocreate');
        if ~isempty(p)
            nW = p.NumWorkers;
        end
    catch
    end
end
% what the local searches can work out once (see dd_fastplan); with a pool the table of
% all tasks travels to the workers with C, so it is kept smaller
C = dd_fastplan(C, DR, true, nW > 0);
Dall = cell(nRestarts, 1);
fall = inf(nRestarts, 1);
st = cell(nRestarts, 1);
notBuilt = cell(nRestarts, 1);
ck = o.Checkpoint;
if isempty(D0)
    for r = 1:min(o.Restarts, max(4, ceil(o.Restarts / 3)))
        [~, ~, err] = randomStart(C, o.Seed, r);
        if isempty(err)
            break
        end
    end
    if ~isempty(err)
        rethrow(err);
    end
end
parfor (r = 1:nRestarts, nW)
    tStart = tic;
    [D, rs, err] = randomStart(C, o.Seed, r, r == 1 && ~isempty(D0)); %#ok<PFBNS>
    if r == 1 && ~isempty(D0)
        D = D0;
    elseif ~isempty(err)
        notBuilt{r} = err;
        continue
    end
    [D, f, s] = optimise(C, D, DR, o, rs, pool, {}, true);
    s.kicks = 0;
    s.seconds = toc(tStart);
    s.objective = f;
    Dall{r} = D;
    fall(r) = f;
    st{r} = s;
    if ~isempty(ck)
        saveCheckpoint(ck, r, D, f);
    end
end
nLeftOut = nnz(~cellfun(@isempty, notBuilt));
if nLeftOut == nRestarts
    if nRestarts < o.Restarts      % a reference search with one or two starts: try as many as the main search does
        [cand, log, nLeftOut, info] = dd_search(C, DR, o, D0, o.Restarts, pool);
        return
    end
    rethrow(notBuilt{1});
end
% ---- iterated local search from the best starts
info = struct('schedule', o.Schedule, 'rounds', 0, 'kickRounds', 0, 'agreed', false, 'extended', 0, 'chains', 0);
if strcmp(o.Schedule, 'halving')
    % 4, 2 and 1 chains with a quarter, a quarter and a half of the rounds
    stage = diff(round(o.Kicks * [0 0.25 0.5 1]));
    for q = 1:3
        if stage(q) == 0
            continue
        end
        go = distinctBest(Dall, fall, 2^(3 - q));
        Dq = Dall(go);
        fq = fall(go);
        sq = st(go);
        parfor (i = 1:numel(go), nW)
            rs = RandStream('mrg32k3a', 'Seed', o.Seed); %#ok<PFBNS>
            rs.Substream = 1e6 * q + go(i);
            [Dq{i}, fq(i), sq{i}] = kickRounds(C, Dq{i}, fq(i), sq{i}, DR, o, rs, pool, stage(q), 0, max(15, stage(q) / 2));
        end
        Dall(go) = Dq;
        fall(go) = fq;
        st(go) = sq;
        info.rounds = info.rounds + 1;
        if ~isempty(ck)
            for i = 1:numel(go)
                saveCheckpoint(ck, go(i), Dq{i}, fq(i));
            end
        end
    end
    info.kickRounds = sum(cellfun(@(s) s.kicks, st(~cellfun(@isempty, st))));
elseif o.Kicks > 0
    % Chains of perturb-and-reoptimise rounds from the best starts, in batches.
    % After every batch the chains are compared:
    %  - two chains that have reached the same objective and no longer improve
    %    have very likely found the same, best design: the search stops;
    %  - every third batch the worst chain is dropped, down to two, so that the
    %    end is reached by two independent chains and not by one;
    %  - a chain that has not improved for idleMax rounds rests;
    %  - when the rounds are used up and the best chain was still improving, the
    %    search goes on (at most o.Extend times half of the rounds again).
    % The initial budget is 2 * o.Kicks across chains. The number of
    % evaluated moves per round depends on the state of the search.
    go = distinctBest(Dall, fall, 4);
    info.chains = numel(go);
    batch = max(4, ceil(o.Kicks / 12));
    idleMax = 3 * batch;
    budget = 2 * o.Kicks;
    idle = zeros(nRestarts, 1);
    while ~isempty(go)
        active = go(idle(go) < idleMax);
        if isempty(active)
            break
        end
        left = budget - info.kickRounds;
        if left <= 0, break, end
        active = active(1:min(numel(active), left));
        nBatch = min(batch, floor(left / numel(active)));
        info.rounds = info.rounds + 1;
        Dq = Dall(active);
        fq = fall(active);
        sq = st(active);
        iq = idle(active);
        k0 = cellfun(@(s) s.kicks, sq);
        rnd = info.rounds;
        parfor (i = 1:numel(active), nW)
            rs = RandStream('mrg32k3a', 'Seed', o.Seed); %#ok<PFBNS>
            rs.Substream = 1e6 * rnd + active(i);
            [Dq{i}, fq(i), sq{i}, iq(i)] = kickRounds(C, Dq{i}, fq(i), sq{i}, DR, o, rs, pool, nBatch, iq(i), idleMax);
        end
        Dall(active) = Dq;
        fall(active) = fq;
        st(active) = sq;
        idle(active) = iq;
        info.kickRounds = info.kickRounds + sum(cellfun(@(s) s.kicks, sq) - k0);
        if ~isempty(ck)
            for i = 1:numel(active)
                saveCheckpoint(ck, active(i), Dq{i}, fq(i));
            end
        end
        if any(cellfun(@(s) s.timedOut, sq))
            break
        end
        [fs, ord] = sort(fall(go));
        go = go(ord);
        if numel(go) >= 2 && fs(2) - fs(1) <= 1e-9 * abs(fs(1)) && all(idle(go(1:2)) >= batch)
            info.agreed = true;
            break
        end
        if mod(info.rounds, 3) == 0 && numel(go) > 2
            go(end) = [];
        end
        if info.kickRounds >= budget
            if info.extended < o.Extend && idle(go(1)) < idleMax
                info.extended = info.extended + 1;
                budget = budget + o.Kicks;
            else
                break
            end
        end
    end
end
% ---- the best designs, with a look at every move that could still improve them
go = distinctBest(Dall, fall, o.Candidates);
Dq = Dall(go);
fq = fall(go);
sq = st(go);
parfor (i = 1:numel(go), nW)
    rs = RandStream('mrg32k3a', 'Seed', o.Seed); %#ok<PFBNS>
    rs.Substream = 4e6 + go(i);
    [Dq{i}, fq(i), s] = optimise(C, Dq{i}, DR, o, rs, pool, {}, false);
    sq{i} = addUp(sq{i}, s);
    sq{i}.objective = fq(i);
end
Dall(go) = Dq;
fall(go) = fq;
st(go) = sq;
info.seconds = toc(tSearch);            % of this search, all its stages
log = [st{:}];
ord = distinctBest(Dall, fall, nRestarts);
cand = struct('D', Dall(ord)', 'f', num2cell(fall(ord))');
if isempty(cand)
    dd_err('search:notIdentified', ['No start produced a design that identifies all parameters. ' ...
        'Check for parameters without variation across alternatives (for example a main effect of a scenario variable), ' ...
        'for attributes that are perfectly related by the constraints, or increase the number of rows.']);
end
end

function [D, rs, err] = randomStart(C, seed, r, streamOnly)
% Random design of start r and the random stream on which the start goes on. err
% is empty, or says why no design was found.
rs = RandStream('mrg32k3a', 'Seed', seed);
rs.Substream = r;
D = [];
err = [];
if nargin > 3 && streamOnly
    return
end
try
    D = dd_initial(C, rs);
catch err
    if ~strcmp(err.identifier, 'dce:search:infeasible')
        rethrow(err);
    end
end
end

function ord = distinctBest(Dall, fall, n)
% The (at most) n starts with the best distinct designs, best first.
[fs, all] = sort(fall);
seen = {};
ord = zeros(0, 1);
for i = 1:numel(all)
    if ~isfinite(fs(i)) || numel(ord) == n
        break
    end
    Dsorted = sortrows(Dall{all(i)});
    if ~any(cellfun(@(q) isequal(q, Dsorted), seen))
        seen{end + 1} = Dsorted; %#ok<AGROW>
        ord(end + 1, 1) = all(i); %#ok<AGROW>
    end
end
end

function [D, f, s, idle] = kickRounds(C, D, f, s, DR, o, rs, pool, n, idle, idleMax)
% At most n rounds of perturbation and re-optimisation; the better design is
% kept. idle counts the rounds since the last gain (carried from batch to
% batch); idleMax of them in a row end the rounds.
tStart = tic;
cache = {};
for q = 1:n
    if o.deadline < Inf && posixtime(datetime('now')) > o.deadline
        s.timedOut = true;          % the remaining rounds are dropped
        break
    end
    [D2, f2, s2, cache] = optimise(C, dd_kick(C, D, rs, o.KickSize), DR, o, rs, pool, cache, true);
    s = addUp(s, s2);
    s.kicks = s.kicks + 1;
    idle = idle + 1;
    if f2 < f * (1 - o.Tol)
        D = D2;
        f = f2;
        idle = 0;
    elseif idle >= idleMax
        break
    end
end
s.seconds = s.seconds + toc(tStart);
s.objective = f;
end
function [D, f, s, cache] = optimise(C, D, DR, o, rs, pool, cache, quick)
s = struct('passes', 0, 'evaluations', 0, 'moves', 0, 'timedOut', false, 'rowMoves', 0);
useSwap = ~strcmp(o.method, 'rowexchange');
useRow = ~isempty(pool) && ~strcmp(o.method, 'swap');
f = Inf;
if useSwap
    [D, f, a, cache] = dd_localsearch(C, D, DR, o, rs, cache, quick);
    s = accumulate(s, a, false);
end
if useRow
    for round = 1:25
        [D, f, b] = dd_rowexchange(C, D, DR, o, rs, pool);
        s = accumulate(s, b, true);
        if b.moves == 0 || ~useSwap || s.timedOut
            break
        end
        [D, f, a, cache] = dd_localsearch(C, D, DR, o, rs, cache, quick);
        s = accumulate(s, a, false);
        if a.moves == 0 || s.timedOut
            break
        end
    end
end
end

function s = addUp(s, s2)
s.evaluations = s.evaluations + s2.evaluations;
s.passes = s.passes + s2.passes;
s.moves = s.moves + s2.moves;
s.rowMoves = s.rowMoves + s2.rowMoves;
s.timedOut = s.timedOut || s2.timedOut;
end

function s = accumulate(s, a, isRow)
s.passes = s.passes + a.passes;
s.evaluations = s.evaluations + a.evaluations;
s.moves = s.moves + a.moves;
s.timedOut = s.timedOut || a.timedOut;
if isRow
    s.rowMoves = s.rowMoves + a.moves;
end
end

function saveCheckpoint(file, r, D, f)
[p, n, e] = fileparts(file);
if isempty(e), e = '.mat'; end
fn = fullfile(p, sprintf('%s_start%03d%s', n, r, e));
save(fn, 'D', 'f', 'r');
end
