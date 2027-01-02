function mc = dd_mxlcheck(C, D, y, o)
%DD_MXLCHECK Would the design also serve a panel mixed logit? Internal.
%   mc = DD_MXLCHECK(C, D, y, o) evaluates, for the design D (level indices)
%   with the blocks y, the panel mixed logit that goes with the first
%   multinomial logit of the specification (dd_mxlcompanion, spreads from
%   o.MxlSpread) and returns what result.mxlCheck holds (SPEC.md). [] when
%   o.MxlCheck is 'off', when the specification has a mixed logit of its own,
%   when no coefficient would be random, or when a respondent would answer more
%   than 100 tasks (a full factorial without blocks: nobody does, and the
%   evaluation would take long).
%
%   The evaluation is that of a panel model (dd_panelinfo, dd_panelis) at the
%   prior means, made cheap:
%   - about 8000 simulated respondents for the whole design, every block with
%     its own; fewer when a respondent answers many tasks and the model has
%     many coefficients (nRespondents). The sequences of a block are all
%     listed instead where the blocks together have at most 20000;
%   - two sets of 8 draws for a choice sequence, and more where the sequences
%     that are listed are few. The simulation error of one sequence averages
%     out over the sequences, and the number of sequences is what the result
%     depends on.
%   The points are multiples of the square roots of the prime numbers, modulo
%   one (a Kronecker sequence). They need no random number generator, so the
%   numbers depend only on the design and its blocks, not on the seed, nothing
%   that the search or the reported values use is touched, and another
%   language can reproduce them. (Halton points, which have the same property,
%   did no better with few dimensions and are poor with many.)
%
%   A model is identified when its information matrix is positive definite
%   (dd_logdet, as everywhere in the toolbox). A simulated matrix needs more:
%   a combination of parameters about which the design says nothing has an
%   information of zero plus simulation error, and can pass. So every
%   combination must also have several times the information that the
%   simulation error in the scores amounts to (telling). Where that fails, the evaluation is
%   repeated with four and sixteen times as many draws for a sequence, which
%   brings the error down, before the model is called not identified.

mc = [];
if strcmp(o.MxlCheck, 'off') || ~all(strcmp({C.model.type}, 'mnl'))
    return
end
t0 = tic;
[Mm, rule, range] = dd_mxlcompanion(C, o.MxlSpread);
if Mm.Pr == 0
    return
end
P = Mm.P;
if strcmp(C.panelUnit, 'block') && ~isempty(y)
    groups = arrayfun(@(b) find(y == b), unique(y(:))', 'UniformOutput', false);
else
    groups = {(1:size(D, 1))'};
end
T = cellfun(@numel, groups);
B = numel(groups);
if max(T) > 100
    return
end
X = dd_X(Mm, D);
est = true(Mm.Pt, 1);
if strcmp(Mm.exMode, 'known')
    est = Mm.eff;
end

% ---- information --------------------------------------------------------------
free = sum(Mm.J .^ T - 1);                  % independent probabilities of the choice sequences
identified = false;
hidden = {};
why = '';
I = nan(Mm.Pt);
run = struct('respondents', 0, 'listed', 0, 'draws', 0);
if nnz(est) > free
    why = sprintf(['it has %d parameters, and %d block(s) of %s task(s) with %d alternatives give %d independent probabilities of choice sequences'], ...
        nnz(est), B, strjoin(arrayfun(@num2str, unique(T), 'UniformOutput', false), ' or '), Mm.J, free);
else
    n = nRespondents(Mm, T);
    for level = 0:2
        [I, Ip, run] = information(Mm, X, groups, max(2 * Mm.Pt, ceil(n / 2^level / B)), floor(20000 / B), 8 * 4^level);
        [identified, hidden] = telling(I(est, est), Ip(est, est), Mm.xs(est), Mm.thNames(est));
        if identified || any(~isfinite(Ip(:))) || any(diag(Ip(est, est)) <= 1e-20 * Mm.xs(est).^2)
            break                           % nothing at all is known about a parameter: more draws cannot help
        end
    end
end

% ---- respondents for a t-ratio of 1.96 ----------------------------------------------
k = B;                                      % respondents in one replication of the design
need = nan(Mm.Pt, 1);
Derror = Inf;
if identified
    Derror = dd_crit(I, Mm, 'd');
    unit = Mm.xs(est) * Mm.xs(est)';
    Om = inv(I(est, est) ./ unit) ./ unit;
    se = nan(Mm.Pt, 1);
    se(est) = sqrt(max(diag(Om), 0));
    th = [Mm.b0; Mm.s0(Mm.ridx)];
    need = (1.96 * se ./ abs(th)).^2 * k;
    need(th == 0) = NaN;
end
counted = need;
counted(~Mm.eff) = NaN;                     % as in sampleSize: the parameters of the criterion
[rMean, wMean] = largest(counted(1:P), Mm.thNames(1:P));
[rSpread, wSpread] = largest(counted(P + 1:end), Mm.thNames(P + 1:end));
rMnl = largest(mnlNeeds(C, X) * k, Mm.parNames);
spread = Mm.s0;
needSpread = nan(P, 1);
needSpread(Mm.ridx) = need(P + 1:end);

mc = struct();
mc.model = C.model(1).name;
mc.spreadRule = o.MxlSpread;
mc.coefficients = table(Mm.parNames(:), Mm.b0, range, spread, rule, upTo(need(1:P)), upTo(needSpread), 'VariableNames', ...
    {'Parameter', 'PriorMean', 'Range', 'Spread', 'Rule', 'RespondentsMean', 'RespondentsSpread'});
mc.priorMeansOnly = C.model(1).isBayes;
mc.identified = identified;
mc.notIdentified = hidden(:)';
mc.reason = why;
mc.Derror = Derror;
mc.respondentsMeans = rMean;
mc.weakestMean = wMean;
mc.respondentsSpreads = rSpread;
mc.weakestSpread = wSpread;
mc.respondentsMnl = rMnl;
mc.ratioToMnl = rSpread / rMnl;
mc.tasksPerRespondent = size(D, 1) / B;
mc.evaluation = struct('respondents', run.respondents, 'blocksListed', run.listed, 'drawsPerSet', run.draws);
mc.guard = [];
mc.seconds = toc(t0);
end

% =============================================================================
function n = nRespondents(Mm, T)
% Simulated respondents for the whole design: 8000, and fewer (at least 4000) where the tasks of a respondent
% times the random coefficients are more than 200, so that the time grows slowly with the size of the problem.
n = round(min(8000, max(4000, 8000 * 200 / (mean(T) * Mm.Pr))));
end

function [I, Ip, run] = information(Mm, X, groups, n, nList, Rh)
% Information of one replication of the design (I) and the estimate that
% contains the simulation error (Ip), see dd_panelis.
I = zeros(Mm.Pt);
Ip = I;
T = cellfun(@numel, groups);
list = Mm.J .^ T;
list(list > nList) = 0;                     % these blocks are simulated
if any(list > 0)
    % the time of 5000 sequences is always spent on the blocks that are listed
    Rlist = Rh * max(1, min(128, floor(5000 / sum(list))));
end
run = struct('respondents', 0, 'listed', nnz(list), 'draws', Rh);
d = struct('B', Mm.b0, 'Sg', Mm.s0(Mm.ridx), 'nIS', Rh, 'fill', false, 'etaSim', [], 'uSim', [], 'zIS', []);
z = normal(points(2^16, 2 * Mm.Pr, 0));
d.zIS = cat(3, z(1:Mm.Pr, :), z(Mm.Pr + 1:end, :));
for g = 1:numel(groups)
    Xg = X(:, :, groups{g});
    d.nIS = Rh;
    if list(g) == 0
        u = points(n, Mm.Pr + T(g), run.respondents);
        d.etaSim = normal(u(:, 1:Mm.Pr));
        d.uSim = u(:, Mm.Pr + 1:end);
        run.respondents = run.respondents + n;
    else
        d.nIS = Rlist;
        run.draws = Rlist;
    end
    [Ig, ~, dg] = dd_panelinfo(Mm, Xg, d, 1, list(g));
    I = I + Ig;
    Ip = Ip + dg.pooled;
end
end

function u = points(n, dim, skip)
% Points skip+1 to skip+n of the Kronecker sequence with the square roots of the first dim primes.
p = primes(max(20, ceil(dim * (log(dim + 1) + 3) * 1.3)));
u = mod((skip + (1:n))' .* sqrt(p(1:dim)), 1);
u = min(max(u, 1e-10), 1 - 1e-10);
end

function z = normal(u)
z = -sqrt(2) * erfcinv(2 * u)';
end

function [ok, hidden] = telling(I, Ip, xs, names)
% ok: I is positive definite, and in every direction the information is more than three times
% the error of simulation that Ip contains on top of it: v'Iv > 3 v'(Ip - I)v.
% hidden: the parameters in the directions in which it is not.
ok = false;
hidden = {};
if any(~isfinite(I(:))) || any(~isfinite(Ip(:)))
    return
end
s = sqrt(max(diag(Ip), 0));
none = s <= 1e-10 * xs;
s(none) = 1;
A = (4 * I - 3 * Ip) ./ (s * s');
[V, L] = eig((A + A') / 2, 'vector');
bad = L <= 1e-12;
ok = ~any(bad) && ~any(none) && isfinite(dd_logdet(I, xs));
if ~ok
    if ~any(bad), bad = L == min(L); end
    W = abs(V(:, bad));
    in = none | any(W > 0.3 * max(W, [], 1), 2);
    hidden = names(in);
end
end

function need = mnlNeeds(C, X)
% Replications of the design for a t-ratio of 1.96 on every coefficient of the multinomial logit, as in dd_measures.
Mm = C.model(1);
need = nan(Mm.P, 1);
est = true(Mm.P, 1);
if strcmp(Mm.exMode, 'known')
    est = Mm.eff;
end
I = sum(dd_rowinfo(Mm, X, struct('R', 1, 'B', Mm.b0)), 3);
if ~isfinite(dd_logdet(I(est, est), Mm.xs(est)))
    return
end
unit = Mm.xs(est) * Mm.xs(est)';
need(est) = 1.96^2 * diag(inv(I(est, est) ./ unit) ./ unit) ./ Mm.b0(est).^2;
need(Mm.b0 == 0 | ~Mm.eff) = NaN;
end

function [v, name] = largest(x, names)
% The largest number as whole respondents, and whose it is; NaN and '' when there is none.
v = NaN;
name = '';
if any(isfinite(x))
    [v, i] = max(x);
    v = upTo(v);
    name = names{i};
end
end

function n = upTo(x)
n = ceil(x - 1e-9);
end
