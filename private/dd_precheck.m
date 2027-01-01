function rare = dd_precheck(C, hasStart)
%DD_PRECHECK Stop early when the constraints leave too few feasible choice tasks. Internal.
%   Raises dce:search:infeasible with a diagnosis when (a) no feasible task
%   is found among random tasks, or (b) the feasible tasks can be enumerated
%   and there are fewer distinct ones than the design has rows, or (c) they can
%   be enumerated and the level frequencies of one column cannot be met without
%   repeating a task (a level that must appear more often than there are
%   feasible tasks with it, or levels that together allow too few tasks).
%   hasStart: a valid starting design is given. Then (a) is no error, because
%   feasible tasks exist; rare = true says that random starts are pointless.

rare = false;
rs = RandStream('mt19937ar', 'Seed', 4711);
n = 4000;
K = C.K;
Dr = zeros(n, K);
for k = 1:K
    Dr(:, k) = randi(rs, C.L(k), n, 1);
end
[ok, why] = dd_rowok(C, Dr);
rule = {'a reject expression', 'a require expression', 'dominance', 'identical alternatives', 'maxProb'};
share = arrayfun(@(i) mean(why == i), 1:5);
txt = strjoin(arrayfun(@(i) sprintf('%s %s', rule{i}, dd_pct(share(i))), find(share > 0), 'UniformOutput', false), ', ');
nFull = prod(C.L);
if nFull <= 2e5
    g = cell(1, K);
    for k = 1:K
        g{k} = 1:C.L(k);
    end
    [g{:}] = ndgrid(g{:});
    Dall = cell2mat(cellfun(@(v) v(:), g, 'UniformOutput', false));
    Dall = Dall(dd_rowok(C, Dall), :);
    nFeasible = size(Dall, 1);
    if C.unique && numel(C.mirrorPairs) <= 1
        % One pair of interchangeable alternatives: a task and its mirror image can appear once, and dd_dups
        % counts exactly that. With several pairs it does not: a task repeats another when ONE exchange of two
        % alternatives turns it into the other, so of the six orders of three alternatives the three rotations
        % are no repeats of each other, while dd_dups on the whole list flags five of the six (each is one
        % exchange away from some earlier one). The number of feasible tasks is then used, which is never too
        % small: this check must not refuse a design that exists.
        nFeasible = nFeasible - nnz(dd_dups(C, Dall));
    end
    if nFeasible == 0 || (C.unique && nFeasible < C.S)
        mirrorNote = '';
        if C.unique && C.mirror && isscalar(C.mirrorPairs)
            mirrorNote = ' (mirror images counted once)';
        end
        if isempty(txt)
            dd_err('search:infeasible', ['The levels give only %d distinct choice tasks%s, but the design needs %d rows. Add levels or attributes, ' ...
                'reduce spec.rows, or allow repeated tasks with spec.unique = false.'], nFeasible, mirrorNote, C.S);
        end
        dd_err('search:infeasible', ['Only %d distinct choice tasks satisfy the constraints%s, but the design needs %d rows ' ...
            '(random tasks are excluded by: %s). Relax the constraints (spec.reject, spec.require, spec.dominance), ' ...
            'add levels, reduce spec.rows, or allow repeated tasks with spec.unique = false.'], nFeasible, mirrorNote, C.S, txt);
    end
    if C.unique
        % Level frequencies that force a repeated task. A design of distinct tasks shows level l of column k
        % at most as often as there are feasible tasks with it, so the counts that the frequencies ask for
        % must fit under those numbers. (Necessary, not sufficient: what it finds is certain.)
        for k = 1:K
            have = accumarray(Dall(:, k), 1, [C.L(k) 1]);
            most = sum(min(C.hi{k}, have));
            l = find(C.lo{k} > have, 1);
            if ~isempty(l)
                dd_err('search:infeasible', ['The level frequencies force a repeated choice task: level %g of %s must appear at least %d times, but only ' ...
                    '%d feasible choice tasks have it, and a task may appear once. Lower that count in spec.frequency (or set spec.balance = ''none''), ' ...
                    'reduce spec.rows, add levels or attributes, or allow repeated tasks with spec.unique = false.'], ...
                    C.LV{k}(l), C.colName{k}, C.lo{k}(l), have(l));
            elseif most < C.S
                [~, l] = max(C.hi{k} - have);
                dd_err('search:infeasible', ['The level frequencies force a repeated choice task: with the counts allowed for %s, at most %d distinct ' ...
                    'feasible choice tasks fit into a design, and it needs %d rows (level %g may appear %d times, but only %d feasible tasks have it). ' ...
                    'Widen spec.frequency for %s (or set spec.balance = ''none''), reduce spec.rows, add levels or attributes, or allow repeated tasks ' ...
                    'with spec.unique = false.'], C.colName{k}, most, C.S, C.LV{k}(l), min(C.hi{k}(l), C.S), have(l), C.colAttr{k});
            end
        end
    end
elseif ~any(ok)
    if ~hasStart
        dd_err('search:infeasible', ['None of %d random choice tasks satisfies the constraints (excluded by: %s). ' ...
            'Check spec.reject, spec.require and spec.dominance.'], n, txt);
    end
    rare = true;
end
end
