function dup = dd_dups(C, D)
%DD_DUPS Flag choice tasks that repeat an earlier task. Internal.
%   With C.mirror, a task that equals an earlier task after exchanging two
%   interchangeable alternatives also counts as a repeat.
%
%   The search asks this for every perturbation of a design, so designs of
%   ordinary size are first compared by the hash values of their tasks (equal
%   tasks have equal values). Tasks are compared themselves only where values
%   coincide; if two different tasks ever share a value, all tasks are.

S = size(D, 1);
dup = false(S, 1);
if ~C.unique
    return
end
if S > 1024 || S < 2
    dup = compareTasks(C, D);
    return
end
h = D * C.hashW;
[hs, ord] = sort(h);                    % stable: tasks with the same value stay in their order
rep = find(hs(2:end) == hs(1:end - 1)) + 1;
if ~isempty(rep)
    if ~isequal(D(ord(rep), :), D(ord(rep - 1), :))
        dup = compareTasks(C, D);
        return
    end
    dup(ord(rep)) = true;
end
if C.mirror
    for i = 1:numel(C.mirrorPairs)
        [a, b] = find(tril(D * C.mirrorW(:, i) == h', -1));     % the mirror image of task a has the value of an earlier task b
        if ~isempty(a)
            pm = 1:size(D, 2);
            pm([C.mirrorPairs(i).ka C.mirrorPairs(i).kb]) = [C.mirrorPairs(i).kb C.mirrorPairs(i).ka];
            if ~isequal(D(a, pm), D(b, :))
                dup = compareTasks(C, D);
                return
            end
            dup(a) = true;
        end
    end
end
end

function dup = compareTasks(C, D)
S = size(D, 1);
dup = false(S, 1);
[~, ia] = unique(D, 'rows', 'stable');
dup(setdiff(1:S, ia)) = true;
if C.mirror
    for i = 1:numel(C.mirrorPairs)
        Dm = D;
        Dm(:, [C.mirrorPairs(i).ka C.mirrorPairs(i).kb]) = D(:, [C.mirrorPairs(i).kb C.mirrorPairs(i).ka]);
        [tf, loc] = ismember(Dm, D, 'rows');
        dup = dup | (tf & loc < (1:S)');
    end
end
end
