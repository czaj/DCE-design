function dup = dd_dups(C, D)
%DD_DUPS Flag choice tasks that repeat an earlier task. Internal.
%   With C.mirror, a task that equals an earlier task after exchanging two
%   interchangeable alternatives also counts as a repeat.
%
%   The search asks this for every perturbation of a design, so designs of
%   ordinary size are first compared by the keys of their tasks (dd_rowkeys:
%   equal tasks have equal keys). Tasks are compared themselves only where
%   keys coincide; if two different tasks ever share a key (possible only for
%   keys that are not exact), all tasks are.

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
if isreal(h)
    [hs, ord] = sort(h);                % stable: tasks with the same key stay in their order
else                                    % a key of two numbers: ordered by both, not as a complex value
    [~, ord] = sortrows([real(h) imag(h)]);
    hs = h(ord);
end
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
        [a, b] = find(tril(D * C.mirrorW(:, i) == h.', -1));    % the mirror image of task a has the key of an earlier task b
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
