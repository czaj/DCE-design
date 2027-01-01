function [txt, gap, task, n] = dd_certain(Mm, D)
%DD_CERTAIN Choice tasks in which the priors make one choice certain. Internal.
%   [txt, gap, task, n] = DD_CERTAIN(Mm, D) looks at the utilities of the
%   alternatives of every task of the design D (level indices) at the prior
%   means of model Mm (for a random coefficient: the middle of its
%   distribution, dd_beta0). gap is the largest difference between two
%   alternatives of one task, task the task that has it, and n the number of
%   tasks with a difference above 36: there the probabilities of the other
%   alternatives are below 2e-16, the smallest number that changes 1 in the
%   computer, so that the choice is certain and the task says nothing about
%   the coefficients. Above about 700 such a probability is no number at all
%   any more, and the information of a mixed logit cannot be computed (0/0).
%   txt is a sentence for the note and the advice of a model that the design
%   does not identify, '' when no task has such a difference.

X = dd_X(Mm, D);
V = reshape(pagemtimes(X, dd_beta0(Mm)), Mm.J, []);
d = max(V, [], 1) - min(V, [], 1);
[gap, task] = max(d);
n = nnz(d > 36);
txt = '';
if n > 0
    txt = sprintf(['In task %d the utilities of the alternatives differ by %.4g at the prior means, so that one choice is certain there ' ...
        '(the other alternatives have probabilities below 10^-%d); %d of the %d tasks have a difference above 36, and such a task says ' ...
        'nothing about the coefficients. A difference of this size is as a rule a prior in the wrong unit (per 1 instead of per 100, ' ...
        'or the reverse): compare the priors with the levels they multiply (dce_check).'], task, gap, floor(gap / log(10)), n, size(D, 1));
end
end
