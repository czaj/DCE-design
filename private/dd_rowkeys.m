function [w, exact] = dd_rowkeys(L)
%DD_ROWKEYS Weights that turn a choice task into a number that identifies it. Internal.
%   w = DD_ROWKEYS(L) for the numbers of levels L of the K design columns. The
%   key of a task with level indices d (1-by-K) is d * w. The search uses keys
%   to see whether a task repeats a row of the design, or its mirror image.
%
%   The keys are exact: two tasks have the same key only if they are the same
%   task. The key is the task read as a number in a mixed radix (the weight of
%   a column is the product of the numbers of levels of the columns before
%   it). Where that number would not fit into the 53 bits of a double, the
%   columns are split into two such numbers, and the key is complex: the first
%   number is its real part, the second its imaginary part. Keys may therefore
%   only be compared for equality (==, ~=, dd_iskey), never sorted, and a
%   column of keys is turned with .' and not with '.
%
%   [w, exact] = DD_ROWKEYS(L): exact is false when even two numbers do not
%   hold the task (more than about 5e30 possible tasks). The keys are then two
%   independent hash values. Two different tasks share such a key with a
%   probability of about 1e-15; the search then takes one of them for a
%   repeat of the other and leaves out a move. It never admits a repeated task.
%
%   Until version 0.6.0 the key was one hash value with weights up to 2^20,
%   which two different tasks shared with a probability of about 1e-7.

L = L(:);
K = numel(L);
lim = 2^51;                             % a key stays below 2^52, so sums and differences of keys are exact
stride = ones(K, 1);
word = ones(K, 1);
s = 1;
for k = 1:K
    if s * L(k) > lim
        word(k:end) = word(k) + 1;
        s = 1;
    end
    stride(k) = s;
    s = s * L(k);
end
exact = word(end) <= 2;
if word(end) == 1
    w = stride;
elseif exact
    w = complex(stride .* (word == 1), stride .* (word == 2));
else
    rs = RandStream('mt19937ar', 'Seed', 12345);
    w = complex(randi(rs, 2^30, K, 1), randi(rs, 2^30, K, 1));
end
end
