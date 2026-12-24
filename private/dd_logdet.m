function ld = dd_logdet(A, s)
%DD_LOGDET Log-determinants of a stack of symmetric matrices. Internal.
%   A is P-by-P-by-(anything). ld has size(A) with the first two dimensions
%   removed (as a column for one page dimension). Pages that are not positive
%   definite return -Inf. Uses an LDL' elimination vectorised over pages.
%
%   A pivot counts as zero when it is not above 1e-12 of the largest diagonal
%   element. With ld = DD_LOGDET(A, s), s (P-by-1) being the size of the
%   regressor behind each row and column (for example the largest level of a
%   price), a pivot is also accepted when it passes the same test in the
%   matrix with rows and columns divided by s. An information matrix is then
%   not taken for singular only because one attribute is in millions and
%   another is 0/1. A pivot below 1e-25*s^2 is never accepted: a regressor that
%   is the same in every alternative has no information, but its element is
%   not exactly zero; it holds rounding errors of about (1e-15*s)^2 per task,
%   which are large when s is. The log-determinants themselves do not depend on s.

sz = size(A);
P = sz(1);
N = numel(A) / (P * P);
A = reshape(A, P, P, N);
ld = zeros(1, 1, N);
bad = false(1, 1, N);
scale = zeros(1, 1, N);
for j = 1:P
    scale = max(scale, abs(A(j, j, :)));
end
tol = 1e-12 * scale;
if nargin > 1 && ~isempty(s)
    s2 = reshape(s, P, 1).^2;
    scaleS = zeros(1, 1, N);
    for j = 1:P
        scaleS = max(scaleS, abs(A(j, j, :)) / s2(j));
    end
    tol = max(min(tol, 1e-12 * scaleS .* s2), 1e-25 * s2);
end
for j = 1:P
    d = A(j, j, :);
    bad = bad | ~(d > tol(min(j, end), 1, :));
    d(bad) = 1;
    ld = ld + log(d);
    if j < P
        v = A(j + 1:P, j, :);
        A(j + 1:P, j + 1:P, :) = A(j + 1:P, j + 1:P, :) - pagemtimes(v, 'none', v, 'transpose') ./ d;
    end
end
ld(bad) = -Inf;
if numel(sz) <= 3
    ld = reshape(ld, N, 1);
else
    ld = reshape(ld, [sz(3:end) 1]);
end
end
