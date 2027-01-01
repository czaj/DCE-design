function v = dd_quant(x, p)
%DD_QUANT Quantile of a sorted vector, by linear interpolation. Internal.
%   v = DD_QUANT(x, p) for x sorted in ascending order and 0 <= p <= 1; NaN
%   for an empty x. x may hold Inf (the ratio of two D-errors when one design
%   does not identify the model at a prior draw): a quantile that falls on an
%   element, or between two equal elements, is that element, so that no
%   0 * Inf or Inf - Inf is formed; between a finite value and Inf it is Inf.

if isempty(x)
    v = NaN;
    return
end
n = numel(x);
h = (n - 1) * p + 1;
lo = floor(h);
hi = ceil(h);
if lo == hi || x(lo) == x(hi)
    v = x(lo);
else
    v = x(lo) + (h - lo) * (x(hi) - x(lo));
end
end
