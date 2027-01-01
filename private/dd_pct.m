function s = dd_pct(share, nd)
%DD_PCT A share in percent that does not hide what is left. Internal.
%   s = DD_PCT(share) is share (between 0 and 1) as text in percent without
%   decimals, with the sign: '42%'. s = DD_PCT(share, nd) prints nd decimals.
%   A share that is not exactly 0 or 1 is never printed as 0% or 100%: it gets
%   one more decimal ('0.2%', '99.7%'), and where that is not enough 'under
%   0.1%' or 'over 99.9%' (with nd decimals: one digit further).

if nargin < 2
    nd = 0;
end
v = 100 * share;
s = sprintf('%.*f%%', nd, v);
if ~(v > 0 && v < 100)
    return
end
for d = [nd, nd + 1]
    s = sprintf('%.*f%%', d, v);
    p = str2double(s(1:end - 1));
    if p > 0 && p < 100
        return
    end
end
lim = 10^-(nd + 1);
if p == 0
    s = sprintf('under %g%%', lim);
else
    s = sprintf('over %g%%', 100 - lim);
end
end
