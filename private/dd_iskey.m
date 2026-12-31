function tf = dd_iskey(a, b)
%DD_ISKEY Which row keys are among other row keys. Internal.
%   tf = DD_ISKEY(a, b) has the size of a and is true where a key of a equals
%   a key of b (dd_rowkeys). Keys can be complex (two numbers in one), so
%   they are compared for equality and never sorted as values; NaN in b
%   matches nothing. For small sets a comparison of all pairs is much quicker
%   than ismember.

if numel(a) * numel(b) <= 2e5
    tf = reshape(any(a(:) == b(:).', 2), size(a));
elseif isreal(a) && isreal(b)
    tf = ismember(a, b);
else
    tf = reshape(ismember([real(a(:)) imag(a(:))], [real(b(:)) imag(b(:))], 'rows'), size(a));
end
end
