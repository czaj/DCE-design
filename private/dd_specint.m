function n = dd_specint(spec, name, minVal, default)
%DD_SPECINT A whole number of the specification, checked as dd_compile checks it. Internal.
%   n = DD_SPECINT(spec, name, minVal, default) is spec.(name), or default
%   when the field is missing or empty. A value that is not one whole number
%   of at least minVal raises dce:spec:<name> with the message of dd_compile.
%   For the functions that use spec.rows or spec.blocks before the
%   specification is compiled with its final number of rows (dce_full,
%   dce_orthogonal): there a text, a fraction or zero would otherwise be read
%   as something else without a word.

n = default;
if isfield(spec, name) && ~isempty(spec.(name))
    if ~isnumeric(spec.(name))
        dd_err(['spec:' name], 'spec.%s must be a number (an integer >= %d), not text.', name, minVal);
    end
    n = double(spec.(name));
    if ~isscalar(n) || ~isfinite(n) || n ~= round(n) || n < minVal
        dd_err(['spec:' name], 'spec.%s must be an integer >= %d.', name, minVal);
    end
end
end
