function txt = dd_asciijson(s)
%DD_ASCIIJSON JSON text of a struct in plain ASCII. Internal.
%   Characters outside ASCII (in names, notes or folders) are written as
%   \uXXXX. matlab -batch prints in the code page of the system, so on Windows
%   they would otherwise not be the UTF-8 that a reader of JSON expects.

txt = jsonencode(s);
k = find(txt > 126);
if ~isempty(k)
    c = num2cell(txt);
    c(k) = arrayfun(@(x) sprintf('\\u%04x', x), double(txt(k)), 'UniformOutput', false);
    txt = [c{:}];
end
end
