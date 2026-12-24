function dd_saved(what, file)
%DD_SAVED Say where a file was written. Internal.
%   DD_SAVED(what, file) prints one line
%       <what> saved to: <full path of the file>
%   with nothing after the path, so that a person or a program reading the
%   output finds the file. In the MATLAB desktop on Windows the path is a
%   link that opens the file; everywhere else (matlab -batch, -nodesktop,
%   other systems) it is plain text.

txt = file;
try
    if ispc && usejava('desktop') && isequal(feature('hotlinks'), true) && isempty(regexp(file, '[%&"<>\x00-\x1F]', 'once'))
        txt = ['<a href="matlab:winopen(''' strrep(file, '''', '''''') ''')">' file '</a>'];
    end
catch
end
fprintf('%s saved to: %s\n', what, txt);
end
