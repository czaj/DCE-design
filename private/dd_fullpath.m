function p = dd_fullpath(p)
%DD_FULLPATH Full path of a file or folder name. Internal.
%   A relative name is completed with the current folder, so that the path
%   still points to the file after the current folder has changed.

p = char(p);
if isempty(p)
    return
end
here = pwd;
if ~ispc
    if strcmp(p, '~') || strncmp(p, '~/', 2)
        % ~ is the home folder, as in MATLAB's own functions
        p = [getenv('HOME') p(2:end)];
    elseif p(1) ~= '/' && p(1) ~= '~'
        p = fullfile(here, p);
    end
    return
end
p = strrep(p, '/', '\');
if ~isempty(regexp(p, '^[A-Za-z]:\\', 'once')) || strncmp(p, '\\', 2)
    % full already: C:\folder\file or \\server\share\file
elseif p(1) == '\'
    % \folder\file starts at the root of the current drive or share
    p = [regexp(here, '^([A-Za-z]:|\\\\[^\\]+\\[^\\]+)', 'match', 'once') p];
elseif ~isempty(regexp(p, '^[A-Za-z]:', 'once'))
    % C:file is relative to the current folder of that drive
    if strncmpi(p, here, 2)
        p = fullfile(here, p(3:end));
    else
        p = [p(1:2) '\' p(3:end)];
    end
else
    p = fullfile(here, p);
end
end
