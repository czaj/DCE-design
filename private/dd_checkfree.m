function dd_checkfree(folder, stem, fmt)
%DD_CHECKFREE Error if a file that dce_export would write exists already. Internal.
%   folder is a full path, stem the file name stem and fmt the formats asked
%   for. dce_export calls it before it writes the first file, dce_cli before
%   the search.

formats = {'csv', 'csv', 'txt', 'mat', 'json', 'xlsx'};
suffixes = {'_design.csv', '_long.csv', '_report.txt', '.mat', '.json', '.xlsx'};
for k = find(ismember(formats, fmt))
    f = fullfile(folder, [stem suffixes{k}]);
    if isfile(f)
        error('dce:export:exists', '%s already exists. Choose another Name or folder, or set Overwrite to true.', f);
    end
end
end
