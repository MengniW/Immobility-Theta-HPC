function out_path = source_data_write(panel_id, T, part)
%SOURCE_DATA_WRITE Write the Source Data for one figure panel.
%
%   source_data_write('1c', T)                write table T as the Source Data for panel 1c
%   source_data_write('1d', T, 'position')    write a part of panel 1d, as
%                                             Figure_1d_position.csv
%   p = source_data_write('1c', T)            also return the path written
%
% Panels and their parts must be listed in source_data_panels, which also sets the
% file names. Parts are used when sub-panels differ in sampling (e.g. 625 Hz LFP and
% ~30 Hz video). Rows of T are observations (e.g. time points), columns are
% variables.
%
% Nothing is written when setup_paths().write_source_data is false. Files go to
% setup_paths().data_excel_dir (created if missing).
%
% See also SOURCE_DATA_PANELS, SOURCE_DATA_BUNDLE, SAVE_FIGURE.

spec = source_data_panels(panel_id);   % errors on an unregistered panel

if nargin < 3 || isempty(part)
    part = '';
end

if ~istable(T)
    error('source_data_write:notATable', ...
        'Source data for panel %s must be a table, got %s.', spec.panel{1}, class(T));
end
if isempty(T)
    error('source_data_write:emptyTable', ...
        'Source data table for panel %s is empty.', spec.panel{1});
end

% Resolve the file name: the registered one, or the part variant of it.
fname = spec.file{1};
if isempty(part) && spec.parts_only
    error('source_data_write:partRequired', ...
        ['Panel %s writes only named parts (%s); call source_data_write(''%s'', T, part). ' ...
         'Its registered file name is the stem those are built from.'], ...
        spec.panel{1}, strjoin(spec.parts{1}, ' '), spec.panel{1});
end
if ~isempty(part)
    valid_parts = spec.parts{1};
    if ~any(strcmp(valid_parts, part))
        if isempty(valid_parts)
            error('source_data_write:noParts', ...
                'Panel %s has no registered parts, but ''%s'' was requested.', spec.panel{1}, part);
        end
        error('source_data_write:unknownPart', ...
            'Part ''%s'' is not registered for panel %s. Registered parts: %s', ...
            part, spec.panel{1}, strjoin(valid_parts, ' '));
    end
    [~, base, ext] = fileparts(fname);
    fname = [base '_' part ext];
end

paths = setup_paths();
out_path = fullfile(paths.data_excel_dir, fname);

if ~paths.write_source_data
    fprintf('Source data %s skipped (setup_paths().write_source_data is false).\n', spec.panel{1});
    return
end

if ~exist(paths.data_excel_dir, 'dir')
    mkdir(paths.data_excel_dir);
end

writetable(T, out_path);

nRow = height(T);
nCol = width(T);
if isempty(part)
    label = spec.panel{1};
else
    label = [spec.panel{1} ' (' part ')'];
end
fprintf('Source data %s -> %s (%d rows x %d cols)\n', label, fname, nRow, nCol);

% n_expected describes the panel's main table; a part has its own row count.
if isempty(part) && ~isnan(spec.n_expected) && nRow ~= spec.n_expected
    warning('source_data_write:rowCount', ...
        'Panel %s wrote %d rows but source_data_panels expects %d. Check the export or update the registry.', ...
        spec.panel{1}, nRow, spec.n_expected);
end
end
