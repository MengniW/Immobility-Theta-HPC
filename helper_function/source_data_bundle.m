function status = source_data_bundle(fig_sel)
%SOURCE_DATA_BUNDLE Combine the per-panel Source Data CSVs into one workbook per figure.
%
%   source_data_bundle()                   list which panels have a CSV (writes nothing)
%   source_data_bundle(2)                  build Source_Data_Figure_2.xlsx
%   source_data_bundle(1:4)                build all four main figures
%   source_data_bundle('ED8')              build Source_Data_Extended_Data_Figure_8.xlsx
%   source_data_bundle('Supp')             build Supplementary_Data_1.xlsx (all
%                                          Supplementary figures in one file)
%   source_data_bundle({1,'ED8','Supp'})   several, mixed
%   s = source_data_bundle(...)            also return the status table
%
% A number selects a main figure and 'ED<n>' an Extended Data figure. Each workbook
% has one sheet per panel, named by its label ('4a', 'ED8a', 'Supp7a'). Panels marked
% one_sheet in source_data_panels have their parts stacked on one sheet; panels with
% a print_split get one sheet per printed panel. Missing CSVs are reported.
% Run the figure scripts first; this function only collects their output. Each
% workbook is rebuilt from scratch on every call.
%
% See also SOURCE_DATA_PANELS, SOURCE_DATA_WRITE.

paths = setup_paths();
REG = source_data_panels();

% A panel counts as present only when its main file and every registered part are
% on disk.
REG.files = repmat({{}}, height(REG), 1);
REG.present = false(height(REG), 1);
for i = 1:height(REG)
    REG.files{i} = panel_files(REG.file{i}, REG.parts{i}, REG.parts_only(i));
    REG.present(i) = all(cellfun(@(f) isfile(fullfile(paths.data_excel_dir, f)), REG.files{i}));
end

status = REG(:, {'panel','print_family','print_number','print_panel','file','files', ...
                 'parts','parts_only','one_sheet','part_labels','print_split', ...
                 'spec_confirmed','present'});

if nargin < 1 || isempty(fig_sel)
    report(status);
    return
end

[fams, nums] = parse_selector(fig_sel);

% Every Supplementary selector builds the one Supplementary Data file, once.
is_supp = strcmp(fams, 'Supplementary Figure');
keep = ~is_supp;
keep(find(is_supp, 1)) = true;
fams = fams(keep);
nums = nums(keep);

for g = 1:numel(nums)
    fam = fams{g};
    fn = nums(g);
    if strcmp(fam, 'Supplementary Figure')
        sel = status(strcmp(status.print_family, fam), :);
        [~, order] = sort(sel.print_number);   % stable: registry order within a figure
        sel = sel(order, :);
        what = 'Supplementary Data';
    else
        sel = status(strcmp(status.print_family, fam) & status.print_number == fn, :);
        what = sprintf('%s %d', fam, fn);
    end
    book = workbook_name(fam, fn);
    if isempty(sel)
        warning('source_data_bundle:noPanels', 'No panels registered for %s.', what);
        continue
    end

    out_path = fullfile(paths.data_excel_dir, book);
    if isfile(out_path)
        % Rebuild from scratch so no sheets from an earlier run remain.
        fprintf('Rebuilding %s\n', out_path);
        delete(out_path);
    end

    nWritten = 0;
    for i = 1:height(sel)
        if ~sel.present(i)
            missing = sel.files{i}(~cellfun(@(f) isfile(fullfile(paths.data_excel_dir,f)), sel.files{i}));
            fprintf('  %s  MISSING (%s) - run its script first\n', sel.panel{i}, strjoin(missing, ', '));
            continue
        end
        label = [family_short(fam) sel.print_panel{i}];
        if sel.one_sheet(i)
            % one_sheet panel: parts stacked on one sheet, each under its label.
            sheet = sheet_name(label);
            labels = sel.part_labels{i};
            r = 1;
            for k = 1:numel(sel.files{i})
                T = readtable(fullfile(paths.data_excel_dir, sel.files{i}{k}), 'VariableNamingRule', 'preserve');
                if k <= numel(labels)
                    lbl = labels{k};
                else
                    lbl = [label ' ' sel.parts{i}{k}];
                end
                writecell({lbl},  out_path, 'Sheet', sheet, 'Range', sprintf('A%d', r));
                writetable(T,     out_path, 'Sheet', sheet, 'Range', sprintf('A%d', r+1));
                fprintf('  %s  -> sheet ''%s'' A%d (%d x %d)\n', ...
                    sel.files{i}{k}, sheet, r, height(T), width(T));
                r = r + height(T) + 3;   % label + header + data + one blank row
            end
        elseif ~isempty(sel.print_split{i})
            % One CSV with several printed panels: one sheet per panel (key columns
            % plus its own).
            T = readtable(fullfile(paths.data_excel_dir, sel.files{i}{1}), 'VariableNamingRule', 'preserve');
            [key, claimed] = split_columns(T, sel.print_split{i}, sel.files{i}{1});
            for s = 1:size(claimed, 1)
                sheet = sheet_name([family_short(fam) sel.print_split{i}{s,1}]);
                Ts = T(:, key | claimed(s, :));
                writetable(Ts, out_path, 'Sheet', sheet);
                fprintf('  %s  -> sheet ''%s'' (%d x %d)\n', sel.files{i}{1}, sheet, height(Ts), width(Ts));
            end
        else
            % Main table on a sheet named for the panel; each part on its own sheet.
            if sel.parts_only(i)
                sheets = strcat(label, {' '}, sel.parts{i});
            else
                sheets = [{label}, strcat(label, {' '}, sel.parts{i})];
            end
            for k = 1:numel(sel.files{i})
                T = readtable(fullfile(paths.data_excel_dir, sel.files{i}{k}), 'VariableNamingRule', 'preserve');
                writetable(T, out_path, 'Sheet', sheet_name(sheets{k}));
                fprintf('  %s  -> sheet ''%s'' (%d x %d)\n', sel.files{i}{k}, sheets{k}, height(T), width(T));
            end
        end
        nWritten = nWritten + 1;
    end

    fprintf('%s: %d of %d panels bundled into %s\n\n', what, nWritten, height(sel), book);
end
end

% -------------------------------------------------------------------------
function [fams, nums] = parse_selector(fig_sel)
% Accept 2, [1 2 3 4], 'ED8', "ED8", 'Supp', 'Supp7', {'ED2','ED8'} or a mixed cell
% {4,'ED8','Supp'}. All Supplementary figures share one file.
if isnumeric(fig_sel)
    nums = fig_sel(:)';
    fams = repmat({'Figure'}, size(nums));
    return
end
if ischar(fig_sel) || isstring(fig_sel)
    fig_sel = cellstr(fig_sel);
elseif ~iscell(fig_sel)
    error('source_data_bundle:badSelector', ...
        'Select figures by number (2), ''ED8'', ''Supp'' or a cell of these.');
end
nums = zeros(1, numel(fig_sel));
fams = cell(1, numel(fig_sel));
for i = 1:numel(fig_sel)
    e = fig_sel{i};
    if isnumeric(e) && isscalar(e)
        nums(i) = e;
        fams{i} = 'Figure';
        continue
    end
    if ~(ischar(e) || (isstring(e) && isscalar(e)))
        error('source_data_bundle:badSelector', ...
            'Element %d is neither a figure number nor an id like ''ED8''.', i);
    end
    e = char(e);
    tok = regexpi(e, '^(ED|Supp)(\d*)$', 'tokens', 'once');
    if isempty(tok) || (strcmpi(tok{1}, 'ED') && isempty(tok{2}))
        error('source_data_bundle:badSelector', ...
            '''%s'' is not a figure number, ''ED<n>'' or ''Supp''.', e);
    end
    nums(i) = str2double(tok{2});   % NaN for a bare 'Supp'
    if strcmpi(tok{1}, 'ED')
        fams{i} = 'Extended Data Figure';
    else
        fams{i} = 'Supplementary Figure';
    end
end
end

% -------------------------------------------------------------------------
function short = family_short(fam)
% Prefix of a printed label: '' for a main figure, 'ED' and 'Supp' for the others.
switch fam
    case 'Figure',               short = '';
    case 'Extended Data Figure', short = 'ED';
    case 'Supplementary Figure', short = 'Supp';
    otherwise
        error('source_data_bundle:family', 'Unknown figure family ''%s''.', fam);
end
end

% -------------------------------------------------------------------------
function book = workbook_name(fam, fn)
% Source_Data_Figure_4.xlsx, Source_Data_Extended_Data_Figure_8.xlsx; every
% Supplementary figure goes to the one Supplementary Data file.
if strcmp(fam, 'Supplementary Figure')
    book = 'Supplementary_Data_1.xlsx';
else
    book = sprintf('Source_Data_%s_%d.xlsx', strrep(fam, ' ', '_'), fn);
end
end

% -------------------------------------------------------------------------
function sheet = sheet_name(sheet)
% Excel allows at most 31 characters in a sheet name.
if numel(sheet) > 31
    error('source_data_bundle:sheetName', ...
        'Sheet name ''%s'' is longer than Excel''s 31 characters.', sheet);
end
end

% -------------------------------------------------------------------------
function [key, claimed] = split_columns(T, split, fname)
% claimed(s, j): column j belongs to printed panel s. Unclaimed (key) columns must
% all come before the first claimed column.
names = T.Properties.VariableNames;
claimed = false(size(split, 1), numel(names));
for s = 1:size(split, 1)
    claimed(s, :) = ~cellfun(@isempty, regexp(names, split{s,2}, 'once'));
    if ~any(claimed(s, :))
        error('source_data_bundle:printSplit', ...
            'No column of %s matches ''%s'' for panel %s.', fname, split{s,2}, split{s,1});
    end
end
if any(sum(claimed, 1) > 1)
    error('source_data_bundle:printSplit', 'Columns of %s match more than one panel: %s', ...
        fname, strjoin(names(sum(claimed, 1) > 1), ' '));
end
key = ~any(claimed, 1);
first = find(~key, 1);
if any(key(first:end))
    error('source_data_bundle:printSplit', ...
        'Columns of %s match no panel''s pattern: %s', fname, strjoin(names([false(1, first-1), key(first:end)]), ' '));
end
end

% -------------------------------------------------------------------------
function report(status)
paths = setup_paths();
fprintf('\nSource Data completeness (%d registered panels)\n', height(status));
families = {'Figure', 'Extended Data Figure', 'Supplementary Figure'};
for f = 1:numel(families)
    in_family = strcmp(status.print_family, families{f});
    for fn = unique(status.print_number(in_family))'
        sel = status(in_family & status.print_number == fn, :);
        fprintf('  %s %d: %d/%d written, %d/%d spec confirmed\n', ...
            families{f}, fn, sum(sel.present), height(sel), ...
            sum(sel.spec_confirmed), height(sel));
        missing = sel.panel(~sel.present);
        if ~isempty(missing)
            fprintf('    missing: %s\n', strjoin(missing', ' '));
        end
    end
end
fprintf('  TOTAL: %d/%d written\n', sum(status.present), height(status));

% Orphan CSVs: files that match the naming scheme but belong to no registered panel
% (parts included).
d = [dir(fullfile(paths.data_excel_dir, 'Figure_*.csv')); ...
     dir(fullfile(paths.data_excel_dir, 'ExtendedDataFig_*.csv')); ...
     dir(fullfile(paths.data_excel_dir, 'SupplementaryFig_*.csv'))];
registered = [status.files{:}];
orphans = setdiff({d.name}, registered);
if ~isempty(orphans)
    fprintf('  ORPHAN csv files (not registered, not bundled): %s\n', strjoin(orphans, ' '));
end
fprintf('\n');
end

% -------------------------------------------------------------------------
function files = panel_files(mainfile, parts, parts_only)
% Every file a panel writes: the registered name plus one per part, e.g.
% Figure_2f.csv -> {'Figure_2f.csv','Figure_2f_shuffle.csv'}. A parts_only panel has
% no file under the bare name.
if parts_only
    files = {};
else
    files = {mainfile};
end
[~, base, ext] = fileparts(mainfile);
for k = 1:numel(parts)
    files{end+1} = [base '_' parts{k} ext]; %#ok<AGROW>
end
end
