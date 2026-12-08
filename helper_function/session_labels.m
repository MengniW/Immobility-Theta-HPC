function out = session_labels(kind)
%SESSION_LABELS Names of the 16 recording sessions.
%
%   session_labels()         display names, 'Rat #1149 session 1' ... 'Rat #1142 session 2'
%   session_labels('rat')    rat ID only, '1149' ... '1142'
%   session_labels('tags')   identifier-safe, 'rat1149_session1'
%
% Index i is session i of SessionSet16. Names come from the session folder paths:
% the rat ID is the folder two levels above the Analysis folder (trailing '_F' or
% '_' removed), and the session number counts that rat's sessions in order.
%
% See also BEHAVIOR_LABELS, HPC_LAYER_LABELS, SETUP_PATHS.

persistent DISPLAY RAT TAGS
if isempty(DISPLAY)
    paths = setup_paths();
    S = load(fullfile(paths.session_index_dir, 'SessionSet16.mat'), 'SessionSet16');
    n = numel(S.SessionSet16);
    RAT = cell(1, n);
    for i = 1:n
        parts = strsplit(strrep(S.SessionSet16{i}, '/', filesep), filesep);
        parts = parts(~cellfun(@isempty, parts));
        % <...>\<rat>\<day>\Analysis - the rat is two levels above the leaf.
        RAT{i} = regexprep(parts{end-2}, '_F?$', '');
    end
    DISPLAY = cell(1, n);
    TAGS = cell(1, n);
    seen = containers.Map('KeyType', 'char', 'ValueType', 'double');
    for i = 1:n
        if isKey(seen, RAT{i}), seen(RAT{i}) = seen(RAT{i}) + 1; else, seen(RAT{i}) = 1; end
        k = seen(RAT{i});
        DISPLAY{i} = sprintf('Rat #%s session %d', RAT{i}, k);
        TAGS{i}    = sprintf('rat%s_session%d', RAT{i}, k);
    end
end

if nargin < 1 || isempty(kind)
    kind = 'display';
end

switch lower(kind)
    case 'display'
        out = DISPLAY;
    case 'rat'
        out = RAT;
    case 'tags'
        out = TAGS;
    otherwise
        error('session_labels:unknownKind', ...
            'kind must be ''display'', ''rat'' or ''tags'', got ''%s''.', kind);
end
end
