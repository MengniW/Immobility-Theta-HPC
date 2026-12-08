function out = behavior_labels(kind)
%BEHAVIOR_LABELS Names of the six maze behavioral states.
%
%   behavior_labels()          display names (legends, tick labels, titles)
%   behavior_labels('tags')    identifier-safe names (table column names)
%   behavior_labels('fields')  struct field names used in the .mat files
%
% Index i is state code i in all three lists (states = S.immobility +
% 2*S.rear_like + 3*S.mini_movement + ...).
%
%   i  display          tag              field (in S / B / MeanSpec)
%   1  immobility       immobility       immobility
%   2  rearing          rearing          rear_like
%   3  micromovements   micromovements   mini_movement
%   4  head scanning    head_scanning    head_scan
%   5  turning          turning          in_place_turn
%   6  running          running          running
%
% The 'fields' names match the saved datasets, which are read by dynamic field
% access (e.g. B.(beh)), so they must not be changed.
%
% See also SAVE_FIGURE, SOURCE_DATA_PANELS.

if nargin < 1 || isempty(kind)
    kind = 'display';
end

switch lower(kind)
    case 'display'
        out = {'immobility','rearing','micromovements','head scanning','turning','running'};
    case 'tags'
        out = {'immobility','rearing','micromovements','head_scanning','turning','running'};
    case 'fields'
        out = {'immobility','rear_like','mini_movement','head_scan','in_place_turn','running'};
    otherwise
        error('behavior_labels:unknownKind', ...
            'kind must be ''display'', ''tags'' or ''fields'', got ''%s''.', kind);
end
end
