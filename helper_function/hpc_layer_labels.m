function out = hpc_layer_labels(kind)
%HPC_LAYER_LABELS Names of the seven dorsal hippocampal layers.
%
%   hpc_layer_labels()          display names (legends, tick labels, titles)
%   hpc_layer_labels('tags')    identifier-safe names (table column names)
%   hpc_layer_labels('probe11') the 7 dorsal layers plus 4 ventral sites, as in
%                               HPC_layer_name
%
% Index i is column i of LFP_HPC and row i of dHPC_layer7channel3, from superficial
% to deep.
%
%   i  display     tag       on the probe
%   1  CA1 sp      CA1sp     dorsal CA1 stratum pyramidale
%   2  CA1 sr      CA1sr     dorsal CA1 stratum radiatum
%   3  CA1 slm     CA1slm    dorsal CA1 stratum lacunosum-moleculare
%   4  DG oml      DGoml     dentate outer molecular layer
%   5  DG mml      DGmml     dentate middle molecular layer
%   6  DG gcl      DGgcl     dentate granule cell layer
%   7  CA3         CA3       dorsal CA3
%
% Plots that run from deep to superficial (LFP traces, CSD images) use
% flip(hpc_layer_labels()).
%
% See also BEHAVIOR_LABELS, SOURCE_DATA_PANELS.

if nargin < 1 || isempty(kind)
    kind = 'display';
end

switch lower(kind)
    case 'display'
        out = {'CA1 sp','CA1 sr','CA1 slm','DG oml','DG mml','DG gcl','CA3'};
    case 'tags'
        out = {'CA1sp','CA1sr','CA1slm','DGoml','DGmml','DGgcl','CA3'};
    case 'probe11'
        out = [{'CA1 sp','CA1 sr','CA1 slm','DG oml','DG mml','DG gcl','CA3'}, ...
               {'vCA3','vDG','vCA1 rad','v CA1/Sub'}];
    otherwise
        error('hpc_layer_labels:unknownKind', ...
            'kind must be ''display'', ''tags'' or ''probe11'', got ''%s''.', kind);
end
end
