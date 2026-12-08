% ExtendedDataFig_10_data_preparation.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 10, step 1: input for the Python replay classifier
% (ExtendedDataFig_10_SWR_Classification.ipynb). For each session, bins dHPC spikes
% into 2 ms bins and interpolates position to the bin centers. The recording is split
% at position gaps (> 3 samples), so no bin spans a gap. Each CA1 SWR is stored by
% its start and stop bins.
%
% Inputs (per session): Position_Data_Maze, Ripple_Events_PAPER5,
%   Spike_Data_decode_trial_sleepbox, SessionSet16.
% Output: prepped_session_<n>.mat (struct prepped) in paths.replay_dir.
% -----------------------------------------------------------------------------

clear; clc;
paths = setup_paths();

%% -------- USER SETTINGS --------
dt = 0.002;                        % 2 ms bins
fs_pos = 30;                      % position sampling rate (Hz)
gap_factor = 3;                   % new segment if gap > gap_factor*(1/fs_pos)
speed_thresh = 10;                % cm/s (not used here)
% --------------------------------
pythondir=paths.replay_dir;
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
for in=1:16
savedir=SessionSet16{in};
cd(savedir);
outMat = ['prepped_session_',num2str(in),'.mat'];
load('Position_Data_Maze.mat','Position_Data');pos = Position_Data; 
load('Ripple_Events_PAPER5.mat','ripples');
ind=ripples(:,10)<10 & ripples(:,2)-ripples(:,1)>0.035 & ripples(:,6)==1;
replay=ripples(ind,1:2);
load('Spike_Data_decode_trial_sleepbox.mat','unit_decode','spike_trial');
spikedata=spike_trial; % select for dhpc cells
lia=ismember(unit_decode(:,16),[1,2,5,6]);
unit_dhpc=unit_decode(lia,:);
unit_dhpc(:,18)=[1:size(unit_dhpc,1)];
lia=ismember(spikedata(:,2),unit_dhpc(:,17));
spikedata=spikedata(lia,:);spikedata(:,8)=0;
for i=1:size(unit_dhpc,1)
    ind=spikedata(:,2)==unit_dhpc(i,17);
    spikedata(ind,8)=unit_dhpc(i,18);
end
spikedata(:,2)=spikedata(:,8);

spike_t = double(spikedata(:,1));
spike_id = double(spikedata(:,2));

t_pos = double(pos(:,1));
x_pos = double(pos(:,2));
y_pos = double(pos(:,3));

% Ensure position is sorted by time
[~, ord] = sort(t_pos);
t_pos = t_pos(ord); x_pos = x_pos(ord); y_pos = y_pos(ord);

% Unit list
unit_ids = unique(spike_id);
unit_ids = sort(unit_ids);
nUnits = numel(unit_ids);

% Map unit id -> column
[~, spike_unit_col] = ismember(spike_id, unit_ids);  % col index 1..nUnits

%% 1) Split into contiguous segments based on gaps in position timestamps
dt_pos = 1/fs_pos;
gaps = diff(t_pos);
cut_idx = find(gaps > gap_factor*dt_pos);  % indices BEFORE the gap

seg_starts = [1; cut_idx+1];
seg_ends   = [cut_idx; numel(t_pos)];
nSeg = numel(seg_starts);

fprintf('Detected %d segments.\n', nSeg);

%% 2) For each segment: create bins, bin spikes, interpolate position
counts_all = [];
x_all = [];
y_all = [];
time_s_abs_all = [];
segment_id_all = [];

for seg = 1:nSeg
    i0 = seg_starts(seg);
    i1 = seg_ends(seg);

    t0 = t_pos(i0);
    t1 = t_pos(i1);

    % Bin edges/centers inside this segment
    edges = t0:dt:(t1+dt);               % one extra for right edge
    centers = edges(1:end-1) + dt/2;
    centers = centers(centers <= t1);    % keep bins that fit

    nBins = numel(centers);
    edges = edges(1:nBins+1);

    % Bin spikes within [t0, t1)
    inSeg = (spike_t >= edges(1)) & (spike_t < edges(end));
    st = spike_t(inSeg);
    sc = spike_unit_col(inSeg);

    % Bin index for each spike
    bin_idx = floor((st - edges(1))/dt) + 1;  % 1..nBins
    ok = (bin_idx >= 1) & (bin_idx <= nBins);
    bin_idx = bin_idx(ok);
    sc = sc(ok);

    % Accumulate counts (sparse accumulation)
    C = zeros(nBins, nUnits, 'int16');
    if ~isempty(bin_idx)
        lin = sub2ind([nBins, nUnits], bin_idx, sc);
        % accumarray into a vector then assign
        v = accumarray(lin, 1, [nBins*nUnits, 1]);
        C(:) = int16(v);
    end

    % Interpolate x,y to bin centers
    t_seg = t_pos(i0:i1);
    x_seg = x_pos(i0:i1);
    y_seg = y_pos(i0:i1);

    xq = interp1(t_seg, x_seg, centers, 'linear', 'extrap');
    yq = interp1(t_seg, y_seg, centers, 'linear', 'extrap');

    % Append
    counts_all = [counts_all; C];
    x_all = [x_all; single(xq(:))];
    y_all = [y_all; single(yq(:))];
    time_s_abs_all = [time_s_abs_all; double(centers(:))];
    segment_id_all = [segment_id_all; int32(seg*ones(nBins,1))];
end

T = size(counts_all,1);
fprintf('Total bins T=%d, units=%d\n', T, nUnits);

%% 3) Map replay absolute times -> bin indices using time_s_abs (bin centers)
replay_start_s = double(replay(:,1));
replay_stop_s  = double(replay(:,2));

% start bin: first center >= start time
event_start_bin = arrayfun(@(t) find(time_s_abs_all >= t, 1, 'first'), replay_start_s);
% stop bin: last center <= stop time
event_stop_bin  = arrayfun(@(t) find(time_s_abs_all <= t, 1, 'last'), replay_stop_s);

% Clamp missing (in case a replay time falls outside)
event_start_bin(isempty_idx(event_start_bin)) = 1;
event_stop_bin(isempty_idx(event_stop_bin)) = T;

% Ensure within [1,T]
event_start_bin = max(1, min(T, event_start_bin));
event_stop_bin  = max(1, min(T, event_stop_bin));

% Drop events that cross segment boundaries
keep = true(size(event_start_bin));
for i = 1:numel(event_start_bin)
    s = event_start_bin(i);
    e = event_stop_bin(i);
    keep(i) = (segment_id_all(s) == segment_id_all(e));
end

fprintf('Replay events total=%d, kept (no gap-crossing)=%d\n', numel(keep), sum(keep));

replay_kept = replay(keep,:);
event_start_bin = int32(event_start_bin(keep));
event_stop_bin  = int32(event_stop_bin(keep));

%% 4) Pack outputs
prepped = struct();
prepped.dt = dt;
prepped.counts = counts_all;                % int16 (T x nUnits)
prepped.unit_ids = int32(unit_ids(:));      % (nUnits x 1)
prepped.x = x_all;                          % single (T x 1)
prepped.y = y_all;                          % single (T x 1)
prepped.time_s_abs = time_s_abs_all;        % double (T x 1)
prepped.segment_id = segment_id_all;        % int32 (T x 1)
prepped.replay = replay_kept;               % double (E x 2)
prepped.event_start_bin = event_start_bin;  % int32 (E x 1), 1-based
prepped.event_stop_bin = event_stop_bin;    % int32 (E x 1), 1-based

cd(pythondir);save(outMat, 'prepped', '-v7.3');
fprintf('Saved MATLAB file: %s\n', outMat);
in
end

%% Helper: detect empty indices returned by find
function m = isempty_idx(v)
    m = false(size(v));
    for k = 1:numel(v)
        if isempty(v(k)) || isnan(v(k))
            m(k) = true;
        end
    end
end
