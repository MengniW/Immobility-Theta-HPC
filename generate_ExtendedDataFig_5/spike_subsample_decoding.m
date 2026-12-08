% spike_subsample_decoding.m
% -----------------------------------------------------------------------------
% Builds the data for Extended Data Fig. 5. For each session it decodes each
% (location x behavior) condition and 5 spike-count-matched subsamples (unseeded).
% Set history_dependent below (1: history-dependent, 0: history-independent).
%
% Inputs (per session): ThetaCycle_Decode_Info_dHPC2 and theta_trough_trough_2_v4
%   (and their _noPositionTransition versions; from theta_sequence_ripple_analysis),
%   Position_Data_Maze, Spike_Data_decode_trial_sleepbox, Field_Data_trial_sleepbox,
%   SessionSummary_behavior_states_efficient, SessionSet16.
% Output: Reviewer2_point1_subsample_simplify<suffix>_<in> per session (read by
%   generate_ExtendedDataFig_5).
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------
clear all; close all;

%% Parameters
history_dependent = 1;  % 0: noPositionTransition, 1: history-dependent
if history_dependent
    decode_file = 'ThetaCycle_Decode_Info_dHPC2';
    save_suffix = '_historydepend_1';
    disp('Using history-dependent decoding');
else
    decode_file = 'ThetaCycle_Decode_Info_dHPC2_noPositionTransition';
    save_suffix = '_historydepend_0';
    disp('Using history-independent decoding');
end

homedir = setup_paths().session_index_dir; cd(homedir); load('SessionSet16');
datadir = setup_paths().processed_data_dir;
min_dewinN = 14;
error_tolerant = 0.1;  % matching error tolerance (seconds)
binsize = 2; binmax = 109; bin_edge = binmax + binsize/2;
maze_cutoff = 4; Velocity_Cutoff = 10;
x = -binmax:binsize:binmax;
y = -binmax:binsize:binmax;
[X, Y] = meshgrid(x, y);
PositionBasis = [X(:), Y(:)];
BinSigma = 40; Sigma_Pos = [BinSigma, 0; 0, BinSigma];
DecodeWin = 0.02; WinAdvance = 0.005; Position_Transition_SmoothFactor = 8;
center_threshold = 30;  % cm, for event-based maze distance
reward_dis_cut = 70;    % cm, radial distance cutoff for reward zone
dist_edges = 0:10:250;  % 25 bins for distance histogram
nDistBins = length(dist_edges) - 1;

% Load behavior states data and arm reference angles
cd(datadir);
load('SessionSummary_behavior_states_efficient.mat', 'Position_Video_Set');
behavior_names = behavior_labels();
nBehav = 6;  % number of behavior types
nLoc = 4;    % number of locations (reward, center, in, out)
tN = 5;
meanspike = [];

figure;
for in = 1:16
    savedir = SessionSet16{in};
    cd(savedir);
    load(decode_file, 'deseqall');
    if history_dependent
        load('theta_trough_trough_2_v4', 'thetacycle2');
    else
        load('theta_trough_trough_2_noPositionTransition_v4', 'thetacycle2');
    end
    lia = ismember(deseqall(:,40), thetacycle2(:,21));
    deseqall = deseqall(lia,:);
    deseqall(:,43) = 0;  % associated thetacycle group

    % Match behavior types to theta cycles
    behavior_position = Position_Video_Set{in};
    ruler = behavior_position(:,1); template = thetacycle2(:,6);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    thetacycle_behave = NaN(size(thetacycle2, 1), 1);
    thetacycle_behave(valid_ind) = behavior_position(outputindex(valid_ind), 4);

    % Calculate mean spike counts per (location, behavior_type) condition
    for v = 1:nBehav
        indv = thetacycle_behave == v;
        for b = 1:nLoc
            indb = indv & thetacycle2(:,62) == b;
            if sum(indb)>0
                lia = ismember(deseqall(:,40), thetacycle2(indb, 21));
                deseqall(lia, 43) = b + v/10;
                a = histcounts(deseqall(lia,6), [0:2:30]); a = a(:)'/sum(a);
                meanspike(in, b, v, :) = [nanmean(deseqall(lia,6)), sum(indb), sum(lia), max(deseqall(lia,6)), a];
            else
                meanspike(in, b, v, :) = nan;
                meanspike(in, b, v, 2) = 0;
            end
        end
    end

    subplot(4,4,in);histogram(deseqall(:,6));title(mean(deseqall(:,6)>30));

    % Prepare for decoding
    load('Position_Data_Maze.mat');
    indv = Position_Data(:,5) >= Velocity_Cutoff;
    PositionTrain = Position_Data(indv, 2:3);
    PosProbDist = zeros(size(PositionBasis, 1), 1);
    for i = 1:size(PositionBasis, 1)
        PosProbDist(i) = sum(mvnpdf(PositionBasis(i,:), PositionTrain, Sigma_Pos));
    end
    PosProbDist = PosProbDist / sum(PosProbDist);
    PosProbDist0 = PosProbDist;
    indnan1d = log10(PosProbDist0) < -maze_cutoff; PosProbDist0(indnan1d) = nan;
    maze1d = [~indnan1d, PositionBasis];
    maze1d_position = maze1d(maze1d(:,1) > 0, 2:3);
    Position_Transition = zeros(size(maze1d_position, 1));
    for i = 1:size(maze1d_position, 1)
        indpos = find(Position_Data(1:end-1,5) >= 10 & abs(Position_Data(1:end-1,2) - maze1d_position(i,1)) <= binsize/2 & abs(Position_Data(1:end-1,3) - maze1d_position(i,2)) <= binsize/2);
        pospost = Position_Data(indpos+1, 2:3);
        for j = 1:size(maze1d_position, 1)
            indpospost = (abs(pospost(:,1) - maze1d_position(j,1)) <= binsize/2 & abs(pospost(:,2) - maze1d_position(j,2)) <= binsize/2);
            Position_Transition(i,j) = mean(indpospost);
        end
    end
    Position_Transition_Smooth = [];
    for i = 1:size(Position_Transition, 1)
        ind = vecnorm(maze1d_position(:,1:2) - maze1d_position(i,1:2), 2, 2) <= Position_Transition_SmoothFactor * binsize;
        Position_Transition_Smooth(i,:) = nanmean(Position_Transition(ind,:), 1);
    end


    load('Spike_Data_decode_trial_sleepbox.mat', 'unit_decode', 'spike_trial');
    load('Field_Data_trial_sleepbox.mat', 'Field_Data');
    spikedata = spike_trial;
    lia = ismember(unit_decode(:,16), [1,2,5,6]);
    unit_dhpc = unit_decode(lia,:);
    unit_dhpc(:,18) = [1:size(unit_dhpc,1)];
    Field_Data = Field_Data(:,:,lia);
    lia = ismember(spikedata(:,2), unit_dhpc(:,17));
    spikedata = spikedata(lia,:); spikedata(:,8) = 0;
    for i = 1:size(unit_dhpc, 1)
        ind = spikedata(:,2) == unit_dhpc(i,17);
        spikedata(ind, 8) = unit_dhpc(i, 18);
    end
    spikedata(:,2) = spikedata(:,8);
    spikedata(:,7:10) = Position_Data(spikedata(:,7), [5,2,3,4]);

    % Original decoding for each (b,v) condition
    % thetaseq_dist columns: 1 mean spike N, 2 decoded fraction (3-33 unused).
    spikedata(:,11:12) = 0;
    nMetrics = 8 + nDistBins;  % 33
    thetaseq_dist = nan(nLoc * nBehav, nMetrics);
    original_data = [];
    for b = 1:nLoc
        for v = 1:nBehav
            % Skip v=1:5 for b=3:4 (inbound/outbound)
            if (b == 3 || b == 4) && v >= 1 && v <= 5
                original_data{b,v} = [];
                continue;
            end
            deseq = deseqall(deseqall(:,43) == b + v/10, :);
            if isempty(deseq)
                disp(['  skip empty condition b=', num2str(b), ' v=', num2str(v)]);
                original_data{b,v} = [];
                continue;
            end
            % associated spikes
            ruler = deseq(:,1); template = spikedata(:,1); [outputindex, error] = match(template, ruler, 0);
            indspike = abs(error) <= DecodeWin/2;
            spikedata(indspike, 11) = b + v/10;
            spikedata(indspike, 12) = spikedata(indspike, 12) + 1;
            spike = spikedata(indspike, [1,2,8,9,7,5]);
            [Decoded_Sequence, ~, ~, decode_sub_ratio, subsample_decode_index] = BAYESIAN_DECODING_8ARM1D_Continuous_byWindows_fast(spike, Field_Data, deseq, maze1d, Position_Transition_Smooth, Position_Data, DecodeWin, WinAdvance);

            deseq_t = deseq(subsample_decode_index,:);
            lia = ismember(thetacycle2(:,21), unique(deseq_t(:,40)));
            thetacycle_t = thetacycle2(lia,:);
            thetacycle_t(:,[24,80:84]) = nan;
            for i = 1:size(thetacycle_t, 1)
                ind = deseq_t(:,40) == thetacycle_t(i,21);
                thetacycle_t(i,24) = sum(ind);
                if sum(ind) > 0
                    thetacycle_t(i,80:84) = nanmean(Decoded_Sequence(ind,[8,2:5]),1);
                end
            end
            thetaseq_dist(v + (b-1)*nBehav, 1:2) = [nanmean(Decoded_Sequence(:,6)), decode_sub_ratio];  % arm-based cols dropped (unused by Extended Data Fig. 5)
            original_data{b,v}.deseq = deseq_t;
            original_data{b,v}.Decoded_Sequence = Decoded_Sequence;
            original_data{b,v}.thetacycle = thetacycle_t;
        end
    end

    disp('now calculate subsampling')
    nSubMetrics = 9 + nDistBins;  % subsample ratio, then the thetaseq_dist layout (1:3 used)
    subsample = nan(nLoc, nBehav, tN, nSubMetrics);
    subsample_data = [];
    for b = 1:nLoc
        for v = 1:nBehav
            if ~(b == 1 & v == 1)  % skip baseline (reward immobility)
                % Skip v=1:5 for b=3:4 (inbound/outbound)
                if (b == 3 || b == 4) && v >= 1 && v <= 5
                    continue;
                end
                deseq = deseqall(deseqall(:,43) == b + v/10, :);
                if isempty(deseq)
                    disp(['  skip empty subsample condition b=', num2str(b), ' v=', num2str(v)]);
                    continue;
                end
                indspike = spikedata(:,11) == b + v/10;
                spike = spikedata(indspike, [1,2,8,9,7,5]);
                subsampleRatio = meanspike(in, 1, 1, 1) / meanspike(in, b, v, 1);
                for t = 1:tN
                    % Unseeded draw.
                    keepIdx = rand(size(spike,1), 1) <= subsampleRatio;
                    spike_sub = spike(keepIdx,:);
                    [Decoded_Sequence, ~, ~, decode_sub_ratio, subsample_decode_index] = BAYESIAN_DECODING_8ARM1D_Continuous_byWindows_fast(spike_sub, Field_Data, deseq, maze1d, Position_Transition_Smooth, Position_Data, DecodeWin, WinAdvance);

                    deseq_t = deseq(subsample_decode_index,:);
                    lia = ismember(thetacycle2(:,21), unique(deseq_t(:,40)));
                    thetacycle_t = thetacycle2(lia,:);
                    thetacycle_t(:,[24,80:84]) = nan;
                    for i = 1:size(thetacycle_t, 1)
                        ind = deseq_t(:,40) == thetacycle_t(i,21);
                        thetacycle_t(i,24) = sum(ind);
                        if sum(ind) > 0
                            thetacycle_t(i,80:84) = nanmean(Decoded_Sequence(ind,[8,2:5]),1);
                        end
                    end
                    subsample(b, v, t, 1:3) = [subsampleRatio, nanmean(Decoded_Sequence(:,6)), decode_sub_ratio];  % arm-based cols dropped (unused by Extended Data Fig. 5)

                    subsample_data{b,v,t}.deseq = deseq_t;
                    subsample_data{b,v,t}.Decoded_Sequence = Decoded_Sequence;
                    subsample_data{b,v,t}.subsample_decode_index = subsample_decode_index;
                    subsample_data{b,v,t}.keepIdx = keepIdx;
                    subsample_data{b,v,t}.thetacycle = thetacycle_t;
                    disp(['finish b,v,t: ', num2str([b,v,t])]);
                end
            end
        end
    end
    cd(savedir);
    save(['Reviewer2_point1_subsample_simplify', save_suffix, '_', num2str(in)], 'original_data', 'thetaseq_dist', ...
        'subsample_data', 'subsample', 'thetacycle2', 'deseqall', 'spikedata', ...
        'Position_Transition', 'Position_Transition_Smooth', 'maze1d', 'PosProbDist', 'meanspike', ...
        'tN', 'min_dewinN', 'thetacycle_behave', 'dist_edges', '-v7.3');
    in
end
