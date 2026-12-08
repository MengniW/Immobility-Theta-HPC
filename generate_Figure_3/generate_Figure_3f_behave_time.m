% generate_Figure_3f_behave_time.m
% Fig.3f
% Calculate mean total duration and theta duration per visit across sessions
% for each behavior type, with run split into inbound/outbound at reward zone.
%
% X-axis categories (15 total):
%   1-5:  Reward (b=1) behaviors 1-5 (immobility, rearing, micromovements, head scanning, turning)
%   6:    Reward run inbound  (b=1, behave=6, dir_change<0)
%   7:    Reward run outbound (b=1, behave=6, dir_change>0)
%   8-12: Center (b=2) behaviors 1-5
%   13:   Center run (b=2, behave=6, no direction split)
%   14:   Inbound run  (b=3, behave=6)
%   15:   Outbound run (b=4, behave=6)
%
% Output: cache Figure3f_behave_time_review_hd1_v1 (built on first run), one figure,
% and Source Data for Figure 3f.

clear all; close all;
paths = setup_paths();

%% Parameters
homedir = paths.session_index_dir;
datadir = paths.processed_data_dir;
LFP_Frequency = 625;
error_tolerant = 0.1;
lowtheta_dur = 0.2;
none_cutoff = -1;
doPlot = 0;
history_dependent = 1;   % the published decoder; not a knob here
assert(history_dependent == 1, 'generate_Figure_3f_behave_time draws the published hd=1 panel.');
reward_dis_cut = 70;

% Set decoding file
if history_dependent
    decode_file = 'ThetaCycle_Decode_Info_dHPC2';
else
    decode_file = 'ThetaCycle_Decode_Info_dHPC2_noPositionTransition';
end

%% Output shape: 15 categories x 2 metrics (total_dur, theta_dur) per session
nSessions = 16;
nCat = 15;
% session_mean_dur(session, category, metric): mean across visits
%   metric 1 = total duration per visit (s)
%   metric 2 = theta duration per visit (s)
cache_file = 'Figure3f_behave_time_review_hd1_v1';

if ~exist(fullfile(datadir,[cache_file,'.mat']),'file')  % recompute only if the cached dataset is missing
% Load session list and behavior data
cd(homedir); load('SessionSet16');
cd(datadir); load('SessionSummary_behavior_states_efficient.mat', 'Position_Video_Set');

session_mean_dur = nan(nSessions, nCat, 2);
session_nvisits  = nan(nSessions, 1);  % number of visits per session

% Process each session
for in = 1:nSessions
    savedir = SessionSet16{in};
    cd(savedir);

    % Load required data
    load(decode_file, 'thetacycle', 'pksets');
    load('new_reward_center_in_out', 'pos_behave_marker');
    load('Position_Data_Maze.mat');
    load('Analyze_Theta_Cycle_Broad', 'reftheta');
    load('Ripple_Events_PAPER5.mat', 'ripples');

    % Load behavior states
    behavior_position = Position_Video_Set{in};

    % Filter ripples
    ind = ripples(:,10) < 10 & ripples(:,2) - ripples(:,1) > 0.035 & ripples(:,6) == 1;
    ripples = ripples(ind,:);

    %% Compute low theta mask
    ruler = Position_Data(:,1); template = reftheta(:,1);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    reftheta(:,7) = NaN;
    reftheta(valid_ind,7) = Position_Data(outputindex(valid_ind), 5);
    [~, lowtheta_mask] = find_low_theta_segments(reftheta(:,3), reftheta(:,7), LFP_Frequency, lowtheta_dur, doPlot, none_cutoff);

    %% Mark theta cycles overlapping ripples
    thetacycle(:,79) = 0;
    for i = 1:size(ripples, 1)
        ind = thetacycle(:,6) >= ripples(i,1) - 0.05 & thetacycle(:,6) <= ripples(i,2) + 0.05;
        thetacycle(ind, 79) = i;
    end

    %% Match reftheta to Position_Data for location/visit
    ruler = Position_Data(:,1); template = reftheta(:,1);
    [idx_pbm, error_pbm] = match(template, ruler, 0);
    valid_pbm = abs(error_pbm) < error_tolerant;
    reftheta_loc   = NaN(size(reftheta, 1), 1);
    reftheta_visit = NaN(size(reftheta, 1), 1);
    reftheta_loc(valid_pbm)   = pos_behave_marker(idx_pbm(valid_pbm), 3);
    reftheta_visit(valid_pbm) = pos_behave_marker(idx_pbm(valid_pbm), 4);

    %% Match reftheta to behavior_position for behavior type (1-6)
    ruler = behavior_position(:,1); template = reftheta(:,1);
    [idx_bp, error_bp] = match(template, ruler, 0);
    valid_bp = abs(error_bp) < error_tolerant;
    reftheta_behave = NaN(size(reftheta, 1), 1);
    reftheta_behave(valid_bp) = behavior_position(idx_bp(valid_bp), 4);

    %% Compute direction change on reftheta samples
    [~,~,~,~,locdis_change] = calculate_location_movement(Position_Data);
    % locdis_change is defined on Position_Data timepoints
    % Map to reftheta samples using the already-computed idx_pbm
    reftheta_dir = NaN(size(reftheta, 1), 1);
    reftheta_dir(valid_pbm) = locdis_change(idx_pbm(valid_pbm));

    %% Create exclusive state masks on reftheta
    % Ripple mask
    reftheta_ripple = false(size(reftheta, 1), 1);
    for ri = 1:size(ripples, 1)
        reftheta_ripple(reftheta(:,1) >= ripples(ri,1) & reftheta(:,1) <= ripples(ri,2)) = true;
    end

    % None mask (low theta, not during ripples)
    reftheta_none = (lowtheta_mask >= lowtheta_dur) & ~reftheta_ripple;

    % Theta mask (from theta cycles not overlapping ripples)
    reftheta_theta = false(size(reftheta, 1), 1);
    for ti = 1:size(thetacycle, 1)
        if thetacycle(ti, 79) == 0
            reftheta_theta(thetacycle(ti,1):thetacycle(ti,2)) = true;
        end
    end

    % Mutually exclusive (priority: ripple > theta > none)
    reftheta_theta_excl = reftheta_theta & ~reftheta_ripple;

    %% Compute per-visit durations for each of the 15 categories
    nVisits = size(pksets, 1);
    session_nvisits(in) = nVisits;

    % visit_dur(visit, category, metric): per-visit durations
    visit_dur = nan(nVisits, nCat, 2);

    % Compute per-visit validity flags (same as figure4)
    qualifyReward = pksets(:,3) >= reward_dis_cut & pksets(:,3) < 125 & pksets(:,27) <= 30;
    qualifyCenter = pksets(:,28) <= 30;

    for i = 1:nVisits
        % --- Reward (b=1): categories 1-7 ---
        b = 1;
        for v = 1:7
            if v <= 5
                indb_lfp = reftheta_loc == b & reftheta_visit == i & reftheta_behave == v;
            elseif v == 6
                % Run inbound at reward: behave==6 AND dir_change < 0
                indb_lfp = reftheta_loc == b & reftheta_visit == i & reftheta_behave == 6 & reftheta_dir < 0;
            elseif v == 7
                % Run outbound at reward: behave==6 AND dir_change > 0
                indb_lfp = reftheta_loc == b & reftheta_visit == i & reftheta_behave == 6 & reftheta_dir > 0;
            end
            cat_idx = v;  % categories 1-7
            if qualifyReward(i)
                visit_dur(i, cat_idx, 1) = sum(indb_lfp) / LFP_Frequency;
                visit_dur(i, cat_idx, 2) = sum(indb_lfp & reftheta_theta_excl) / LFP_Frequency;
            end
        end

        % --- Center (b=2): categories 8-13 ---
        b = 2;
        for v = 1:6
            if v <= 5
                indb_lfp = reftheta_loc == b & reftheta_visit == i & reftheta_behave == v;
            else  % v==6: all running (no direction split at center)
                indb_lfp = reftheta_loc == b & reftheta_visit == i & reftheta_behave == 6;
            end
            cat_idx = 7 + v;  % categories 8-13
            if qualifyCenter(i)
                visit_dur(i, cat_idx, 1) = sum(indb_lfp) / LFP_Frequency;
                visit_dur(i, cat_idx, 2) = sum(indb_lfp & reftheta_theta_excl) / LFP_Frequency;
            end
        end

        % --- Inbound run (b=3, behave=6): category 14 ---
        indb_lfp = reftheta_loc == 3 & reftheta_visit == i & reftheta_behave == 6;
        visit_dur(i, 14, 1) = sum(indb_lfp) / LFP_Frequency;
        visit_dur(i, 14, 2) = sum(indb_lfp & reftheta_theta_excl) / LFP_Frequency;

        % --- Outbound run (b=4, behave=6): category 15 ---
        indb_lfp = reftheta_loc == 4 & reftheta_visit == i & reftheta_behave == 6;
        visit_dur(i, 15, 1) = sum(indb_lfp) / LFP_Frequency;
        visit_dur(i, 15, 2) = sum(indb_lfp & reftheta_theta_excl) / LFP_Frequency;
    end

    % Average across visits for this session
    session_mean_dur(in, :, 1) = nanmean(visit_dur(:, :, 1), 1);
    session_mean_dur(in, :, 2) = nanmean(visit_dur(:, :, 2), 1);

    clear pksets thetacycle reftheta ripples Position_Data pos_behave_marker behavior_position locdis_change
    fprintf('Session %d/%d completed (%d visits)\n', in, nSessions, nVisits);
end
cd(datadir); save(cache_file, 'session_mean_dur', 'session_nvisits');
else
cd(datadir); load(cache_file, 'session_mean_dur', 'session_nvisits');
end

%% Plot figure
% Reward (1-7): the 5 non-running states, then running split by direction.
% Center (8-13): all 6 states. Travel (14-15): inbound / outbound running.
b6 = behavior_labels();
cat_labels = [b6(1:5), {'running inbound','running outbound'}, ...
              b6, ...
              {'running inbound','running outbound'}];

% Group boundaries for visual separation
group_edges = [0.5, 7.5, 13.5, 15.5];  % reward | center | in/out

figure; set(gcf, 'Color', 'w', 'Position', [100 100 1200 500]);
hold on;
% Plot mean lines for both metrics
metric_colors = [0.2 0.2 0.8; 0.8 0.2 0.2];  % blue for total, red for theta
metric_names = {'Total duration', 'Theta duration'};
x_offset = [-0.15, 0.15];  % shift left/right to avoid overlap
% Group indices: reward(1-7), center(8-13), travel(14-15)
group_cat = {1:7, 8:13, 14:15};
for m = 1:2
    xpos = (1:nCat) + x_offset(m);
    % Session dots (all categories)
    for s = 1:nSessions
        plot(xpos, session_mean_dur(s, :, m), 'o', ...
             'Color', metric_colors(m,:)*0.5 + 0.5, 'MarkerSize', 6, ...
             'MarkerFaceColor', metric_colors(m,:)*0.3 + 0.7, 'HandleVisibility', 'off');
    end
    % Grand mean line - connect within each group only
    grand_mean = nanmean(session_mean_dur(:, :, m), 1);
    for g = 1:length(group_cat)
        idx = group_cat{g};
        if g == 1
            plot(xpos(idx), grand_mean(idx), '-o', 'Color', metric_colors(m,:), ...
                 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', metric_colors(m,:), ...
                 'DisplayName', metric_names{m});
        else
            plot(xpos(idx), grand_mean(idx), '-o', 'Color', metric_colors(m,:), ...
                 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', metric_colors(m,:), ...
                 'HandleVisibility', 'off');
        end
    end
end

% Formatting
set(gca, 'XTick', 1:nCat, 'XTickLabel', cat_labels, 'FontSize', 15);
xtickangle(45);
xlim([0.5, nCat + 0.5]);
ylabel('Duration per Visit (s)', 'FontSize', 15);
title('Mean Duration per Visit', 'FontSize', 15);
legend('show', 'FontSize', 15, 'Location', 'best');

yl_tmp=8;
% Group labels at top
text(4, yl_tmp*0.95, 'Reward', 'HorizontalAlignment', 'center', 'FontSize', 13, 'FontWeight', 'bold', 'Color', [0.7 0.1 0.1]);
text(10.5, yl_tmp*0.95, 'Center', 'HorizontalAlignment', 'center', 'FontSize', 13, 'FontWeight', 'bold', 'Color', [0.1 0.1 0.7]);
text(14.5, yl_tmp*0.95, 'Travel', 'HorizontalAlignment', 'center', 'FontSize', 13, 'FontWeight', 'bold', 'Color', [0.1 0.5 0.1]);

% Save figure
save_figure('figure_3_behave_time');
fprintf('Figure saved.\n');

%% ---- Source Data 3f ----------------------------------------------------
% One row per session (the plotted dots).
beh_tags = behavior_labels('tags');
if ~strcmp(beh_tags{6}, 'running')
    error('generate_Figure_3f_behave_time:behaviorOrder', ...
        'Behavior code 6 is no longer running; the category order assumes it is.');
end
cat_tags = [strcat('reward_', beh_tags(1:5)), ...
            {'reward_running_inbound','reward_running_outbound'}, ...
            strcat('center_', beh_tags), ...
            {'arm_running_inbound','arm_running_outbound'}];
source_data_write('3f', array2table( ...
    [(1:nSessions)', session_mean_dur(:,:,1), session_mean_dur(:,:,2)], ...
    'VariableNames', [{'session'}, strcat(cat_tags, '_total_duration_s'), ...
                                   strcat(cat_tags, '_theta_duration_s')]));
