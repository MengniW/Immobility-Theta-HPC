% generate_ExtendedDataFig_10_c_distance.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 10c: decoded distance by replay type (continuous, fragmented,
% stationary) during behaviors 1-3, using the labels from
% generate_ExtendedDataFig_10_ab_SWR_type. Distances are taken per decoding event
% (deseqall), not averaged per SWR. Also computes the occurrence rate of each type
% (Extended Data Fig. 10b).
%
% Inputs: Reviewer2_point8<suffix>_replaytype (from
%   generate_ExtendedDataFig_10_ab_SWR_type), SessionSummary_behavior_states_efficient,
%   SessionSet16; per session ThetaCycle_Decode_Info_dHPC2 (from
%   theta_sequence_ripple_analysis), Position_Data_Maze, new_reward_center_in_out.
% Output: cache Reviewer_2_point_4_distance_v2<suffix> (built only if missing), the
%   figure, and Source Data for Extended Data Fig. 10c and the 10b occurrence rate.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------

clear all; close all;
paths = setup_paths();

%% Setup
homedir = paths.session_index_dir;
datadir = paths.processed_data_dir;
timewin = 0.01;
posdt = 0.0335;  % Position sampling interval (seconds)
error_tolerant = 0.1;  % matching error tolerance (seconds)
history_dependent = 1;

% Set decoding file based on history_dependent switch
if history_dependent
    decode_file = 'ThetaCycle_Decode_Info_dHPC2';
    save_suffix = '_history_dependent';
    disp('Using history-dependent decoding');
else
    decode_file = 'ThetaCycle_Decode_Info_dHPC2_noPositionTransition';
    save_suffix = '_history_independent';
    disp('Using history-INdependent decoding');
end

%% Load Session Data and Replay Classification
cd(homedir); load('SessionSet16');
cd(datadir);
load(['Reviewer2_point8' save_suffix '_replaytype.mat'], 'rippleall');
load(fullfile(datadir, 'SessionSummary_behavior_states_efficient.mat'), 'Position_Video_Set');

% Filter rippleall: valid location, visit, behavior, and has replay type
rippleall = rippleall(rippleall(:,11)>0 & rippleall(:,12)>0 & rippleall(:,26)<=3 & rippleall(:,34)>0,:);

fprintf('\nTotal ripples with classification: %d\n', size(rippleall, 1));
fprintf('  Continuous (type=1): %d\n', sum(rippleall(:,34)==1));
fprintf('  Fragmented (type=2): %d\n', sum(rippleall(:,34)==2));
fprintf('  Stationary (type=3): %d\n', sum(rippleall(:,34)==3));

%% Initialize Output Arrays
n_types = 3;
type_labels = {'Continuous', 'Fragmented', 'Stationary'};

% Distance data: sessions x locations x replay_types x metrics (combined behaviors 1-3)
% Metrics: [n_deseq, mean_maze, histogram(24 bins for 0:10:240)]
ripples_dis_type = nan(16, 2, n_types, 26);

% Center signed distance: sessions x replay_types x 30 bins (combined behaviors 1-3)
ripples_dis_center_signed_type = nan(16, n_types, 30);

% Occurrence rate: sessions x locations x replay_types (combined behaviors 1-3)
ripple_rate_type = nan(16, 2, n_types);

%% Process Each Session
if ~exist(fullfile(datadir, ['Reviewer_2_point_4_distance_v2' save_suffix '.mat']), 'file')  % recompute only if the cache is missing
for in = 1:16
    fprintf('\nProcessing session %d/%d...\n', in, 16);
    savedir_sess = SessionSet16{in};
    cd(savedir_sess);

    % Load session decoding data
    load(decode_file, 'deseqall', 'linear_pos', 'pksets');
    load('Position_Data_Maze.mat');
    load('new_reward_center_in_out', 'pos_behave_marker');

    % Match Position_Data to behavior_position for per-sample behavior type
    behavior_position = Position_Video_Set{in};
    ruler_beh = behavior_position(:,1);
    template_beh = Position_Data(:,1);
    [idx_beh, error_beh] = match(template_beh, ruler_beh, 0);
    valid_beh = abs(error_beh) < error_tolerant;
    positiondata_behavior = NaN(size(Position_Data, 1), 1);
    positiondata_behavior(valid_beh) = behavior_position(idx_beh(valid_beh), 4);

    % Get session ripples from rippleall (already has location, visit, behavior, replay type)
    ripples = rippleall(rippleall(:,19)==in, :);
    fprintf('  Session ripples: %d (Cont=%d, Frag=%d, Stat=%d)\n', ...
            size(ripples, 1), sum(ripples(:,34)==1), ...
            sum(ripples(:,34)==2), sum(ripples(:,34)==3));

    % Behavior code copied to col 35, which the behavior filters below read.
    ripples(:,35) = ripples(:,26);

    % Calculate coming_from_arm for ripples (for center signed distance)
    coming_from_arm_ripple = nan(size(ripples, 1), 1);
    pksets(:,7) = round(pksets(:,7));
    for i = 1:size(pksets, 1)-1
        if pksets(i,1) == pksets(i+1,1)
            ind_cf = ripples(:,3) >= pksets(i,4) & ripples(:,3) <= pksets(i+1,4) & ripples(:,11) == 2;
            coming_from_arm_ripple(ind_cf) = pksets(i,2);
        end
    end

    % Per-event maze distance (linear_pos col 9)
    linear_pos(:,8) = deseqall(:,8); % straight Euclidean per event
    linear_pos(:,9) = sum(linear_pos(:,[2,4]), 2); % via-center sum
    indp = linear_pos(:,5)==linear_pos(:,6) | linear_pos(:,5)==0 | linear_pos(:,6)==0;
    linear_pos(indp, 9) = linear_pos(indp, 8); % collapse to straight when same arm or center

    % Tag each deseqall event with its parent ripple index (0 if not in any ripple)
    deseqall(:,46) = 0;
    for i = 1:size(ripples, 1)
        ind = deseqall(:,1) >= ripples(i,1)-timewin & deseqall(:,1) <= ripples(i,2)+timewin;
        deseqall(ind, 46) = i;
    end

    %% Distance distributions per replay type and location (deseqall-based)
    for type_idx = 1:n_types
        ind_type = ripples(:,34) == type_idx;

        for b = 1:2  % Reward (1) and Center (2)
            indb = ind_type & ripples(:,11)==b & (ripples(:,35)==1 | ripples(:,35)==2 | ripples(:,35)==3);
            rip_idx_set = find(indb);
            lia_d = ismember(deseqall(:,46), rip_idx_set) & deseqall(:,46) > 0;
            n_d = sum(lia_d);
            if n_d > 0
                h_maze = histcounts(linear_pos(lia_d, 9), 0:10:240) / n_d;
                m_maze = nanmean(linear_pos(lia_d, 9));
                ripples_dis_type(in, b, type_idx, :) = [n_d, m_maze, h_maze];
            else
                ripples_dis_type(in, b, type_idx, :) = [0, nan, zeros(1, 24)];
            end
        end

        % Center signed distance (deseqall-based)
        indb_center = ind_type & ripples(:,11)==2 & (ripples(:,35)==1 | ripples(:,35)==2 | ripples(:,35)==3);
        rip_idx_center = find(indb_center);
        lia_d = ismember(deseqall(:,46), rip_idx_center) & deseqall(:,46) > 0;
        if sum(lia_d) > 0
            d_val_d       = linear_pos(lia_d, 9);
            decoded_arm_d = linear_pos(lia_d, 6);  % 0 = center, 1-8 arms
            ripple_idx_d  = deseqall(lia_d, 46);
            cfa_d         = coming_from_arm_ripple(ripple_idx_d);

            is_from = (decoded_arm_d == cfa_d) & (cfa_d > 0);
            d_signed = d_val_d;
            d_signed(is_from) = -d_signed(is_from);

            valid_cfa = cfa_d > 0;
            if sum(valid_cfa) > 0
                h_c = histcounts(d_signed(valid_cfa), -150:10:150);
                if sum(h_c) > 0
                    ripples_dis_center_signed_type(in, type_idx, :) = h_c / sum(h_c);
                end
            end
        end
    end

    %% Occurrence rates: SWR count / time in behaviors 1-3, per visit
    nvisits = size(pksets, 1);
    visit_rate_type = nan(nvisits, 2, n_types);

    for i = 1:nvisits
        for b = 1:2
            indb_pos = pos_behave_marker(:,3) == b & pos_behave_marker(:,4) == i;
            time_b123 = sum(indb_pos & (positiondata_behavior == 1 | positiondata_behavior == 2 | positiondata_behavior == 3)) * posdt;
            if time_b123 > 0
                for type_idx = 1:n_types
                    rip_count = sum(ripples(:,11)==b & ripples(:,12)==i & (ripples(:,35)==1 | ripples(:,35)==2 | ripples(:,35)==3) & ripples(:,34)==type_idx);
                    visit_rate_type(i, b, type_idx) = rip_count / time_b123;
                end
            end
        end
    end
    ripple_rate_type(in, :, :) = squeeze(nanmean(visit_rate_type, 1));

    clear pksets deseqall linear_pos ripples positiondata_behavior behavior_position pos_behave_marker
    disp(['Session completed: ', num2str(in)]);
end

    %% Save Results
    cd(datadir);
    save_file = ['Reviewer_2_point_4_distance_v2' save_suffix '.mat'];
    save(save_file, 'ripples_dis_type', 'ripples_dis_center_signed_type', ...
         'ripple_rate_type', 'type_labels', 'n_types', 'history_dependent', 'rippleall', '-v7.3');
    fprintf('\nSaved results to: %s\n', save_file);

else
    %% Load Previously Saved Results
    cd(datadir);
    save_file = ['Reviewer_2_point_4_distance_v2' save_suffix '.mat'];
    fprintf('\nLoading saved results from: %s\n', save_file);
    load(save_file, 'ripples_dis_type', 'ripples_dis_center_signed_type', ...
         'ripple_rate_type', 'type_labels', 'n_types', 'history_dependent', 'rippleall');
    fprintf('Data loaded successfully.\n');
end

%% Generate Plots
fprintf('\nGenerating plots...\n');

% Define colors for replay types
type_colors = [
    0.1216, 0.4667, 0.7059;  % steel blue - continuous
    0.8902, 0.4667, 0.0627;  % burnt orange - fragmented
    0.2000, 0.6275, 0.6706;  % teal - stationary
    0.3, 0.3, 0.3            % gray - all ripples
];

% Behavior colors (v=1:3)
plotcolors = [
    0,    0.4470, 0.7410;      % 1 blue - Immobile
    0.8500, 0.3250, 0.0980;    % 2 orange - Rear
    0.9290, 0.6940, 0.1250     % 3 yellow - Mini
];

b6 = behavior_labels();
sub_names = b6(1:3);   % immobility, rearing, micromovements only
bname = {'Reward', 'Center'};
x_bins_24 = 5:10:235; % bin centers for edges [0:10:240], 24 bins
x_bins_signed = -145:10:145; % bin centers for signed distance

%% Figure (2 x 2 subplots)
figure('Position', [50 50 2000 1000], 'Color', 'w');

% Prepare data for all subplots
mean_dist_reward = nan(16, n_types);
mean_dist_center = nan(16, n_types);

for type_idx = 1:n_types
    mean_dist_reward(:, type_idx) = ripples_dis_type(:, 1, type_idx, 2);
    mean_dist_center(:, type_idx) = ripples_dis_type(:, 2, type_idx, 2);
end

% Occurrence rate data
rate_data_rew = squeeze(ripple_rate_type(:, 1, :));
mean_rate_rew = nanmean(rate_data_rew, 1);
sem_rate_rew = nanstd(rate_data_rew, 0, 1) / sqrt(16);

rate_data_cen = squeeze(ripple_rate_type(:, 2, :));
mean_rate_cen = nanmean(rate_data_cen, 1);
sem_rate_cen = nanstd(rate_data_cen, 0, 1) / sqrt(16);

% Rat at reward: distance distribution (panel c, middle)
subplot(2, 2, 2);
h_leg = [];
for type_idx = 1:n_types
    rip_data_24 = squeeze(ripples_dis_type(:, 1, type_idx, 3:26)); % 16x24
    mean_r = nanmean(rip_data_24, 1);
    sem_r = nanstd(rip_data_24, 0, 1) ./ sqrt(sum(~isnan(rip_data_24), 1));
    h = plot(x_bins_24, mean_r, '-', 'Color', type_colors(type_idx,:), 'LineWidth', 2.5); hold on;
    h_leg = [h_leg, h];
    patch([x_bins_24, fliplr(x_bins_24)], [mean_r+sem_r, fliplr(mean_r-sem_r)], ...
          type_colors(type_idx,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
end
xlim([0 220]);
yl = ylim; ylim([0 yl(2)]);
xlabel('Distance (cm)', 'FontSize', 15);
ylabel('Proportion', 'FontSize', 15);
title('Reward Distance (deseqall-based)', 'FontSize', 15, 'FontWeight', 'bold');
legend(h_leg, type_labels, 'Location', 'northeast', 'FontSize', 10);
box off; set(gca, 'TickDir', 'out', 'FontSize', 12);

% Rat at center: signed distance distribution (panel c, right)
subplot(2, 2, 3);
h_leg = [];
for type_idx = 1:n_types
    rip_data = squeeze(ripples_dis_center_signed_type(:, type_idx, :));
    mean_r = nanmean(rip_data, 1);
    sem_r = nanstd(rip_data, 0, 1) ./ sqrt(sum(~isnan(rip_data), 1));
    h = plot(x_bins_signed, mean_r, '-', 'Color', type_colors(type_idx,:), 'LineWidth', 2.5); hold on;
    h_leg = [h_leg, h];
    patch([x_bins_signed, fliplr(x_bins_signed)], [mean_r+sem_r, fliplr(mean_r-sem_r)], ...
          type_colors(type_idx,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
end
xline(0, 'k--', 'LineWidth', 1);
xlabel('Signed Distance (cm)', 'FontSize', 15);
ylabel('Proportion', 'FontSize', 15);
title('Center Signed Distance (deseqall-based)', 'FontSize', 15, 'FontWeight', 'bold');
xlim([-150 150]);
yl = ylim; ylim([0 yl(2)]);
legend(h_leg, type_labels, 'Location', 'northeast', 'FontSize', 10);
box off; set(gca, 'TickDir', 'out', 'FontSize', 12);

% Decoded distance from rat (panel c, left)
subplot(2, 2, 1);
mean_dist_rew = nanmean(mean_dist_reward, 1);
sem_dist_rew = nanstd(mean_dist_reward, 0, 1) / sqrt(16);
mean_dist_cen = nanmean(mean_dist_center, 1);
sem_dist_cen = nanstd(mean_dist_center, 0, 1) / sqrt(16);

bar_data = [mean_dist_rew; mean_dist_cen];
bar_sem = [sem_dist_rew; sem_dist_cen];

hb = bar(1:2, bar_data, 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
hb(1).FaceColor = type_colors(1,:);
hb(2).FaceColor = type_colors(2,:);
hb(3).FaceColor = type_colors(3,:);

for type_idx = 1:3
    xpos = hb(type_idx).XEndPoints;
    errorbar(xpos, bar_data(:, type_idx), bar_sem(:, type_idx), 'k', 'linestyle', 'none', 'LineWidth', 1.5);
    for loc_idx = 1:2
        x_jit = xpos(loc_idx) + (rand(16,1)-0.5)*0.08;
        if loc_idx == 1
            scatter(x_jit, mean_dist_reward(:, type_idx), 8, [0 0 0], 'filled', 'MarkerFaceAlpha', 0.6);
        else
            scatter(x_jit, mean_dist_center(:, type_idx), 8, [0 0 0], 'filled', 'MarkerFaceAlpha', 0.6);
        end
    end
end

% Two-way ANOVA: Location (Reward/Center) x Replay Type (Cont/Frag/Stat)
y_an = [mean_dist_reward(:); mean_dist_center(:)];
loc_an = [ones(48,1); 2*ones(48,1)];
type_an = repmat(kron((1:3)', ones(16,1)), 2, 1);
valid_an = ~isnan(y_an);
[p_anova, tbl_anova] = anovan(y_an(valid_an), {loc_an(valid_an), type_an(valid_an)}, ...
    'model', 'interaction', 'varnames', {'Loc','Type'}, 'display', 'off');
F_loc_d  = tbl_anova{2,6}; df_loc_d  = tbl_anova{2,3};
F_type_d = tbl_anova{3,6}; df_type_d = tbl_anova{3,3};
F_int_d  = tbl_anova{4,6}; df_int_d  = tbl_anova{4,3};
df_err_d = tbl_anova{5,3};

xticks(1:2); xticklabels({'Reward', 'Center'}); xtickangle(0);
ylabel('Distance (cm)', 'FontSize', 15);
title({'Mean Distance — deseqall-based (2-way ANOVA)', ...
       sprintf('Loc: F(%d,%d)=%.2f, p=%.3g', df_loc_d, df_err_d, F_loc_d, p_anova(1)), ...
       sprintf('Type: F(%d,%d)=%.2f, p=%.3g', df_type_d, df_err_d, F_type_d, p_anova(2)), ...
       sprintf('LocxType: F(%d,%d)=%.2f, p=%.3g', df_int_d, df_err_d, F_int_d, p_anova(3))}, ...
       'FontSize', 11, 'FontWeight', 'bold');
legend(hb, type_labels, 'Location', 'northeast', 'FontSize', 10);
yl = ylim; ylim([0 yl(2)]);
box off; set(gca, 'TickDir', 'out', 'FontSize', 12);

% Occurrence rate by type (panel b; SWR count / time)
subplot(2, 2, 4);

bar_data = [mean_rate_rew; mean_rate_cen];
bar_sem = [sem_rate_rew; sem_rate_cen];

hb = bar(1:2, bar_data, 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
hb(1).FaceColor = type_colors(1,:);
hb(2).FaceColor = type_colors(2,:);
hb(3).FaceColor = type_colors(3,:);

for type_idx = 1:3
    xpos = hb(type_idx).XEndPoints;
    errorbar(xpos, bar_data(:, type_idx), bar_sem(:, type_idx), 'k', 'linestyle', 'none', 'LineWidth', 1.5);
    for loc_idx = 1:2
        x_jit = xpos(loc_idx) + (rand(16,1)-0.5)*0.08;
        if loc_idx == 1
            scatter(x_jit, rate_data_rew(:, type_idx), 8, [0 0 0], 'filled', 'MarkerFaceAlpha', 0.6);
        else
            scatter(x_jit, rate_data_cen(:, type_idx), 8, [0 0 0], 'filled', 'MarkerFaceAlpha', 0.6);
        end
    end
end

% Paired signrank tests per location (exact, right-tailed): S>C and C>F
[p_rew_SC, ~, st_rew_SC] = signrank(rate_data_rew(:,3), rate_data_rew(:,1), 'tail', 'right', 'method', 'exact');
[p_rew_CF, ~, st_rew_CF] = signrank(rate_data_rew(:,1), rate_data_rew(:,2), 'tail', 'right', 'method', 'exact');
[p_cen_SC, ~, st_cen_SC] = signrank(rate_data_cen(:,3), rate_data_cen(:,1), 'tail', 'right', 'method', 'exact');
[p_cen_CF, ~, st_cen_CF] = signrank(rate_data_cen(:,1), rate_data_cen(:,2), 'method', 'exact');
W_rew_SC = getfield_or(st_rew_SC, 'signedrank', NaN);
W_rew_CF = getfield_or(st_rew_CF, 'signedrank', NaN);
W_cen_SC = getfield_or(st_cen_SC, 'signedrank', NaN);
W_cen_CF = getfield_or(st_cen_CF, 'signedrank', NaN);

xticks(1:2); xticklabels({'Reward', 'Center'}); xtickangle(0);
ylabel('Rate (Hz)', 'FontSize', 15);
title({'Occurrence Rate', ...
       sprintf('Rew S>C: W=%g, p=%.3g | C>F: W=%g, p=%.3g', W_rew_SC, p_rew_SC, W_rew_CF, p_rew_CF), ...
       sprintf('Cen S>C: W=%g, p=%.3g | C vs F (2-sided): W=%g, p=%.3g', W_cen_SC, p_cen_SC, W_cen_CF, p_cen_CF)}, ...
       'FontSize', 11, 'FontWeight', 'bold');
legend(hb, type_labels, 'Location', 'northeast', 'FontSize', 10);
yl = ylim; ylim([0 yl(2)]);
box off; set(gca, 'TickDir', 'out', 'FontSize', 12);

% Overall title
sgtitle('Decoded Distance and Replay Analysis by Type — deseqall-based (Behaviors 1-3 Combined, history dependent)', 'FontSize', 16, 'FontWeight', 'bold');

% Save combined figure
save_figure(['ExtendedDataFig_10_c_distance' save_suffix]);
fprintf('\nSaved combined analysis figure\n');

%% ---- Source Data ED10b (occurrence_rate), ED10c --------------------------
% Per-session values (the plots show session means). Each distribution is cut to
% its plotted x-limits.
if ~history_dependent
    error('generate_ExtendedDataFig_10_c_distance:decoder', ...
        'Extended Data Fig. 10 is published on the history-dependent decoder.');
end
type_tags = lower(type_labels);   % continuous, fragmented, stationary

source_data_write('ED10b', array2table( ...
    [(1:16)', rate_data_rew, rate_data_cen], ...
    'VariableNames', [{'session'}, strcat('reward_', type_tags, '_rate_hz'), ...
                                   strcat('center_', type_tags, '_rate_hz')]), ...
    'occurrence_rate');

source_data_write('ED10c', array2table( ...
    [(1:16)', mean_dist_reward, mean_dist_center], ...
    'VariableNames', [{'session'}, strcat('reward_', type_tags, '_distance_cm'), ...
                                   strcat('center_', type_tags, '_distance_cm')]), ...
    'mean_distance');

% reward: distance along the maze, x-limits [0 220]; center: signed distance, full
% range. One row per session x distance bin.
keep_rew = x_bins_24 <= 220;
n_rew = sum(keep_rew);
V_rew = nan(16 * n_rew, n_types);
for type_idx = 1:n_types
    a = squeeze(ripples_dis_type(:, 1, type_idx, 3:26));   % 16 x 24
    a = a(:, keep_rew);
    V_rew(:, type_idx) = reshape(a', [], 1);               % session-major
end
source_data_write('ED10c', [ ...
    table(repelem((1:16)', n_rew, 1), repmat(x_bins_24(keep_rew)', 16, 1), ...
          'VariableNames', {'session','distance_cm'}), ...
    array2table(V_rew, 'VariableNames', strcat(type_tags, '_proportion'))], 'reward');

n_cen = numel(x_bins_signed);
V_cen = nan(16 * n_cen, n_types);
for type_idx = 1:n_types
    a = squeeze(ripples_dis_center_signed_type(:, type_idx, :));   % 16 x 30
    V_cen(:, type_idx) = reshape(a', [], 1);
end
source_data_write('ED10c', [ ...
    table(repelem((1:16)', n_cen, 1), repmat(x_bins_signed', 16, 1), ...
          'VariableNames', {'session','signed_distance_cm'}), ...
    array2table(V_cen, 'VariableNames', strcat(type_tags, '_proportion'))], 'center');

fprintf('\nAnalysis complete!\n');

function v = getfield_or(s, fname, default)
if isstruct(s) && isfield(s, fname)
    v = s.(fname);
else
    v = default;
end
end
