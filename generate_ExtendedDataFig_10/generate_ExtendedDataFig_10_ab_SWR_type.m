% generate_ExtendedDataFig_10_ab_SWR_type.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 10a,b: replay type of awake SWRs. Reads the per-event state
% probabilities from the Python classifier (Denovellis et al. 2021), labels each SWR
% with the 0.80 threshold rule (panel a) and by winner-take-all (panel b), and adds
% the labels to rippleall as columns 30-34 (see Step 4). Panels c and d load the
% labeled rippleall saved here.
%
% Inputs: replay-type CSV (paths.replay_types_csv_path, from
%   ExtendedDataFig_10_SWR_Classification.ipynb) and
%   figure4_future_prediction_data_final<suffix> (from
%   Figure4_future_prediction_data_final).
% Output: Reviewer2_point8<suffix>_replaytype.mat, the figure, and Source Data for
%   Extended Data Fig. 10a and 10b (the 10b occurrence rate is written by
%   generate_ExtendedDataFig_10_c_distance).
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------

clear all; close all;
paths = setup_paths();

%% Parameters
datadir = paths.processed_data_dir;
csv_file = paths.replay_types_csv_path;
time_tolerance = 0.002;  % 2 ms tolerance for time matching
history_dependent = 1;   % set to 0 for history-independent
classification_threshold = 0.80;  % Denovellis et al. 2021 method uses 0.80

if history_dependent
    save_suffix = '_history_dependent';
    disp('Using history-dependent decoding');
else
    save_suffix = '_history_independent';
    disp('Using history-INdependent decoding');
end

%% Step 1: Load Python classification CSV
disp('Loading replay classification CSV...');
csv_data = readtable(csv_file);
fprintf('  CSV contains %d events across %d sessions\n', height(csv_data), max(csv_data.session));

%% Step 2: Classify using Denovellis et al. 2021 method
disp('Classifying events using Denovellis et al. 2021 method...');
fprintf('  Classification threshold: %.2f\n', classification_threshold);

meanP = [csv_data.meanP_continuous, csv_data.meanP_fragmented, csv_data.meanP_stationary];
n_events = height(csv_data);

% Initialize replay_type: 0=unclassified, 1=continuous, 2=fragmented, 3=stationary
% 4=stationary-continuous-mixture, 5=fragmented-continuous-mixture
replay_type = zeros(n_events, 1);

% Denovellis et al. 2021 classification rules:
% 1. Individual states: probability > threshold
% 2. Stationary-Continuous-Mixture: Pr(stationary) + Pr(continuous) > threshold
% 3. Fragmented-Continuous-Mixture: Pr(fragmented) + Pr(continuous) > threshold
% 4. Unclassified: none of the above

for i = 1:n_events
    P_cont = meanP(i, 1);
    P_frag = meanP(i, 2);
    P_stat = meanP(i, 3);

    % Check individual states first (priority)
    if P_stat > classification_threshold
        replay_type(i) = 3;  % stationary
    elseif P_cont > classification_threshold
        replay_type(i) = 1;  % continuous
    elseif P_frag > classification_threshold
        replay_type(i) = 2;  % fragmented
    % Check mixture states
    elseif (P_stat + P_cont) > classification_threshold
        replay_type(i) = 4;  % stationary-continuous-mixture
    elseif (P_frag + P_cont) > classification_threshold
        replay_type(i) = 5;  % fragmented-continuous-mixture
    else
        replay_type(i) = 0;  % unclassified
    end
end

csv_data.replay_type = replay_type;

% Type labels
type_labels = {'continuous', 'fragmented', 'stationary', ...
               'stationary-continuous-mixture', 'fragmented-continuous-mixture'};

% Winner-take-all classification (no threshold)
[~, replay_type_wta] = max(meanP, [], 2);  % 1=continuous, 2=fragmented, 3=stationary
csv_data.replay_type_wta = replay_type_wta;
type_labels_wta = {'continuous', 'fragmented', 'stationary'};

%% Step 2b: Cutoff analysis parameters
cutoff_values = 0.5:0.05:0.8;
n_cutoffs = length(cutoff_values);

category_names = {'Continuous', 'Fragmented', 'Stationary', ...
                  'Stationary-Continuous mixture', 'Fragmented-Continuous mixture', 'Unclassified'};
category_colors = [
    0.1216, 0.4667, 0.7059;  % steel blue - continuous
    0.8902, 0.4667, 0.0627;  % burnt orange - fragmented
    0.2000, 0.6275, 0.6706;  % teal - stationary
    0.5804, 0.4039, 0.7412;  % medium purple - stationary-continuous mixture
    0.8392, 0.7137, 0.3529;  % sand/tan - fragmented-continuous mixture
    0.5490, 0.5490, 0.5490   % gray - unclassified
];

% The cutoff analysis itself is in subplot 6.

%% Step 3: Load figure4 data (contains rippleall)
disp('Loading figure4 pipeline data...');
load_file = fullfile(datadir, ['figure4_future_prediction_data_final' save_suffix]);
load(load_file, 'rippleall', 'pksetsall3');
rippleall=rippleall(rippleall(:,11)>0 & rippleall(:,12)>0 & rippleall(:,26)<4,:);

fprintf('  rippleall: %d events x %d columns\n', size(rippleall, 1), size(rippleall, 2));

%% Step 4: Match CSV events to rippleall by session + start time
disp('Matching CSV events to rippleall...');

% Expand rippleall to include new columns (30-34)
% Col 30: replay_type (Denovellis method)
% Col 31: meanP_continuous
% Col 32: meanP_fragmented
% Col 33: meanP_stationary
% Col 34: replay_type_wta (winner-take-all)
n_ripples = size(rippleall, 1);
if size(rippleall, 2) < 34
    rippleall(:, 30:34) = nan;
end

matched_count = 0;
unmatched_csv = 0;
multi_match = 0;

for i = 1:height(csv_data)
    sess = csv_data.session(i);
    start_t = csv_data.start_s(i);
    stop_t = csv_data.stop_s(i);

    % Find ripples in same session with matching start time
    idx = find(rippleall(:, 19) == sess & ...
               abs(rippleall(:, 1) - start_t) < time_tolerance & ...
               abs(rippleall(:, 2) - stop_t) < time_tolerance);

    if length(idx) == 1
        rippleall(idx, 30) = csv_data.replay_type(i);
        rippleall(idx, 31) = csv_data.meanP_continuous(i);
        rippleall(idx, 32) = csv_data.meanP_fragmented(i);
        rippleall(idx, 33) = csv_data.meanP_stationary(i);
        rippleall(idx, 34) = csv_data.replay_type_wta(i);
        matched_count = matched_count + 1;
    elseif length(idx) > 1
        % Multiple matches - assign to all (rare)
        rippleall(idx, 30) = csv_data.replay_type(i);
        rippleall(idx, 31) = csv_data.meanP_continuous(i);
        rippleall(idx, 32) = csv_data.meanP_fragmented(i);
        rippleall(idx, 33) = csv_data.meanP_stationary(i);
        rippleall(idx, 34) = csv_data.replay_type_wta(i);
        multi_match = multi_match + 1;
        matched_count = matched_count + length(idx);
    else
        unmatched_csv = unmatched_csv + 1;
    end
end

unmatched_ripple = sum(rippleall(:, 30) == 0);

fprintf('\n  Match results:\n');
fprintf('    Matched: %d ripples in rippleall\n', matched_count);
fprintf('    Multi-match CSV rows: %d\n', multi_match);
fprintf('    Unmatched CSV events: %d (ripples not in analysis pipeline, e.g. no valid visit)\n', unmatched_csv);
fprintf('    Unmatched rippleall: %d (ripples without classification)\n', unmatched_ripple);

%% Step 5: Behavior and location labels
% rippleall(:,26) = behavior type (1-6), rippleall(:,11) = location (1-4)
behavior_type = behavior_labels();
location_names = {'Reward','Center','Inbound','Outbound'};

%% Step 6: Classification figure
fprintf('\n  Creating classification comparison figure...\n');

% Compute Denovellis (threshold=0.80) proportions from matched rippleall
idx_matched = rippleall(:, 30) >= 0;  % only matched events
n_matched = sum(idx_matched);
props_08 = zeros(1, 6);
for t = 1:5
    props_08(t) = sum(rippleall(:, 30) == t) / n_matched;
end
props_08(6) = sum(rippleall(:, 30) == 0) / n_matched;  % unclassified among matched
% Remove zero categories for pie chart
valid_08 = props_08 > 0;

% WTA proportions (3 categories) from matched rippleall
props_wta = zeros(1, 3);
for t = 1:3
    props_wta(t) = sum(rippleall(:, 34) == t) / n_matched;
end

figure('Position', [100 100 1600 900], 'Color', 'w', 'Renderer', 'painters');
fig_handle = gcf;

% Subplot 1: Denovellis classification pie chart (6 categories)
subplot(2, 3, 1);
h_pie1 = pie(props_08(valid_08), category_names(valid_08));
valid_colors = category_colors(valid_08, :);
for k = 1:2:length(h_pie1)
    h_pie1(k).FaceColor = valid_colors(ceil(k/2), :);
end
title('Denovellis Method (threshold=0.80)', 'FontSize', 15);
set(gca, 'FontSize', 12, 'FontName', 'Arial');

% Subplot 2: Winner-take-all pie chart (3 categories)
subplot(2, 3, 2);
wta_colors = category_colors(1:3, :);  % Use first 3 colors
h_pie2 = pie(props_wta, type_labels_wta);
for k = 1:2:length(h_pie2)
    h_pie2(k).FaceColor = wta_colors(ceil(k/2), :);
end
title('Winner-Take-All (no threshold)', 'FontSize', 15);
set(gca, 'FontSize', 12, 'FontName', 'Arial');

fprintf('  Created classification comparison figure\n');

%% Step 6b: Per-session measures (subplots 4-6)
fprintf('\n  Completing classification comparison figure (session-based)...\n');

% Calculate session-based proportions
% Reward (b=1) and Center (b=2) by behavior type and WTA type
props_reward_sess = nan(16, 6, 3);  % 16 sessions x 6 behavior types x 3 WTA types
props_center_sess = nan(16, 6, 3);
props_location_sess = nan(16, 4, 3); % 16 sessions x 4 locations x 3 WTA types

for sess = 1:16
    idx_sess = rippleall(:, 19) == sess;

    for t = 1:3
        % Reward location (b=1)
        idx_reward_t = idx_sess & rippleall(:, 11) == 1 & rippleall(:, 34) == t;
        n_reward_t = sum(idx_reward_t);
        if n_reward_t > 0
            for v = 1:6
                n_reward_vt = sum(idx_reward_t & rippleall(:, 26) == v);
                props_reward_sess(sess, v, t) = n_reward_vt / n_reward_t;
            end
        end

        % Center location (b=2)
        idx_center_t = idx_sess & rippleall(:, 11) == 2 & rippleall(:, 34) == t;
        n_center_t = sum(idx_center_t);
        if n_center_t > 0
            for v = 1:6
                n_center_vt = sum(idx_center_t & rippleall(:, 26) == v);
                props_center_sess(sess, v, t) = n_center_vt / n_center_t;
            end
        end

        % All locations (b=1:4)
        for b = 1:4
            idx_loc_t = idx_sess & rippleall(:, 11) == b & rippleall(:, 34) == t;
            n_loc_sess = sum(idx_sess & rippleall(:, 11) == b & rippleall(:, 34) > 0);
            if n_loc_sess > 0
                props_location_sess(sess, b, t) = sum(idx_loc_t) / n_loc_sess;
            end
        end
    end
end

% Calculate mean and SEM across sessions
props_reward_mean = squeeze(nanmean(props_reward_sess, 1));  % 6 x 3
props_reward_sem = squeeze(nanstd(props_reward_sess, 0, 1) / sqrt(16));  % 6 x 3
props_center_mean = squeeze(nanmean(props_center_sess, 1));  % 6 x 3
props_center_sem = squeeze(nanstd(props_center_sess, 0, 1) / sqrt(16));  % 6 x 3
props_location_mean = squeeze(nanmean(props_location_sess, 1));  % 4 x 3
props_location_sem = squeeze(nanstd(props_location_sess, 0, 1) / sqrt(16));  % 4 x 3

% Back to the classification figure
figure(fig_handle);

wta_colors = category_colors(1:3, :);  % use first 3 category colors
markers = {'o', 's', '^'};

% Subplot 5: Ripple duration by replay type (session-based)
% Compute per-session mean duration for each WTA type
dur_sess = nan(16, 3);  % 16 sessions x 3 WTA types
for sess = 1:16
    for t = 1:3
        idx_st = rippleall(:, 19) == sess & rippleall(:, 34) == t;
        if sum(idx_st) > 0
            dur_sess(sess, t) = nanmean(rippleall(idx_st, 2) - rippleall(idx_st, 1));
        end
    end
end
dur_mean = nanmean(dur_sess, 1);
dur_sem = nanstd(dur_sess, 0, 1) / sqrt(16);

% Paired signrank tests (exact, right-tailed): C>S, C>F, S>F
[p_dur_CS, ~, st_dur_CS] = signrank(dur_sess(:,1), dur_sess(:,3), 'tail', 'right', 'method', 'exact');
[p_dur_CF, ~, st_dur_CF] = signrank(dur_sess(:,1), dur_sess(:,2), 'tail', 'right', 'method', 'exact');
[p_dur_SF, ~, st_dur_SF] = signrank(dur_sess(:,3), dur_sess(:,2), 'tail', 'right', 'method', 'exact');
W_dur_CS = getfield_or(st_dur_CS, 'signedrank', NaN);
W_dur_CF = getfield_or(st_dur_CF, 'signedrank', NaN);
W_dur_SF = getfield_or(st_dur_SF, 'signedrank', NaN);

subplot(2, 3, 5);
hold on;
b3 = bar(1:3, dur_mean, 0.6, 'FaceColor', 'flat', 'EdgeColor', 'none', 'FaceAlpha', 0.6);
for t = 1:3
    b3.CData(t,:) = wta_colors(t,:);
    % Plot individual session dots
    scatter(ones(16,1)*t + 0.4*(rand(16,1)-0.5), dur_sess(:,t), 12, ...
            [0 0 0], 'filled', 'MarkerFaceAlpha', 0.4, 'HandleVisibility', 'off');
end
errorbar(1:3, dur_mean, dur_sem, 'k.', 'LineWidth', 1.5, 'MarkerSize', 1, 'HandleVisibility', 'off');
ylabel('Duration (s)', 'FontSize', 15);
title({'Ripple Duration', ...
       sprintf('C>S: W=%g, p=%.3g', W_dur_CS, p_dur_CS), ...
       sprintf('C>F: W=%g, p=%.3g', W_dur_CF, p_dur_CF), ...
       sprintf('S>F: W=%g, p=%.3g', W_dur_SF, p_dur_SF)}, 'FontSize', 12);
xticks(1:3);
xticklabels({'Continuous', 'Fragmented', 'Stationary'});
set(gca, 'FontSize', 12, 'TickDir', 'out', 'FontName', 'Arial');
box off;

% Subplot 4: Ripple power by replay type (session-based)
% Compute per-session mean power for each WTA type
pow_sess = nan(16, 3);  % 16 sessions x 3 WTA types
for sess = 1:16
    for t = 1:3
        idx_st = rippleall(:, 19) == sess & rippleall(:, 34) == t;
        if sum(idx_st) > 0
            pow_sess(sess, t) = nanmean(rippleall(idx_st, 4));
        end
    end
end
pow_mean = nanmean(pow_sess, 1);
pow_sem = nanstd(pow_sess, 0, 1) / sqrt(16);

% Paired signrank tests (exact): C>S right-tailed, C>F right-tailed, S vs F two-sided
[p_pow_CS, ~, st_pow_CS] = signrank(pow_sess(:,1), pow_sess(:,3), 'tail', 'right', 'method', 'exact');
[p_pow_CF, ~, st_pow_CF] = signrank(pow_sess(:,1), pow_sess(:,2), 'tail', 'right', 'method', 'exact');
[p_pow_SF, ~, st_pow_SF] = signrank(pow_sess(:,3), pow_sess(:,2), 'method', 'exact');
W_pow_CS = getfield_or(st_pow_CS, 'signedrank', NaN);
W_pow_CF = getfield_or(st_pow_CF, 'signedrank', NaN);
W_pow_SF = getfield_or(st_pow_SF, 'signedrank', NaN);

subplot(2, 3, 4);
hold on;
b4 = bar(1:3, pow_mean, 0.6, 'FaceColor', 'flat', 'EdgeColor', 'none', 'FaceAlpha', 0.6);
for t = 1:3
    b4.CData(t,:) = wta_colors(t,:);
    % Plot individual session dots
    scatter(ones(16,1)*t + 0.4*(rand(16,1)-0.5), pow_sess(:,t), 12, ...
            [0 0 0], 'filled', 'MarkerFaceAlpha', 0.4, 'HandleVisibility', 'off');
end
errorbar(1:3, pow_mean, pow_sem, 'k.', 'LineWidth', 1.5, 'MarkerSize', 1, 'HandleVisibility', 'off');
ylabel('Ripple Power', 'FontSize', 15);
title({'Ripple Power', ...
       sprintf('C>S: W=%g, p=%.3g', W_pow_CS, p_pow_CS), ...
       sprintf('C>F: W=%g, p=%.3g', W_pow_CF, p_pow_CF), ...
       sprintf('S vs F (2-sided): W=%g, p=%.3g', W_pow_SF, p_pow_SF)}, 'FontSize', 12);
xticks(1:3);
xticklabels({'Continuous', 'Fragmented', 'Stationary'});
set(gca, 'FontSize', 12, 'TickDir', 'out', 'FontName', 'Arial');
box off;

% Subplot 6: Cutoff analysis (session-based mean +/- SEM with shading)
subplot(2, 3, 6);
hold on;

% Compute per-session proportions for each cutoff
props_cutoff_sess = nan(16, n_cutoffs, 6);  % 16 sessions x n_cutoffs x 6 categories

for sess = 1:16
    idx_sess = rippleall(:, 19) == sess & rippleall(:, 34) > 0;  % matched ripples (WTA always >0 for matched)
    sess_meanP = rippleall(idx_sess, 31:33);  % [cont, frag, stat]
    n_sess = sum(idx_sess);
    if n_sess == 0, continue; end

    for c = 1:n_cutoffs
        cutoff = cutoff_values(c);
        type_c = zeros(n_sess, 1);

        for ii = 1:n_sess
            P_cont = sess_meanP(ii, 1);
            P_frag = sess_meanP(ii, 2);
            P_stat = sess_meanP(ii, 3);

            if P_stat > cutoff
                type_c(ii) = 3;
            elseif P_cont > cutoff
                type_c(ii) = 1;
            elseif P_frag > cutoff
                type_c(ii) = 2;
            elseif (P_stat + P_cont) > cutoff
                type_c(ii) = 4;
            elseif (P_frag + P_cont) > cutoff
                type_c(ii) = 5;
            else
                type_c(ii) = 0;
            end
        end

        props_cutoff_sess(sess, c, 1) = sum(type_c == 1) / n_sess;
        props_cutoff_sess(sess, c, 2) = sum(type_c == 2) / n_sess;
        props_cutoff_sess(sess, c, 3) = sum(type_c == 3) / n_sess;
        props_cutoff_sess(sess, c, 4) = sum(type_c == 4) / n_sess;
        props_cutoff_sess(sess, c, 5) = sum(type_c == 5) / n_sess;
        props_cutoff_sess(sess, c, 6) = sum(type_c == 0) / n_sess;
    end
end

% Mean and SEM across sessions
props_cutoff_mean = squeeze(nanmean(props_cutoff_sess, 1));  % n_cutoffs x 6
props_cutoff_sem  = squeeze(nanstd(props_cutoff_sess, 0, 1) / sqrt(16));  % n_cutoffs x 6

% Plot each category with shaded SEM
for cat = 1:6
    m = props_cutoff_mean(:, cat);
    s = props_cutoff_sem(:, cat);
    x_fill = [cutoff_values, fliplr(cutoff_values)];
    y_fill = [(m + s)', fliplr((m - s)')];
    fill(x_fill, y_fill, category_colors(cat,:), ...
         'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(cutoff_values, m, '-', 'LineWidth', 2, ...
         'Color', category_colors(cat,:), 'DisplayName', category_names{cat});
end

% Mark 0.5 and 0.8 cutoffs
xline(0.5, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
xline(0.8, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');

xlabel('Probability Cutoff Threshold', 'FontSize', 15);
ylabel('Proportion of Events', 'FontSize', 15);
title('Classification vs. Cutoff (session mean\pmSEM)', 'FontSize', 15);
legend('Location', 'best', 'FontSize', 10);
grid off;
xlim([0.45 0.85]);
ylim([0 1]);
set(gca, 'FontSize', 12, 'TickDir', 'out', 'FontName', 'Arial');
box off;

% Save completed figure
figure(fig_handle);save_figure(['ExtendedDataFig_10_ab_replaytype' save_suffix]);

%% ---- Source Data ED10a, ED10b --------------------------------------------
% The pies pool SWRs across sessions; the files hold the per-session counts (each
% percentage is a column sum over the total). The 10b occurrence rate is written by
% generate_ExtendedDataFig_10_c_distance.
if ~history_dependent
    error('generate_ExtendedDataFig_10_ab_SWR_type:decoder', ...
        'Extended Data Fig. 10 is published on the history-dependent decoder.');
end
cat_tags = {'continuous','fragmented','stationary', ...
            'stationary_continuous_mixture','fragmented_continuous_mixture','unclassified'};
wta_tags = {'continuous','fragmented','stationary'};

counts_08 = zeros(16, 6);
counts_wta = zeros(16, 3);
for sess = 1:16
    idx_sess = rippleall(:, 19) == sess;
    for t = 1:5
        counts_08(sess, t) = sum(idx_sess & rippleall(:, 30) == t);
    end
    counts_08(sess, 6) = sum(idx_sess & rippleall(:, 30) == 0);
    for t = 1:3
        counts_wta(sess, t) = sum(idx_sess & rippleall(:, 34) == t);
    end
end
source_data_write('ED10a', array2table([(1:16)', counts_08, sum(counts_08, 2)], ...
    'VariableNames', [{'session'}, strcat(cat_tags, '_n_swr'), {'total_n_swr'}]), 'counts');

% Cutoff curve: one row per session x threshold.
n_cut = numel(cutoff_values);
cut_rows = nan(16 * n_cut, 6);
for cat = 1:6
    a = squeeze(props_cutoff_sess(:, :, cat));      % 16 x n_cut
    cut_rows(:, cat) = reshape(a', [], 1);          % session-major
end
source_data_write('ED10a', [ ...
    table(repelem((1:16)', n_cut, 1), repmat(cutoff_values(:), 16, 1), ...
          'VariableNames', {'session','cutoff_threshold'}), ...
    array2table(cut_rows, 'VariableNames', strcat(cat_tags, '_proportion'))], 'cutoff');

source_data_write('ED10b', array2table([(1:16)', counts_wta, sum(counts_wta, 2)], ...
    'VariableNames', [{'session'}, strcat(wta_tags, '_n_swr'), {'total_n_swr'}]), 'counts');

source_data_write('ED10b', array2table([(1:16)', pow_sess, dur_sess], ...
    'VariableNames', [{'session'}, strcat(wta_tags, '_ripple_power'), ...
                                   strcat(wta_tags, '_duration_s')]), 'power_duration');

%% Step 7: Save labeled rippleall
save_file = fullfile(datadir, ['Reviewer2_point8' save_suffix '_replaytype.mat']);
save(save_file, 'rippleall', 'pksetsall3', 'type_labels', 'csv_data', '-v7.3');
fprintf('\nSaved to: %s\n', save_file);

%% Step 8: Column reference
fprintf('\n=== rippleall column reference (new columns) ===\n');
fprintf('  Col 30: replay_type (Denovellis et al. 2021 classification, threshold=%.2f)\n', classification_threshold);
fprintf('    1 = continuous\n');
fprintf('    2 = fragmented\n');
fprintf('    3 = stationary\n');
fprintf('    4 = stationary-continuous-mixture\n');
fprintf('    5 = fragmented-continuous-mixture\n');
fprintf('    0 = unclassified\n');
fprintf('  Col 31: meanP_continuous\n');
fprintf('  Col 32: meanP_fragmented\n');
fprintf('  Col 33: meanP_stationary\n');
fprintf('  Col 34: replay_type_wta (Winner-take-all classification, no threshold)\n');
fprintf('    1 = continuous\n');
fprintf('    2 = fragmented\n');
fprintf('    3 = stationary\n');
fprintf('\nDone.\n');

function v = getfield_or(s, fname, default)
if isstruct(s) && isfield(s, fname)
    v = s.(fname);
else
    v = default;
end
end
