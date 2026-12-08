% generate_Figure4_cd_ripple.m
% -----------------------------------------------------------------------------
% Figure 4c, d: CA1 sharp-wave ripples (SWR): counts by maze zone (4c) and decoded
% distance during SWR vs theta at reward and center (4d), 16 sessions. Distance
% histograms count each decoding event once; center distance is signed relative to
% the arm the rat came from. Subplots 9 and 10 are used for Extended Data Fig. 9;
% the other subplots not in 4c, d are controls.
%
% Inputs (per session): ThetaCycle_Decode_Info_dHPC2 and
%   Figure_3_2026_review_data_hd_<hd>_v2 (from theta_sequence_ripple_analysis),
%   new_reward_center_in_out, Position_Data_Maze, Ripple_Events_PAPER5,
%   SessionSummary_behavior_states_efficient, SessionSet16.
% Output: cache ripple_analysis_review_v2<suffix> (built on first run), one figure,
%   and Source Data for Figure 4c and 4d.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------

clear all;close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
datadir=paths.processed_data_dir;cd(datadir);
history_dependent = 1;
error_tolerant = 0.1;  % matching error tolerance for match() function (seconds)
timewin = 0.01;
posdt = 0.0335;        % Position sampling interval (seconds)

if history_dependent
    decode_file = 'ThetaCycle_Decode_Info_dHPC2';
    save_suffix = '_history_dependent';
    disp('Using history-dependent decoding (original)');
else
    decode_file = 'ThetaCycle_Decode_Info_dHPC2_noPositionTransition';
    save_suffix = '_history_independent';
    disp('Using history-INdependent decoding: noPositionTransition');
end

if ~exist(fullfile(datadir,['ripple_analysis_review_v2', save_suffix, '.mat']),'file')  % recompute only if the cached dataset is missing
load(fullfile(datadir, 'SessionSummary_behavior_states_efficient.mat'), 'Position_Video_Set');

% Pre-allocations
ripples_dis           = nan(16, 2, 47);   % [n_d, m_straight, m_maze, h_straight(20), h_maze(24)]
ripple_counts_b       = nan(16, 4);
ripple_props_b        = nan(16, 4);
ripple_counts_b2      = nan(16, 2, 6);
ripple_props_b2       = nan(16, 2, 6);
ripples_dis_b2        = nan(16, 2, 6, 47);
ripples_dis_center    = nan(16, 30);      % signed maze distance, per event
ripples_dis_center_b2 = nan(16, 6, 30);
ripple_rate_b         = nan(16, 4);
ripple_rate_b2        = nan(16, 4, 6);

for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load(decode_file, 'deseqall', 'linear_pos', 'pksets');
    load('new_reward_center_in_out', 'pos_behave_marker');
    linear_pos(:,8)=deseqall(:,8); % per-event straight distance
    linear_pos(:,9)=sum(linear_pos(:,[2,4]),2); % maze distance per event (via-center sum)
    indp=linear_pos(:,5)==linear_pos(:,6) | linear_pos(:,5)==0 | linear_pos(:,6)==0; % same arm or center
    linear_pos(indp,9)=linear_pos(indp,8); % collapse to straight when same/center

    load('Position_Data_Maze.mat');
    pksets(:,7)=round(pksets(:,7));
    load('Ripple_Events_PAPER5.mat','ripples');

    ind=ripples(:,10)<10 & ripples(:,2)-ripples(:,1)>0.035 & ripples(:,6)==1;
    ripples=ripples(ind,:);

    ruler=Position_Data(:,1);template=ripples(:,3);[outputindex,error]=match(template,ruler,0);
    valid_ind = abs(error) < error_tolerant;
    ripples(:,11:12) = NaN;
    ripples(valid_ind,11:12) = pos_behave_marker(outputindex(valid_ind),3:4);
    ripples = ripples(ripples(:,12) > 0 & ripples(:,11)>0, :); % remove invalid b/i

    % Sub-behavior assignment (Col 27)
    behavior_position = Position_Video_Set{in};
    ruler_beh = behavior_position(:,1);
    [idx_beh, error] = match(ripples(:,3), ruler_beh, 0);
    valid_ind = abs(error) < error_tolerant;
    ripples(:,27) = NaN;
    ripples(valid_ind, 27) = behavior_position(idx_beh(valid_ind), 4);
    ripples = ripples(ripples(:,27) <7,:);

    % Per-sample behavior type for rate calculation
    ruler_pos = behavior_position(:,1); template_pos = Position_Data(:,1);
    [idx_pos, error_pos] = match(template_pos, ruler_pos, 0);
    valid_pos = abs(error_pos) < error_tolerant;
    positiondata_behavior = NaN(size(Position_Data, 1), 1);
    positiondata_behavior(valid_pos) = behavior_position(idx_pos(valid_pos), 4);

    % --- Ripple occurrence rates per visit ---
    nvisits = size(pksets, 1);
    visit_rate_b = nan(nvisits, 4);
    for i = 1:nvisits
        for b = 1:4
            indb_pos = pos_behave_marker(:,3) == b & pos_behave_marker(:,4) == i;
            time_slow = sum(indb_pos & Position_Data(:,5) < 10) * posdt;
            rip_count = sum(ripples(:,11) == b & ripples(:,12) == i);
            if time_slow > 0
                visit_rate_b(i, b) = rip_count / time_slow;
            end
        end
    end
    ripple_rate_b(in, :) = nanmean(visit_rate_b, 1);

    visit_rate_b2 = nan(nvisits, 4, 6);
    for i = 1:nvisits
        for b = 1:4
            indb_pos = pos_behave_marker(:,3) == b & pos_behave_marker(:,4) == i;
            for v = 1:6
                time_bv = sum(indb_pos & positiondata_behavior == v) * posdt;
                rip_count = sum(ripples(:,11) == b & ripples(:,12) == i & ripples(:,27) == v);
                if time_bv > 0
                    visit_rate_b2(i, b, v) = rip_count / time_bv;
                end
            end
        end
    end
    ripple_rate_b2(in, :, :) = squeeze(nanmean(visit_rate_b2, 1));

    % --- Coming-from arm per ripple (mirror thetacycle2(:,80)) ---
    coming_from_arm_ripple = nan(size(ripples,1), 1);
    for i=1:size(pksets,1)-1
        if pksets(i,1)==pksets(i+1,1)
            ind_cf = ripples(:,3) >= pksets(i,4) & ripples(:,3) <= pksets(i+1,4) & ripples(:,11)==2;
            coming_from_arm_ripple(ind_cf) = pksets(i,2);
        end
    end

    % --- Tag each deseqall with its parent ripple index (0 if not in any ripple) ---
    deseqall(:,46) = 0;
    for i=1:size(ripples,1)
        ind = deseqall(:,1) >= ripples(i,1)-timewin & deseqall(:,1) <= ripples(i,2)+timewin;
        deseqall(ind, 46) = i;
    end

    % --- Ripple count / proportion summaries ---
    total_ripples = size(ripples, 1);
    counts = histcounts(ripples(:,11), 0.5:1:4.5);
    ripple_counts_b(in, :) = counts;
    if total_ripples > 0
        ripple_props_b(in, :) = counts / total_ripples;
    else
        ripple_props_b(in, :) = 0;
    end
    for b_idx = 1:2
        for v_idx = 1:6
            count = sum(ripples(:,11) == b_idx & ripples(:,27) == v_idx);
            ripple_counts_b2(in, b_idx, v_idx) = count;
            if total_ripples > 0
                ripple_props_b2(in, b_idx, v_idx) = count / total_ripples;
            else
                ripple_props_b2(in, b_idx, v_idx) = 0;
            end
        end
    end

    % --- Distance distributions (one count per decoding event) ---
    for b=1:2
        rip_idx_set = find(ripples(:,11) == b);
        lia_d = ismember(deseqall(:,46), rip_idx_set) & deseqall(:,46) > 0;
        n_d = sum(lia_d);
        if n_d > 0
            h_straight = histcounts(deseqall(lia_d, 8),   0:10:200) / n_d;
            h_maze     = histcounts(linear_pos(lia_d, 9), 0:10:240) / n_d;
            m_straight = nanmean(deseqall(lia_d, 8));
            m_maze     = nanmean(linear_pos(lia_d, 9));
            ripples_dis(in, b, :) = [n_d, m_straight, m_maze, h_straight, h_maze];
        else
            ripples_dis(in, b, :) = [0, nan, nan, zeros(1,20), zeros(1,24)];
        end
    end

    for b=1:2
        for v=1:6
            rip_idx_set = find(ripples(:,11)==b & ripples(:,27)==v);
            lia_d = ismember(deseqall(:,46), rip_idx_set) & deseqall(:,46) > 0;
            n_d = sum(lia_d);
            if n_d > 0
                h_straight = histcounts(deseqall(lia_d, 8),   0:10:200) / n_d;
                h_maze     = histcounts(linear_pos(lia_d, 9), 0:10:240) / n_d;
                m_straight = nanmean(deseqall(lia_d, 8));
                m_maze     = nanmean(linear_pos(lia_d, 9));
                ripples_dis_b2(in, b, v, :) = [n_d, m_straight, m_maze, h_straight, h_maze];
            else
                ripples_dis_b2(in, b, v, :) = [0, nan, nan, zeros(1,20), zeros(1,24)];
            end
        end
    end

    % --- Center signed distance ---
    rip_idx_center = find(ripples(:,11) == 2);
    if ~isempty(rip_idx_center)
        lia_d = ismember(deseqall(:,46), rip_idx_center) & deseqall(:,46) > 0;
        if sum(lia_d) > 0
            d_val_d        = linear_pos(lia_d, 9);
            decoded_arm_d  = linear_pos(lia_d, 6);  % 0 = center, 1-8 = arms
            ripple_idx_d   = deseqall(lia_d, 46);
            cfa_d          = coming_from_arm_ripple(ripple_idx_d);
            sub_behav_d    = ripples(ripple_idx_d, 27);

            is_from = (decoded_arm_d == cfa_d) & (cfa_d > 0);
            d_signed = d_val_d;
            d_signed(is_from) = -d_signed(is_from);

            valid_cfa = cfa_d > 0;
            d_signed_valid = d_signed(valid_cfa);
            if ~isempty(d_signed_valid)
                h_center = histcounts(d_signed_valid, -150:10:150);
                if sum(h_center) > 0
                    ripples_dis_center(in, :) = h_center / sum(h_center);
                end
            end

            for v=1:6
                mask = (sub_behav_d == v) & valid_cfa;
                if sum(mask) > 0
                    h_cv = histcounts(d_signed(mask), -150:10:150);
                    if sum(h_cv) > 0
                        ripples_dis_center_b2(in, v, :) = h_cv / sum(h_cv);
                    end
                end
            end
        end
    end

    disp(['Session completed: ', num2str(in)]);
end
cd(datadir);save(['ripple_analysis_review_v2', save_suffix],'ripples_dis','ripple_counts_b','ripple_props_b','ripple_counts_b2','ripple_props_b2','ripples_dis_b2','ripples_dis_center','ripples_dis_center_b2','ripple_rate_b','ripple_rate_b2','-v7.3')
else
cd(datadir);load(['ripple_analysis_review_v2', save_suffix],'ripples_dis','ripple_counts_b','ripple_props_b','ripple_counts_b2','ripple_props_b2','ripples_dis_b2','ripples_dis_center','ripples_dis_center_b2','ripple_rate_b','ripple_rate_b2');
end

% Theta comparison data
cd(datadir);load(['Figure_3_2026_review_data_hd_',num2str(history_dependent),'_v2'],'thetacycle_distance_deseq','thetacycle_distance_center_deseq');
thetacycle_distance = thetacycle_distance_deseq;            %#ok<NASGU> kept names for plotting parity
thetacycle_distance_center = thetacycle_distance_center_deseq;
% --- Combined Figure: Ripple Counts + Ripple vs Theta Distance (2x4) ---
figure;
set(gcf, 'Name', 'Ripple Analysis (deseqall-based) & Theta Comparison');
set(gcf, 'Position', [50 50 2000 1200]);
set(gcf, 'Color', 'w');

% Shared setup
b_names = {'Reward', 'Center', 'Inbound', 'Outbound'};
sub_names = behavior_labels();
colors_dist = [0 0.4470 0.7410; 0.8500 0.3250 0.0980]; % Blue/Red
plotcolors = [
    1.00 0.00 0.00;   % 1 immobility - red
    0.71 0.06 1.00;   % 2 rear - purple
    0.84 0.61 1.00;   % 3 micromov - light purple
    0.69 0.74 1.00;   % 4 head scan - light blue
    0.68 1.00 0.96;   % 5 turn - cyan
    0.17 0.30 1.00    % 6 run - blue
];
x_bins = 5:10:195;
x_bins_signed = -145:10:145;
x_bins_abs = 5:10:145; % 15 bins for abs of signed distance
% In thetacycle_distance_deseq (size-51): [n, h_straight(25 bins 0-250), h_maze(25 bins 0-250)]
% Pick first 20 maze bins (0-200) to align with the 20-bin ripple straight axis.
theta_event_idx = 27:46;     % deseqall-based maze histogram (h_maze), first 20 bins
theta_straight_idx = 2:21;   % deseqall-based straight histogram (h_straight), first 20 bins
rip_v_sel = [1, 3]; % Ripple sub-behaviors: Immobile, Mini
theta_v_sel = [1, 3]; % Theta sub-behaviors: Immobile, Mini
leg_labels = {['R:' sub_names{1}], ['R:' sub_names{3}], ['T:' sub_names{1}], ['T:' sub_names{3}]};

% --- Row 1: Ripple occurrence stats ---

% 1. Ripple Occurrence Stats
mean_counts = mean(ripple_counts_b, 1);
sem_counts = std(ripple_counts_b, 0, 1) / sqrt(16);
mean_props = mean(ripple_props_b, 1);
sem_props = std(ripple_props_b, 0, 1) / sqrt(16);
mean_counts_b2 = squeeze(mean(ripple_counts_b2, 1));
sem_counts_b2 = squeeze(std(ripple_counts_b2, 0, 1)) / sqrt(16);
mean_props_b2 = squeeze(mean(ripple_props_b2, 1));
sem_props_b2 = squeeze(std(ripple_props_b2, 0, 1)) / sqrt(16);

% (1,1) Counts by main behavior
subplot(3, 4,1);
bar(1:4, mean_counts, 'FaceColor', [0.7 0.7 0.7]); hold on;
errorbar(1:4, mean_counts, sem_counts, 'k', 'linestyle', 'none', 'LineWidth', 2);
for i = 1:4
    x_jit = i + (rand(16,1)-0.5)*0.2;
    scatter(x_jit, ripple_counts_b(:,i), 10, 'k', 'filled', 'MarkerFaceAlpha', 0.5);
end
xticks(1:4); xticklabels(b_names); xtickangle(45);
ylabel('Count (N)'); title('Mean Count (Session)');
yl = ylim; ylim([0 yl(2)]);
box off; set(gca,'TickDir','out');

% (1,2) Proportions by main behavior (pie chart) - total counts across all 16 sessions
subplot(3, 4, 2);
pie_colors = [0 0.4470 0.7410; 0.8500 0.3250 0.0980; 0.4660 0.6740 0.1880; 0.6350 0.0780 0.1840];
total_counts = sum(ripple_counts_b, 1); % sum across all 16 sessions
p = pie(total_counts);
for vi = 1:4
    p(2*vi-1).FaceColor = pie_colors(vi, :);
    p(2*vi).FontSize = 10;
end
title(sprintf('Proportion (N=%d)', sum(total_counts)));
legend(b_names, 'Location', 'southoutside', 'FontSize', 8, 'NumColumns', 2);

% (1,3) Reward & Center Counts (grouped bars)
subplot(3, 4,3);
grouped_counts = [mean_counts_b2(1,:); mean_counts_b2(2,:)]';
hb = bar(1:6, grouped_counts, 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
hb(1).FaceColor = colors_dist(1,:); hb(2).FaceColor = colors_dist(2,:);
for b=1:2
    xpos = hb(b).XEndPoints;
    errorbar(xpos, mean_counts_b2(b,:), sem_counts_b2(b,:), 'k', 'linestyle', 'none', 'LineWidth', 1.5);
    for v=1:6
        x_jit = xpos(v) + (rand(16,1)-0.5)*0.15;
        scatter(x_jit, ripple_counts_b2(:,b,v), 10, 'k', 'filled', 'MarkerFaceAlpha', 0.7);
    end
end
xticks(1:6); xticklabels(sub_names); xtickangle(45);
ylabel('Count'); title('Counts by Sub-Behavior');
legend(hb, {'Reward', 'Center'}, 'Location', 'northeast', 'FontSize', 8);
yl = ylim; ylim([0 yl(2)]);
box off; set(gca,'TickDir','out');

% (1,4) Reward & Center Proportions (grouped bars)
subplot(3, 4,4);
grouped_props = [mean_props_b2(1,:); mean_props_b2(2,:)]';
hb = bar(1:6, grouped_props, 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
hb(1).FaceColor = colors_dist(1,:); hb(2).FaceColor = colors_dist(2,:);
for b=1:2
    xpos = hb(b).XEndPoints;
    errorbar(xpos, mean_props_b2(b,:), sem_props_b2(b,:), 'k', 'linestyle', 'none', 'LineWidth', 1.5);
    for v=1:6
        x_jit = xpos(v) + (rand(16,1)-0.5)*0.15;
        scatter(x_jit, ripple_props_b2(:,b,v), 10, 'k', 'filled', 'MarkerFaceAlpha', 0.7);
    end
end
xticks(1:6); xticklabels(sub_names); xtickangle(45);
ylabel('Proportion'); title('Proportions by Sub-Behavior');
legend(hb, {'Reward', 'Center'}, 'Location', 'northeast', 'FontSize', 8);
yl = ylim; ylim([0 yl(2)]);
box off; set(gca,'TickDir','out');

% --- Row 2: ripple vs theta distance distributions ---

% (2,1) Reward: maze distance, bins 0:10:240
subplot(3, 4,5);
x_bins_24 = 5:10:235; % bin centers for edges [0:10:240], 24 bins
h_leg = [];
for vi = 1:length(rip_v_sel)
    v = rip_v_sel(vi);
    rip_data_24 = squeeze(ripples_dis_b2(:, 1, v, 24:47)); % 16x24
    mean_r = nanmean(rip_data_24, 1);
    sem_r = nanstd(rip_data_24, 0, 1) ./ sqrt(sum(~isnan(rip_data_24), 1));
    h = plot(x_bins_24, mean_r, '-', 'Color', plotcolors(v,:), 'LineWidth', 2); hold on;
    h_leg = [h_leg, h];
    patch([x_bins_24, fliplr(x_bins_24)], [mean_r+sem_r, fliplr(mean_r-sem_r)], plotcolors(v,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
for ti = 1:length(theta_v_sel)
    tv = theta_v_sel(ti);
    theta_data_20 = squeeze(thetacycle_distance(:, 1, tv, theta_event_idx)); % 16x20
    theta_data_24 = [theta_data_20, zeros(16, 4)]; % extend to 24 bins (0-240)
    mean_t = nanmean(theta_data_24, 1);
    sem_t = nanstd(theta_data_24, 0, 1) ./ sqrt(sum(~isnan(theta_data_24), 1));
    h = plot(x_bins_24, mean_t, '--', 'Color', plotcolors(tv,:), 'LineWidth', 3); h_leg = [h_leg, h];
    patch([x_bins_24, fliplr(x_bins_24)], [mean_t+sem_t, fliplr(mean_t-sem_t)], plotcolors(tv,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
end
xlim([0 220]);
yl = ylim; ylim([0 yl(2)]);
xlabel('Distance (cm)'); ylabel('Prop');
title('Reward: Decoded Distance (deseqall-based)');
legend(h_leg, leg_labels, 'Location', 'northeast', 'FontSize', 7);
box off; set(gca,'TickDir','out');

% (2,2) Center: per-event signed distance
subplot(3, 4,6);
h_leg = [];
for vi = 1:length(rip_v_sel)
    v = rip_v_sel(vi);
    rip_data = squeeze(ripples_dis_center_b2(:, v, :));
    mean_r = nanmean(rip_data, 1);
    sem_r = nanstd(rip_data, 0, 1) ./ sqrt(sum(~isnan(rip_data), 1));
    h = plot(x_bins_signed, mean_r, '-', 'Color', plotcolors(v,:), 'LineWidth', 2); hold on;
    h_leg = [h_leg, h];
    patch([x_bins_signed, fliplr(x_bins_signed)], [mean_r+sem_r, fliplr(mean_r-sem_r)], plotcolors(v,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
for ti = 1:length(theta_v_sel)
    tv = theta_v_sel(ti);
    theta_data_c = squeeze(thetacycle_distance_center(:, tv, :));
    mean_tc = nanmean(theta_data_c, 1);
    sem_tc = nanstd(theta_data_c, 0, 1) ./ sqrt(sum(~isnan(theta_data_c), 1));
    h = plot(x_bins_signed, mean_tc, '--', 'Color', plotcolors(tv,:), 'LineWidth', 3); h_leg = [h_leg, h];
    patch([x_bins_signed, fliplr(x_bins_signed)], [mean_tc+sem_tc, fliplr(mean_tc-sem_tc)], plotcolors(tv,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
end
xline(0, 'k--', 'LineWidth', 1);
xlabel('Signed Distance (cm)'); ylabel('Prop');
title('Center: Signed Distance (deseqall-based)');
xlim([-150 150]);
yl = ylim; ylim([0 yl(2)]);
box off; set(gca,'TickDir','out');

% (2,3) Combined: Mean per-event distance for Reward and Center
subplot(3, 4,7);
n_rip = length(rip_v_sel);
n_theta = length(theta_v_sel);
n_bars = n_rip + n_theta;
bar_colors = [plotcolors(rip_v_sel,:); plotcolors(theta_v_sel,:)];

% --- Reward group ---
rip_mean_reward = nan(16, n_rip);
for vi = 1:n_rip
    v = rip_v_sel(vi);
    rip_mean_reward(:, vi) = ripples_dis_b2(:, 1, v, 3); % m_maze
end
theta_mean_reward = nan(16, n_theta);
for ti = 1:n_theta
    tv = theta_v_sel(ti);
    theta_hist_rew = squeeze(thetacycle_distance(:, 1, tv, theta_event_idx));
    theta_mean_reward(:, ti) = nansum(theta_hist_rew .* x_bins, 2) ./ nansum(theta_hist_rew, 2);
end
all_mean_reward = [rip_mean_reward, theta_mean_reward];
bar_data_rew = nanmean(all_mean_reward, 1);
bar_sem_rew = nanstd(all_mean_reward, 0, 1) ./ sqrt(sum(~isnan(all_mean_reward), 1));

% --- Center group ---
rip_mean_center = nan(16, n_rip);
for vi = 1:n_rip
    v = rip_v_sel(vi);
    rip_mean_center(:, vi) = ripples_dis_b2(:, 2, v, 3); % m_maze
end
theta_mean_center = nan(16, n_theta);
for ti = 1:n_theta
    tv = theta_v_sel(ti);
    theta_hist_cen = squeeze(thetacycle_distance(:, 2, tv, theta_event_idx));
    theta_mean_center(:, ti) = nansum(theta_hist_cen .* x_bins, 2) ./ nansum(theta_hist_cen, 2);
end
all_mean_center = [rip_mean_center, theta_mean_center];
bar_data_cen = nanmean(all_mean_center, 1);
bar_sem_cen = nanstd(all_mean_center, 0, 1) ./ sqrt(sum(~isnan(all_mean_center), 1));

% Plot bars: reward at 1:n_bars, center at n_bars+2:2*n_bars+1 (gap in between)
bar_spacing = 1.6;
x_rew = (1:n_bars) * bar_spacing;
x_cen = x_rew(end) + bar_spacing*1.5 + (0:n_bars-1)*bar_spacing;
bar_colors_light = 1 - 0.6*(1 - bar_colors);
hold on;
for k = 1:n_bars
    bar(x_rew(k), bar_data_rew(k), 0.8, 'FaceColor', bar_colors_light(k,:), 'EdgeColor', 'none');
    bar(x_cen(k), bar_data_cen(k), 0.8, 'FaceColor', bar_colors_light(k,:), 'EdgeColor', 'none');
end
errorbar(x_rew, bar_data_rew, bar_sem_rew, 'k', 'linestyle', 'none', 'LineWidth', 1.5);
errorbar(x_cen, bar_data_cen, bar_sem_cen, 'k', 'linestyle', 'none', 'LineWidth', 1.5);
dot_color = [0.3 0.3 0.3];
for k = 1:n_bars
    x_jit = x_rew(k) + (rand(16,1)-0.5)*0.2;
    scatter(x_jit, all_mean_reward(:,k), 10, dot_color, 'filled');
    x_jit = x_cen(k) + (rand(16,1)-0.5)*0.2;
    scatter(x_jit, all_mean_center(:,k), 10, dot_color, 'filled');
end
xticks([x_rew, x_cen]); xticklabels([leg_labels, leg_labels]); xtickangle(45);
ylabel('Distance (cm)');
xlim([x_rew(1)-bar_spacing, x_cen(end)+bar_spacing]);
yl = ylim;
text(mean(x_rew), yl(2)*1.02, 'Reward', 'HorizontalAlignment', 'center', 'FontSize', 10, 'FontWeight', 'bold');
text(mean(x_cen), yl(2)*1.02, 'Center', 'HorizontalAlignment', 'center', 'FontSize', 10, 'FontWeight', 'bold');
box off; set(gca,'TickDir','out');
% Paired signrank: each ripple v vs each theta v
p_reward = nan(1,n_rip); p_center = nan(1,n_rip);
for vi = 1:n_rip
    ti = n_rip + vi;
    valid = ~isnan(all_mean_reward(:,vi)) & ~isnan(all_mean_reward(:,ti));
    p_reward(vi) = signrank(all_mean_reward(valid,vi), all_mean_reward(valid,ti));
    valid = ~isnan(all_mean_center(:,vi)) & ~isnan(all_mean_center(:,ti));
    p_center(vi) = signrank(all_mean_center(valid,vi), all_mean_center(valid,ti));
end
title(sprintf('Mean Decoded Distance (deseqall)\nRew p=%.3f,%.3f | Cen p=%.3f,%.3f (R vs T)', p_reward, p_center));

% --- Row 3: ripple occurrence rates ---

subplot(3, 4, 9);
mean_rate_b = nanmean(ripple_rate_b, 1);
sem_rate_b = nanstd(ripple_rate_b, 0, 1) / sqrt(16);
bar(1:4, mean_rate_b, 'FaceColor', [0.7 0.7 0.7]); hold on;
errorbar(1:4, mean_rate_b, sem_rate_b, 'k', 'linestyle', 'none', 'LineWidth', 2);
for i = 1:4
    x_jit = i + (rand(16,1)-0.5)*0.2;
    scatter(x_jit, ripple_rate_b(:,i), 10, [0.3 0.3 0.3], 'filled', 'MarkerFaceAlpha', 0.5);
end
xticks(1:4); xticklabels(b_names); xtickangle(45);
ylabel('Rate (Hz)'); title('Occurrence Rate (vel<10)');
yl = ylim; ylim([0 yl(2)]);
box off; set(gca,'TickDir','out');

subplot(3, 4, 10);
mean_rate_b2_rc = squeeze(nanmean(ripple_rate_b2(:, 1:2, :), 1));
sem_rate_b2_rc = squeeze(nanstd(ripple_rate_b2(:, 1:2, :), 0, 1)) / sqrt(16);
grouped_rate_rc = [mean_rate_b2_rc(1,:); mean_rate_b2_rc(2,:)]';
hb = bar(1:6, grouped_rate_rc, 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
hb(1).FaceColor = colors_dist(1,:); hb(2).FaceColor = colors_dist(2,:);
for b = 1:2
    xpos = hb(b).XEndPoints;
    errorbar(xpos, mean_rate_b2_rc(b,:), sem_rate_b2_rc(b,:), 'k', 'linestyle', 'none', 'LineWidth', 1.5);
    for v = 1:6
        x_jit = xpos(v) + (rand(16,1)-0.5)*0.15;
        scatter(x_jit, ripple_rate_b2(:, b, v), 10, [0.3 0.3 0.3], 'filled', 'MarkerFaceAlpha', 0.5);
    end
end
xticks(1:6); xticklabels(sub_names); xtickangle(45);
ylabel('Rate (Hz)'); title('Rate by Sub-Behavior (Rew & Cen)');
legend(hb, {'Reward', 'Center'}, 'Location', 'northeast', 'FontSize', 8);
yl = ylim; ylim([0 yl(2)]);
box off; set(gca,'TickDir','out');

% Overall formatting
if history_dependent
    sgtitle('history dependent: Ripple Analysis (deseqall-based) & Theta Comparison');
else
    sgtitle('history independent: Ripple Analysis (deseqall-based) & Theta Comparison');
end
set(findall(gcf, 'Type', 'Line'),'LineWidth',2,'MarkerSize', 6);
set(findobj(gcf,'type','axes'),'FontSize',12);
save_figure(['Figure4_cd_ripple_analysis' save_suffix]);

%% Source Data: Figure 4c (pie) and Figure 4d (distance distributions)
assert(history_dependent == 1, ...
    'Figure 4c/4d are published from history-dependent decoding; got %d.', history_dependent);

% 4c: per-session SWR counts by zone (the pie shows their sums).
source_data_write('4c', array2table([(1:16)', ripple_counts_b], ...
    'VariableNames', [{'session'}, lower(b_names)]));

% 4d: one file per sub-axis (reward: distance along the maze; center: signed
% distance); rows are session x distance bin.
beh_tags = behavior_labels('tags');
% {part, x grid, keep = the drawn xlim, x column name}
d_parts = {
    'reward', x_bins_24,      x_bins_24 <= 220,             'distance_cm';
    'center', x_bins_signed,  abs(x_bins_signed) <= 150,    'distance_from_center_cm';
};
for s = 1:size(d_parts, 1)
    pname = d_parts{s,1}; xgrid = d_parts{s,2}; keep = d_parts{s,3}; xname = d_parts{s,4};
    xk = xgrid(keep); nb = numel(xk);
    M = nan(16*nb, numel(rip_v_sel) + numel(theta_v_sel));
    tags = cell(1, size(M, 2));
    k = 0;
    for vi = 1:numel(rip_v_sel)          % SWR curves, solid in the panel
        k = k + 1; v = rip_v_sel(vi);
        if strcmp(pname, 'reward')
            dd = squeeze(ripples_dis_b2(:, 1, v, 24:47));
        else
            dd = squeeze(ripples_dis_center_b2(:, v, :));
        end
        M(:, k) = reshape(dd(:, keep)', [], 1);
        tags{k} = ['SWR_' beh_tags{v}];
    end
    for ti = 1:numel(theta_v_sel)        % theta curves, dashed in the panel
        k = k + 1; tv = theta_v_sel(ti);
        if strcmp(pname, 'reward')
            % Zero-padded to 24 bins as plotted (the theta histogram stops at 200 cm).
            dd = [squeeze(thetacycle_distance(:, 1, tv, theta_event_idx)), zeros(16, 4)];
        else
            dd = squeeze(thetacycle_distance_center(:, tv, :));
        end
        M(:, k) = reshape(dd(:, keep)', [], 1);
        tags{k} = ['theta_' beh_tags{tv}];
    end
    source_data_write('4d', array2table( ...
        [reshape(repmat(1:16, nb, 1), [], 1), repmat(xk(:), 16, 1), M], ...
        'VariableNames', [{'session', xname}, tags]), pname);
end
