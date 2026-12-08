% generate_ExtendedDataFig_5.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 5: spike-count subsampling control for theta-sequence decoding.
% Compares the original decoding with spike-count-matched subsamples across maze
% locations and behaviors (16 sessions): decoded-distance distributions (a) and
% summary metrics (b-e), with paired Wilcoxon signed-rank tests.
% Subplots 1-3 are ED5a (reward, center, arm), 5 is ED5b, 4 is ED5c, 6 is ED5d and
% 7 is ED5e.
%
% Metrics per decoding window:
%   maze_dist  : distance along the maze (via the center if on different arms)
%   mean_dist  : nanmean(maze_dist)
%   nearby_frac: mean(maze_dist <= 30)
%   remote_frac: decoded to another arm, >= 70 cm along it
%   mean_spike : mean spike count per window
%
% Inputs: Reviewer2_point1_subsample_simplify<suffix>_<in> (from
%   spike_subsample_decoding), SessionSet16.
% Output: cache Reviewer2_simplify_v2_aggregates<suffix> (built on first run), one
%   figure, a statistics file, and Source Data for Extended Data Fig. 5a-e.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------
clear all; close all;
paths = setup_paths();

history_dependent = 1;   % the published decoder; not a knob here
assert(history_dependent == 1, 'generate_ExtendedDataFig_5 is the hd=1 render; hd=0 is not published.');
save_suffix = ['_historydepend_', num2str(history_dependent)];

homedir = paths.session_index_dir; cd(homedir); load('SessionSet16');
datadir = paths.processed_data_dir;

%% Parameters
nBehav = 6; nLoc = 4; tN = 5;
center_threshold  = 30;          % cm, for reference (used inside arm_along)
reward_dis_cut    = 70;          % cm, decoded "reward zone" along-arm cutoff
nearby_thr        = 30;          % cm, maze-distance cutoff for "nearby"
dist_edges        = 0:10:250;
nDistBins         = length(dist_edges) - 1;   % 25
dist_x_vals       = 5:10:245;
behavior_names    = behavior_labels();
loc_labels        = {'reward','center','in','out'};

% The 14 conditions of subplots 4-7: reward and center x 6 behaviors, then inbound
% and outbound running.
cond_bv   = [ones(6,1) (1:6)'; 2*ones(6,1) (1:6)'; 3 6; 4 6];
cond_tags = [strcat('reward_', behavior_labels('tags')), ...
             strcat('center_', behavior_labels('tags')), ...
             {'arm_running_inbound','arm_running_outbound'}];

% x upper limits of subplots 1-3 (reward, center, arm).
a_xmax = [220, 150, 200];

agg_path = fullfile(datadir, ['Reviewer2_simplify_v2_aggregates', save_suffix, '.mat']);
recompute = ~exist(agg_path, 'file');   % flip to 1 to force re-aggregate

if recompute
%% Pre-allocate per-session aggregates (deseq-based)
mean_dist_orig  = nan(16, nLoc, nBehav);
mean_dist_sub   = nan(16, nLoc, nBehav);
dist_hist_orig  = nan(16, nLoc, nBehav, nDistBins);
dist_hist_sub   = nan(16, nLoc, nBehav, nDistBins);
mean_spike_orig = nan(16, nLoc, nBehav);
mean_spike_sub  = nan(16, nLoc, nBehav);
remote_orig     = nan(16, nLoc, nBehav);
remote_sub      = nan(16, nLoc, nBehav);
nearby_orig     = nan(16, nLoc, nBehav);
nearby_sub      = nan(16, nLoc, nBehav);

%% Per-session loop: read simplify .mat, compute per-deseq metrics
for in = 1:16
    savedir = SessionSet16{in};
    cd(savedir);
    S = load(['Reviewer2_point1_subsample_simplify', save_suffix, '_', num2str(in)], ...
        'original_data', 'subsample_data', 'thetacycle2', 'maze1d', 'thetaseq_dist', 'subsample');
    original_data  = S.original_data;
    subsample_data = S.subsample_data;
    thetacycle2    = S.thetacycle2;
    maze1d         = S.maze1d;
    thetaseq_dist  = S.thetaseq_dist;
    subsample      = S.subsample;

    arm_angle = compute_arm_angle_from_maze1d(maze1d);   % 8x1, degrees

    for b = 1:nLoc
        for v = 1:nBehav
            if (b == 3 || b == 4) && v >= 1 && v <= 5, continue; end

            % ---- Original ----
            if size(original_data,1) >= b && size(original_data,2) >= v
                od = original_data{b,v};
                if ~isempty(od) && isfield(od, 'Decoded_Sequence') && ~isempty(od.Decoded_Sequence)
                    DS = od.Decoded_Sequence;
                    if ~isempty(DS)
                        [maze_d, dec_along, act_arm0, dec_arm0] = compute_per_event(DS, arm_angle);
                        n = size(DS,1);
                        mean_dist_orig(in, b, v)      = nanmean(maze_d);
                        dist_hist_orig(in, b, v, :)   = histcounts(maze_d, dist_edges) / n;
                        idx = v + (b-1)*nBehav;
                        mean_spike_orig(in, b, v)     = thetaseq_dist(idx, 1) * thetaseq_dist(idx, 2);   % match original: weighted by occupancy of >0-spike windows
                        remote_orig(in, b, v)         = mean(dec_arm0 ~= act_arm0 & dec_arm0 > 0 & dec_along >= reward_dis_cut);
                        nearby_orig(in, b, v)         = mean(maze_d <= nearby_thr);
                    end
                end
            end

            % ---- Subsampled (skip baseline reward-immobility) ----
            if (b == 1 && v == 1), continue; end
            if size(subsample_data,1) < b || size(subsample_data,2) < v, continue; end
            md_t = nan(tN,1); dh_t = nan(tN, nDistBins); ms_t = nan(tN,1);
            rt_t = nan(tN,1); nb_t = nan(tN,1);
            for t = 1:tN
                if size(subsample_data,3) < t, continue; end
                sd = subsample_data{b,v,t};
                if isempty(sd) || ~isfield(sd, 'Decoded_Sequence') || isempty(sd.Decoded_Sequence), continue; end
                DS = sd.Decoded_Sequence;
                if isempty(DS), continue; end
                [maze_d, dec_along, act_arm0, dec_arm0] = compute_per_event(DS, arm_angle);
                n = size(DS,1);
                md_t(t)   = nanmean(maze_d);
                dh_t(t,:) = histcounts(maze_d, dist_edges) / n;
                ms_t(t)   = subsample(b, v, t, 2) * subsample(b, v, t, 3);   % match original: per-iter spikeN * decode_sub_ratio
                rt_t(t)   = mean(dec_arm0 ~= act_arm0 & dec_arm0 > 0 & dec_along >= reward_dis_cut);
                nb_t(t)   = mean(maze_d <= nearby_thr);
            end
            mean_dist_sub(in, b, v)      = nanmean(md_t);
            dist_hist_sub(in, b, v, :)   = nanmean(dh_t, 1);
            mean_spike_sub(in, b, v)     = nanmean(ms_t);
            remote_sub(in, b, v)         = nanmean(rt_t);
            nearby_sub(in, b, v)         = nanmean(nb_t);
        end
    end
    fprintf('Session %d/%d done.\n', in, 16);
end

%% Save aggregates so re-plotting doesn't need to re-aggregate
save(agg_path, 'mean_dist_orig', 'mean_dist_sub', 'dist_hist_orig', 'dist_hist_sub', ...
    'mean_spike_orig', 'mean_spike_sub', 'remote_orig', 'remote_sub', ...
    'nearby_orig', 'nearby_sub', '-v7.3');
fprintf('Saved aggregates to %s\n', agg_path);
else
    fprintf('Loading cached aggregates: %s\n', agg_path);
    load(agg_path);
end

%% Plot: 7 subplots in 2x4 (last empty / legend slot)
plotcolors = [
    1.00 0.00 0.00;   % 1 immobility - red
    0.71 0.06 1.00;   % 2 rear - purple
    0.84 0.61 1.00;   % 3 micromov - light purple
    0.69 0.74 1.00;   % 4 head scan - light blue
    0.68 1.00 0.96;   % 5 turn - cyan
    0.17 0.30 1.00];  % 6 run - blue

figure; pn1 = 2; pn2 = 4;
set(gcf, 'Color', 'w');

% Subplot 1: Reward distance distributions (b=1; v=1 orig, v=6 orig+sub)
subplot(pn1, pn2, 1); hold on;
h_lines = gobjects(1, 3);
for vi = [1, 6]
    y_orig = squeeze(nanmean(dist_hist_orig(:, 1, vi, :), 1));
    y_sem_orig = squeeze(nanstd(dist_hist_orig(:, 1, vi, :), 0, 1)) ./ sqrt(16);
    if vi == 1
        h_lines(1) = plot(dist_x_vals, y_orig, '-', 'Color', plotcolors(vi,:), 'LineWidth', 2);
        fill([dist_x_vals, fliplr(dist_x_vals)], [y_orig'-y_sem_orig', fliplr(y_orig'+y_sem_orig')], plotcolors(vi,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    else
        h_lines(2) = plot(dist_x_vals, y_orig, '-', 'Color', plotcolors(vi,:), 'LineWidth', 2);
        fill([dist_x_vals, fliplr(dist_x_vals)], [y_orig'-y_sem_orig', fliplr(y_orig'+y_sem_orig')], plotcolors(vi,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        y_sub = squeeze(nanmean(dist_hist_sub(:, 1, vi, :), 1));
        y_sem_sub = squeeze(nanstd(dist_hist_sub(:, 1, vi, :), 0, 1)) ./ sqrt(16);
        h_lines(3) = plot(dist_x_vals, y_sub, '--', 'Color', plotcolors(vi,:), 'LineWidth', 2);
        fill([dist_x_vals, fliplr(dist_x_vals)], [y_sub'-y_sem_sub', fliplr(y_sub'+y_sem_sub')], plotcolors(vi,:), 'FaceAlpha', 0.08, 'EdgeColor', 'none');
    end
end
xlabel('Per-deseq maze distance (cm)'); ylabel('Proportion'); title('Reward');
xlim([0 a_xmax(1)]); legend(h_lines, {'Immobility - original', 'Running - original', 'Running - subsampled'}, 'Box', 'off');

% Subplot 2: Center distance distributions (b=2; v=1 orig, v=6 orig+sub)
subplot(pn1, pn2, 2); hold on;
for vi = [1, 6]
    y_orig = squeeze(nanmean(dist_hist_orig(:, 2, vi, :), 1));
    y_sem_orig = squeeze(nanstd(dist_hist_orig(:, 2, vi, :), 0, 1)) ./ sqrt(16);
    plot(dist_x_vals, y_orig, '-', 'Color', plotcolors(vi,:), 'LineWidth', 2);
    fill([dist_x_vals, fliplr(dist_x_vals)], [y_orig'-y_sem_orig', fliplr(y_orig'+y_sem_orig')], plotcolors(vi,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    if vi == 6
        y_sub = squeeze(nanmean(dist_hist_sub(:, 2, vi, :), 1));
        y_sem_sub = squeeze(nanstd(dist_hist_sub(:, 2, vi, :), 0, 1)) ./ sqrt(16);
        plot(dist_x_vals, y_sub, '--', 'Color', plotcolors(vi,:), 'LineWidth', 2);
        fill([dist_x_vals, fliplr(dist_x_vals)], [y_sub'-y_sem_sub', fliplr(y_sub'+y_sem_sub')], plotcolors(vi,:), 'FaceAlpha', 0.08, 'EdgeColor', 'none');
    end
end
xlabel('Per-deseq maze distance (cm)'); ylabel('Proportion'); title('Center');
xlim([0 a_xmax(2)]);

% Subplot 3: In/Out run distance distributions (b=3,4; v=6)
subplot(pn1, pn2, 3); hold on;
col_in = [0 0.3 0.8]; col_out = [0.85 0.1 0.1];
h_run = gobjects(1, 2);
for bi = 1:2
    if bi == 1, b = 3; col = col_in; else, b = 4; col = col_out; end
    y_orig = squeeze(nanmean(dist_hist_orig(:, b, 6, :), 1));
    y_sub  = squeeze(nanmean(dist_hist_sub(:, b, 6, :), 1));
    y_sem_orig = squeeze(nanstd(dist_hist_orig(:, b, 6, :), 0, 1)) ./ sqrt(16);
    y_sem_sub  = squeeze(nanstd(dist_hist_sub(:, b, 6, :), 0, 1)) ./ sqrt(16);
    h_run(bi) = plot(dist_x_vals, y_orig, '-', 'Color', col, 'LineWidth', 2);
    fill([dist_x_vals, fliplr(dist_x_vals)], [y_orig'-y_sem_orig', fliplr(y_orig'+y_sem_orig')], col, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    plot(dist_x_vals, y_sub, '--', 'Color', col, 'LineWidth', 2);
    fill([dist_x_vals, fliplr(dist_x_vals)], [y_sub'-y_sem_sub', fliplr(y_sub'+y_sem_sub')], col, 'FaceAlpha', 0.08, 'EdgeColor', 'none');
end
xlabel('Per-deseq maze distance (cm)'); ylabel('Proportion'); title('Run');
xlim([0 a_xmax(3)]); legend(h_run, {'Inbound', 'Outbound'}, 'Box', 'off');

%% Subplots 4-7: summary metrics across (b,v), orig vs subsampled
col_orig = [0 0.4 0.7]; col_sub = [0.85 0.3 0.1];
stats_report = {};

% --- Subplot 4: Mean maze distance ---
subplot(pn1, pn2, 4); hold on;
[p_os, p_bs, lab, W_os, W_bs, N_os, N_bs] = plot_mean_sem_connected(mean_dist_orig, mean_dist_sub, nBehav, behavior_names, loc_labels, col_orig, col_sub, 'right');
ylabel('Mean maze distance (cm)');
yline(nanmean(mean_dist_orig(:,1,1)), 'k--');
stats_report(end+1,:) = {'Mean maze distance (cm)', {'right'}, p_os, p_bs, lab, W_os, W_bs, N_os, N_bs, 0, 'both'};

% --- Subplot 5: Mean spike N per 20 ms window ---
subplot(pn1, pn2, 5); hold on;
[p_os, p_bs, lab, W_os, W_bs, N_os, N_bs] = plot_mean_sem_connected(mean_spike_orig, mean_spike_sub, nBehav, behavior_names, loc_labels, col_orig, col_sub, {'right','left'}, [0, 0], 'right');
ylabel('Mean spike N per 20ms window');
yline(nanmean(mean_spike_orig(:,1,1)), 'k--');
stats_report(end+1,:) = {'Mean spike N per 20ms', {'right','left'}, p_os, p_bs, lab, W_os, W_bs, N_os, N_bs, [0, 0], 'right'};

% --- Subplot 6: Remote reward fraction ---
subplot(pn1, pn2, 6); hold on;
[p_os, p_bs, lab, W_os, W_bs, N_os, N_bs] = plot_mean_sem_connected(remote_orig, remote_sub, nBehav, behavior_names, loc_labels, col_orig, col_sub, 'right');
ylabel('Remote reward fraction');
yline(nanmean(remote_orig(:,1,1)), 'k--');
stats_report(end+1,:) = {'Remote (>=70cm any arm) coding prob', {'right'}, p_os, p_bs, lab, W_os, W_bs, N_os, N_bs, 0, 'both'};

% --- Subplot 7: P(within 30 cm) ---
subplot(pn1, pn2, 7); hold on;
h_leg(1) = plot(nan, nan, '-', 'Color', col_orig, 'LineWidth', 1.5);
h_leg(2) = plot(nan, nan, '--', 'Color', col_sub, 'LineWidth', 1.5);
[p_os, p_bs, lab, W_os, W_bs, N_os, N_bs] = plot_mean_sem_connected(nearby_orig, nearby_sub, nBehav, behavior_names, loc_labels, col_orig, col_sub, 'left');
ylabel('P(within 30cm)');
yline(nanmean(nearby_orig(:,1,1)), 'k--');
legend(h_leg, {'Original', 'Subsampled'}, 'Location', 'best', 'Box', 'off');
stats_report(end+1,:) = {'Nearby (<30cm) coding prob', {'left'}, p_os, p_bs, lab, W_os, W_bs, N_os, N_bs, 0, 'both'};

set(findall(gcf, 'Type', 'Line'), 'LineWidth', 2);
set(gcf, 'Color', 'w');
set(findobj(gcf, 'type', 'axes'), 'FontSize', 12);
ax_all = findobj(gcf, 'type', 'axes');
for i = 1:length(ax_all)
    yl = ylim(ax_all(i));
    ylim(ax_all(i), [0 yl(2)]);
end
figure_title = ['ExtendedDataFig_5_subsample_spike', save_suffix];
sgtitle(figure_title, 'Interpreter', 'none');
save_figure(figure_title);

%% Source Data
expect_lab = [cellfun(@(s) ['reward: ' s], behavior_names, 'UniformOutput', false), ...
              cellfun(@(s) ['center: ' s], behavior_names, 'UniformOutput', false), ...
              {'arm: running inbound', 'arm: running outbound'}];
assert(isequal(lab(:)', expect_lab), ...
    'Drawn condition order no longer matches cond_tags; the Source Data columns would be mislabeled.');

% --- ED5a: decoded-distance distributions, one file per sub-axis ---
for ai = 1:3
    nBin = sum(dist_x_vals <= a_xmax(ai));
    T = table(reshape(repmat(1:16, nBin, 1), [], 1), repmat(dist_x_vals(1:nBin)', 16, 1), ...
        'VariableNames', {'session', 'distance_cm'});
    if ai < 3
        T.immobility_original = flatten_sessions(dist_hist_orig, ai, 1, nBin);
        T.running_original    = flatten_sessions(dist_hist_orig, ai, 6, nBin);
        T.running_subsampled  = flatten_sessions(dist_hist_sub,  ai, 6, nBin);
        part = loc_labels{ai};
    else
        T.inbound_original    = flatten_sessions(dist_hist_orig, 3, 6, nBin);
        T.inbound_subsampled  = flatten_sessions(dist_hist_sub,  3, 6, nBin);
        T.outbound_original   = flatten_sessions(dist_hist_orig, 4, 6, nBin);
        T.outbound_subsampled = flatten_sessions(dist_hist_sub,  4, 6, nBin);
        part = 'arm';
    end
    source_data_write('ED5a', T, part);
end

% --- ED5b-e: one row per session, wide over the 14 conditions ---
panel_specs = { ...
    'ED5b', mean_spike_orig, mean_spike_sub; ...
    'ED5c', mean_dist_orig,  mean_dist_sub;  ...
    'ED5d', remote_orig,     remote_sub;     ...
    'ED5e', nearby_orig,     nearby_sub};
for ip = 1:size(panel_specs, 1)
    T = table((1:16)', 'VariableNames', {'session'});
    for series = 1:2
        if series == 1
            A = panel_specs{ip,2}; prefix = 'original_';
        else
            A = panel_specs{ip,3}; prefix = 'subsampled_';
        end
        for ci = 1:size(cond_bv, 1)
            bloc = cond_bv(ci,1); vbeh = cond_bv(ci,2);
            if series == 2 && bloc == 1 && vbeh == 1, continue; end
            T.([prefix cond_tags{ci}]) = A(:, bloc, vbeh);
        end
    end
    source_data_write(panel_specs{ip,1}, T);
end

%% Write statistics text report
stats_txt_path = fullfile(paths.processed_data_dir, [figure_title, '_stats.txt']);
fid = fopen(stats_txt_path, 'w');
fprintf(fid, 'Statistics report: %s\n', figure_title);
fprintf(fid, 'Pure deseq-based; no thetacycle2 lookups; no arm_ref_angles.\n');
fprintf(fid, 'n = 16 sessions. Error bars: SEM across sessions.\n');
fprintf(fid, 'Paired Wilcoxon signed-rank tests (matlab signrank), min 5 valid sessions required.\n');
fprintf(fid, '  P(o-s): two-sided/one-sided per metric, original vs subsampled per condition.\n');
fprintf(fid, '  P(b-s): one-sided (tail as listed), reward-immobility baseline vs subsampled.\n\n');
for k = 1:size(stats_report, 1)
    metric = stats_report{k,1}; tails_k = stats_report{k,2};
    p_os_k = stats_report{k,3}; p_bs_k = stats_report{k,4}; lab_k = stats_report{k,5};
    W_os_k = stats_report{k,6}; W_bs_k = stats_report{k,7};
    N_os_k = stats_report{k,8}; N_bs_k = stats_report{k,9};
    offsets_k = stats_report{k,10}; os_tail_k = stats_report{k,11};
    nBT = length(tails_k);
    if length(offsets_k) == 1, offsets_k = offsets_k * ones(1,nBT); end
    fprintf(fid, '=== %s ===\n', metric);
    switch os_tail_k
        case 'both',  os_desc = 'two-sided (orig vs sub)';
        case 'right', os_desc = 'one-sided (orig > sub)';
        case 'left',  os_desc = 'one-sided (orig < sub)';
    end
    fprintf(fid, '  P(o-s) tail: %s, %s\n', os_tail_k, os_desc);
    for t = 1:nBT
        switch tails_k{t}
            case 'right', d = '<';
            case 'left',  d = '>';
            case 'both',  d = '~=';
        end
        if offsets_k(t) == 0
            fprintf(fid, '  P(b-s)%d tail: %s (tests whether subsampled %s baseline)\n', t, tails_k{t}, d);
        else
            fprintf(fid, '  P(b-s)%d tail: %s (tests whether subsampled - baseline %s %g)\n', t, tails_k{t}, d, offsets_k(t));
        end
    end
    fprintf(fid, '  Conditions: %s\n', strjoin(lab_k, ', '));
    nCond = length(lab_k);
    [p1s, W1s, N1s] = deal(cell(1,nCond));
    for i = 1:nCond
        if isnan(p_os_k(i)), p1s{i} = '-'; else, p1s{i} = sprintf('%.4f', p_os_k(i)); end
        if isnan(W_os_k(i)), W1s{i} = '-'; else, W1s{i} = sprintf('%g',   W_os_k(i)); end
        N1s{i} = sprintf('%d', N_os_k(i));
    end
    fprintf(fid, '  P(o-s): %s\n', strjoin(p1s, ', '));
    fprintf(fid, '  W(o-s): %s\n', strjoin(W1s, ', '));
    fprintf(fid, '  N(o-s): %s\n', strjoin(N1s, ', '));
    for t = 1:nBT
        [p2s, W2s, N2s] = deal(cell(1,nCond));
        for i = 1:nCond
            if isnan(p_bs_k(t,i)), p2s{i} = '-'; else, p2s{i} = sprintf('%.4f', p_bs_k(t,i)); end
            if isnan(W_bs_k(t,i)), W2s{i} = '-'; else, W2s{i} = sprintf('%g',   W_bs_k(t,i)); end
            N2s{i} = sprintf('%d', N_bs_k(t,i));
        end
        fprintf(fid, '  P(b-s)%d: %s\n', t, strjoin(p2s, ', '));
        fprintf(fid, '  W(b-s)%d: %s\n', t, strjoin(W2s, ', '));
        fprintf(fid, '  N(b-s)%d: %s\n', t, strjoin(N2s, ', '));
    end
    fprintf(fid, '\n');
end
fclose(fid);
disp(['Stats report written: ', stats_txt_path]);

%% ===== Local functions =====

function col = flatten_sessions(A, b, v, nBin)
    % A is 16 x nLoc x nBehav x nDistBins. Returns one session-major column of the
    % first nBin distance bins, so a table row is one (session, distance bin).
    X = squeeze(A(:, b, v, 1:nBin));
    col = reshape(X', [], 1);
end

function arm_angle = compute_arm_angle_from_maze1d(maze1d)
    % Arm direction (deg) for arms 1-8, as in linearize_8arm.m
    maze1d_position = maze1d(maze1d(:,1) > 0, 2:3);
    maze1d_angle    = angle_to_right(maze1d_position);
    maze1d_armid    = round(rem(630 - maze1d_angle, 360) / 45) + 1;
    maze1d_armid(maze1d_armid == 9) = 1;
    arm_angle = zeros(8, 1);
    for i = 1:8
        ind = (maze1d_armid == i);
        if any(ind), arm_angle(i) = round(circ_meand(maze1d_angle(ind))); end
    end
end

function [maze_d, dec_along_cm, act_arm0, dec_arm0] = compute_per_event(DS, arm_angle)
    % DS columns: 2:3 = decoded xy, 4:5 = actual xy, 8 = straight Euclidean (cm)
    [act_arm0, act_along_cm] = arm_along(DS(:, 4:5), arm_angle);
    [dec_arm0, dec_along_cm] = arm_along(DS(:, 2:3), arm_angle);
    straight = DS(:, 8);
    maze_d = act_along_cm + dec_along_cm;
    same_or_center = (act_arm0 == dec_arm0) | (act_arm0 == 0) | (dec_arm0 == 0);
    maze_d(same_or_center) = straight(same_or_center);
end

function [arm_with_center0, along_arm_cm] = arm_along(xy, arm_angle)
    % Arm id and distance along the arm (cm), as in linearize_8arm.m
    ang   = angle_to_right(xy);
    armid = round(rem(630 - ang, 360) / 45) + 1;
    armid(armid == 9) = 1;
    rad   = vecnorm(xy, 2, 2);
    along_arm_cm = rad .* cosd(arm_angle(armid) - ang);
    arm_with_center0 = armid;
    arm_with_center0(along_arm_cm < 30) = 0;   % "<30 cm radial" treated as center
end

function [p_os, p_bs, xtick_lab, W_os, W_bs, N_os, N_bs] = plot_mean_sem_connected(data_orig, data_sub, nBehav, behavior_names, loc_labels, col_orig, col_sub, baseline_tail, baseline_offset, os_tail)
    if nargin < 8 || isempty(baseline_tail), baseline_tail = {'right'}; end
    if nargin < 9 || isempty(baseline_offset), baseline_offset = 0; end
    if nargin < 10 || isempty(os_tail), os_tail = 'both'; end
    if ischar(baseline_tail), baseline_tail = {baseline_tail}; end
    nBTests = length(baseline_tail);
    if length(baseline_offset) == 1, baseline_offset = baseline_offset * ones(1, nBTests); end
    xpos = 0;
    xtick_pos = []; xtick_lab = {};
    baseline_raw = data_orig(:,1,1);
    p_os = []; p_bs = [];
    W_os = []; W_bs = [];
    N_os = []; N_bs = [];

    for b = 1:2
        x_grp_orig = []; y_grp_orig = []; x_grp_sub = []; y_grp_sub = [];
        for v = 1:nBehav
            xpos = xpos + 1;
            m_orig = nanmean(data_orig(:,b,v));
            s_orig = nanstd(data_orig(:,b,v)) / sqrt(sum(~isnan(data_orig(:,b,v))));
            m_sub  = nanmean(data_sub(:,b,v));
            s_sub  = nanstd(data_sub(:,b,v)) / sqrt(sum(~isnan(data_sub(:,b,v))));
            errorbar(xpos - 0.15, m_orig, s_orig, 'Color', col_orig, 'Marker', 'none', 'LineWidth', 1.5);
            x_grp_orig = [x_grp_orig, xpos - 0.15]; y_grp_orig = [y_grp_orig, m_orig];
            if ~isnan(m_sub)
                errorbar(xpos + 0.15, m_sub, s_sub, 'Color', col_sub, 'Marker', 'none', 'LineWidth', 1.5);
                x_grp_sub  = [x_grp_sub, xpos + 0.15];  y_grp_sub  = [y_grp_sub, m_sub];
                valid = ~isnan(data_orig(:,b,v)) & ~isnan(data_sub(:,b,v));
                p1 = NaN; W1 = NaN; n1 = sum(valid);
                if n1 >= 5
                    [p1, ~, st1] = signrank(data_orig(valid,b,v), data_sub(valid,b,v), 'tail', os_tail);
                    W1 = st1.signedrank;
                end
                p2_col = nan(nBTests,1); W2_col = nan(nBTests,1); n2_col = zeros(nBTests,1);
                for t = 1:nBTests
                    b_shift = baseline_raw + baseline_offset(t);
                    valid2 = ~isnan(b_shift) & ~isnan(data_sub(:,b,v));
                    n2_col(t) = sum(valid2);
                    if n2_col(t) >= 5
                        [p2, ~, st2] = signrank(b_shift(valid2), data_sub(valid2,b,v), 'tail', baseline_tail{t});
                        p2_col(t) = p2; W2_col(t) = st2.signedrank;
                    end
                end
                p_os = [p_os, p1]; p_bs = [p_bs, p2_col];
                W_os = [W_os, W1]; W_bs = [W_bs, W2_col];
                N_os = [N_os, n1]; N_bs = [N_bs, n2_col];
            else
                p_os = [p_os, NaN]; p_bs = [p_bs, nan(nBTests,1)];
                W_os = [W_os, NaN]; W_bs = [W_bs, nan(nBTests,1)];
                N_os = [N_os, 0]; N_bs = [N_bs, zeros(nBTests,1)];
            end
            xtick_pos = [xtick_pos, xpos];
            xtick_lab = [xtick_lab, {[loc_labels{b}, ': ', behavior_names{v}]}];
        end
        plot(x_grp_orig, y_grp_orig, '-', 'Color', col_orig, 'LineWidth', 1.5);
        if ~isempty(x_grp_sub)
            plot(x_grp_sub, y_grp_sub, '-', 'Color', col_sub, 'LineWidth', 1.5);
        end
        xpos = xpos + 0.5;
    end

    x_grp_orig = []; y_grp_orig = []; x_grp_sub = []; y_grp_sub = [];
    for b = 3:4
        xpos = xpos + 1;
        m_orig = nanmean(data_orig(:,b,6));
        s_orig = nanstd(data_orig(:,b,6)) / sqrt(sum(~isnan(data_orig(:,b,6))));
        m_sub  = nanmean(data_sub(:,b,6));
        s_sub  = nanstd(data_sub(:,b,6)) / sqrt(sum(~isnan(data_sub(:,b,6))));
        errorbar(xpos - 0.15, m_orig, s_orig, 'Color', col_orig, 'Marker', 'none', 'LineWidth', 1.5);
        errorbar(xpos + 0.15, m_sub, s_sub, 'Color', col_sub, 'Marker', 'none', 'LineWidth', 1.5);
        x_grp_orig = [x_grp_orig, xpos - 0.15]; y_grp_orig = [y_grp_orig, m_orig];
        x_grp_sub  = [x_grp_sub, xpos + 0.15];  y_grp_sub  = [y_grp_sub, m_sub];
        valid = ~isnan(data_orig(:,b,6)) & ~isnan(data_sub(:,b,6));
        p1 = NaN; W1 = NaN; n1 = sum(valid);
        if n1 >= 5
            [p1, ~, st1] = signrank(data_orig(valid,b,6), data_sub(valid,b,6), 'tail', os_tail);
            W1 = st1.signedrank;
        end
        p2_col = nan(nBTests,1); W2_col = nan(nBTests,1); n2_col = zeros(nBTests,1);
        for t = 1:nBTests
            b_shift = baseline_raw + baseline_offset(t);
            valid2 = ~isnan(b_shift) & ~isnan(data_sub(:,b,6));
            n2_col(t) = sum(valid2);
            if n2_col(t) >= 5
                [p2, ~, st2] = signrank(b_shift(valid2), data_sub(valid2,b,6), 'tail', baseline_tail{t});
                p2_col(t) = p2; W2_col(t) = st2.signedrank;
            end
        end
        p_os = [p_os, p1]; p_bs = [p_bs, p2_col];
        W_os = [W_os, W1]; W_bs = [W_bs, W2_col];
        N_os = [N_os, n1]; N_bs = [N_bs, n2_col];
        xtick_pos = [xtick_pos, xpos];
        if b == 3
            xtick_lab = [xtick_lab, {'arm: running inbound'}];
        else
            xtick_lab = [xtick_lab, {'arm: running outbound'}];
        end
    end
    plot(x_grp_orig, y_grp_orig, '-', 'Color', col_orig, 'LineWidth', 1.5);
    plot(x_grp_sub, y_grp_sub, '-', 'Color', col_sub, 'LineWidth', 1.5);
    xticks(xtick_pos); xticklabels(xtick_lab); xtickangle(45);

    nCond = length(p_os);
    title_os = 'P(o-s):';
    title_bs_lines = cell(nBTests, 1);
    for t = 1:nBTests
        title_bs_lines{t} = sprintf('P(b-s)%d:', t);
    end
    for i = 1:nCond
        if isnan(p_os(i)), title_os = [title_os, ' -'];
        else, title_os = [title_os, sprintf(' %.1e', p_os(i))]; end
        for t = 1:nBTests
            if isnan(p_bs(t,i)), title_bs_lines{t} = [title_bs_lines{t}, ' -'];
            else, title_bs_lines{t} = [title_bs_lines{t}, sprintf(' %.1e', p_bs(t,i))]; end
        end
        if i == 6 || i == 12
            title_os = [title_os, ' |'];
            for t = 1:nBTests, title_bs_lines{t} = [title_bs_lines{t}, ' |']; end
        end
    end
    title([{title_os}; title_bs_lines], 'FontSize', 8, 'FontWeight', 'normal');
end
