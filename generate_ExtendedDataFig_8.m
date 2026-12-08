% generate_ExtendedDataFig_8.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 8: representation of the last arm (at reward) and of the arm just
% left (at the center) in theta, non-theta and SWR decoding, compared with a shuffle
% (one-sided t-test over 500 shuffle draws; * p < 0.05).
%   Reward (b = 1): last arm = column 10; shuffle type 3 from the cache.
%   Center (b = 2): arm just left = column 16; shuffle over the other seven arms,
%   drawn here with a fixed seed.
% Panels: a theta at reward, b theta at center, c SWR at reward, d non-theta-non-SWR
% at reward.
%
% Input: figure4_future_prediction_data_final<suffix> (from Figure4_future_prediction_data_final).
% Output: one figure and Source Data for Extended Data Fig. 8a-d.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------

clear all; close all;
paths = setup_paths();

%% Parameters
datadir = paths.processed_data_dir;
history_dependent = 1;
n_cutoff = 5;
reward_dis_cut = 70;

if history_dependent
    save_suffix = '_history_dependent';
    mode_str = 'History Dependent';
else
    save_suffix = '_history_independent';
    mode_str = 'History Independent';
end

%% Load data
cd(datadir);
save_filename = ['figure4_future_prediction_data_final', save_suffix];
load(save_filename);
disp(['Loaded: ', save_filename]);

%% Setup
i_sel = [1, 4, 5];%[1, 3, 4, 5];%
iname = {'Forced','Free','Correct free','CC','CE','Error free','EC','EE','Correct next','Error next'};
iname_print = {'Forced phase','Next correct','Next error'};   % legend labels
matlab_colors = [0.0000 0.4470 0.7410;   % default color 1
                 0.9290 0.6940 0.1250;   % default color 3
                 0.4940 0.1840 0.5560];  % default color 4
bname = {'Reward', 'Center'};
behavior_type = behavior_labels();
signal_names = {'Theta', 'None', 'Ripple'};

% Qualifying filters
ind_qualifyLast = pksetsall3(:,43) > 0 & pksetsall3(:,2) ~= pksetsall3(:,43);
ind_qualifyReward = pksetsall3(:,3) >= reward_dis_cut & pksetsall3(:,3) < 125 & pksetsall3(:,27) <= 30;
ind_qualifyCenter = pksetsall3(:,28) <= 30;

%% Build center shuffle (b=2 only): other arms excluding current arm
% The reward null is read from the cache (type 3: six arms, excluding the current and
% last arm). The center null (the seven non-current arms) is not cached, so it is drawn
% here with a fixed seed.
disp('Building center shuffle...');
n_visits = size(deseq_thetaall, 1);
center_shuffle_theta  = nan(n_visits, 6, 500);
center_shuffle_none   = nan(n_visits, 6, 500);
center_shuffle_ripple = nan(n_visits, 6, 500);

rng('default');   % fixed seed
for i = 1:n_visits
    armid = pksetsall3(i, 2);
    other_arms = setdiff(1:8, armid);  % 7 arms
    sh = randi(7, 500, 1);
    for v = 1:6
        center_shuffle_theta(i, v, :)  = deseq_thetaall(i, 2, v, 1 + other_arms(sh));
        center_shuffle_none(i, v, :)   = deseq_noneall(i, 2, v, 1 + other_arms(sh));
        center_shuffle_ripple(i, v, :) = deseq_rippleall(i, 2, v, 1 + other_arms(sh));
    end
end
disp('Center shuffle done.');

%% Compute shuffle statistics
mu_theta_sh = nan(2, 10, 6); err_theta_sh = nan(2, 10, 6);
ps_theta_r_sh = nan(2, 10, 6); tstat_theta_sh = nan(2, 10, 6);
valid_pk_N_theta = nan(2, 10, 6);

mu_none_sh = nan(2, 10, 6); err_none_sh = nan(2, 10, 6);
ps_none_r_sh = nan(2, 10, 6); tstat_none_sh = nan(2, 10, 6);
valid_pk_N_none = nan(2, 10, 6);

mu_ripple_sh = nan(2, 10, 6); err_ripple_sh = nan(2, 10, 6);
ps_ripple_r_sh = nan(2, 10, 6); tstat_ripple_sh = nan(2, 10, 6);
valid_pk_N_ripple = nan(2, 10, 6);

% Per-draw values for each condition (violins and Source Data); the t-test runs
% over the draws.
n_shuffle = size(center_shuffle_theta, 3);
a1_theta_sh = nan(2, 10, 6, n_shuffle); a1_none_sh = nan(2, 10, 6, n_shuffle); a1_ripple_sh = nan(2, 10, 6, n_shuffle);

for i = 1:10
    if i == 1
        indi = pksetsall3(:,7) > 0 & pksetsall3(:,7) <= 3 & pksetsall3(:,2) ~= pksetsall3(:,43);
    elseif i == 2
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3;
    elseif i == 3
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7));
    elseif i == 4
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) > 0;
    elseif i == 5
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) < 0;
    elseif i == 6
        indi = pksetsall3(:,7) < -3;
    elseif i == 7
        indi = pksetsall3(:,7) < -3 & pksetsall3(:,67) > 0;
    elseif i == 8
        indi = pksetsall3(:,7) < -3 & pksetsall3(:,67) < 0;
    elseif i == 9
        indi = (((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3) & pksetsall3(:,67) > 0;
    elseif i == 10
        indi = (((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3) & pksetsall3(:,67) < 0;
    end

    for b = 1:2
        if b == 1
            indb = indi & ind_qualifyReward & ind_qualifyLast;
            pr1 = 10;  % last arm
        else
            indb = indi & ind_qualifyCenter;
            pr1 = 16;  % current arm (arm just left)
        end

        for v = 1:6
            % Theta
            ind = indb & squeeze(deseq_thetaall(:, b, v, 35)) >= n_cutoff;
            valid_pk_N_theta(b, i, v) = sum(ind);
            target = squeeze(deseq_thetaall(:, b, v, pr1));
            if b == 1
                shuffle = squeeze(deseq_theta_shuffle(:, b, v, :, 3));
            else
                shuffle = squeeze(center_shuffle_theta(:, v, :));
            end
            a = target - shuffle;
            if sum(ind) > 0
                a1 = mean(a(ind,:) > 0, 1) - mean(a(ind,:) < 0, 1);
                a1_theta_sh(b, i, v, :) = a1;
                [~, p_r, ~, stats] = ttest(a1, 0, 'Tail', 'right');
                ps_theta_r_sh(b, i, v) = p_r;
                tstat_theta_sh(b, i, v) = stats.tstat;
                mu_theta_sh(b, i, v) = mean(a1);
                err_theta_sh(b, i, v) = std(a1) / sqrt(sum(~isnan(a1)));
            end

            % None
            ind = indb & squeeze(deseq_noneall(:, b, v, 35)) >= n_cutoff;
            valid_pk_N_none(b, i, v) = sum(ind);
            target = squeeze(deseq_noneall(:, b, v, pr1));
            if b == 1
                shuffle = squeeze(deseq_none_shuffle(:, b, v, :, 3));
            else
                shuffle = squeeze(center_shuffle_none(:, v, :));
            end
            a = target - shuffle;
            if sum(ind) > 0
                a1 = mean(a(ind,:) > 0, 1) - mean(a(ind,:) < 0, 1);
                a1_none_sh(b, i, v, :) = a1;
                [~, p_r, ~, stats] = ttest(a1, 0, 'Tail', 'right');
                ps_none_r_sh(b, i, v) = p_r;
                tstat_none_sh(b, i, v) = stats.tstat;
                mu_none_sh(b, i, v) = mean(a1);
                err_none_sh(b, i, v) = std(a1) / sqrt(sum(~isnan(a1)));
            end

            % Ripple
            ind = indb & squeeze(deseq_rippleall(:, b, v, 35)) >= n_cutoff;
            valid_pk_N_ripple(b, i, v) = sum(ind);
            target = squeeze(deseq_rippleall(:, b, v, pr1));
            if b == 1
                shuffle = squeeze(deseq_ripple_shuffle(:, b, v, :, 3));
            else
                shuffle = squeeze(center_shuffle_ripple(:, v, :));
            end
            a = target - shuffle;
            if sum(ind) > 0
                a1 = mean(a(ind,:) > 0, 1) - mean(a(ind,:) < 0, 1);
                a1_ripple_sh(b, i, v, :) = a1;
                [~, p_r, ~, stats] = ttest(a1, 0, 'Tail', 'right');
                ps_ripple_r_sh(b, i, v) = p_r;
                tstat_ripple_sh(b, i, v) = stats.tstat;
                mu_ripple_sh(b, i, v) = mean(a1);
                err_ripple_sh(b, i, v) = std(a1) / sqrt(sum(~isnan(a1)));
            end
        end
    end
end
disp('Shuffle statistics done.');

%% Plot: the four published panels, 2x2
theta_v_sel_reward = [1 3];   % immobility, micromovements
theta_v_sel_center = [3 6];   % micromovements, running
none_v_sel   = [1 3];         % immobility, micromovements
ripple_v_sel = [1 3];         % immobility, micromovements

% {title, signal, mean, err, p, zone b, behavior selection, per-draw values, panel,
%  Source Data column prefix}
s16_axes = {
    'Theta at reward',             1, mu_theta_sh,  err_theta_sh,  ps_theta_r_sh,  1, theta_v_sel_reward, a1_theta_sh,  'ED8a', 'theta_reward';
    'Theta at center',             1, mu_theta_sh,  err_theta_sh,  ps_theta_r_sh,  2, theta_v_sel_center, a1_theta_sh,  'ED8b', 'theta_center';
    'SWR at reward',               3, mu_ripple_sh, err_ripple_sh, ps_ripple_r_sh, 1, ripple_v_sel,       a1_ripple_sh, 'ED8c', 'SWR_reward';
    'Non-Theta-Non-SWR at reward', 2, mu_none_sh,   err_none_sh,   ps_none_r_sh,   1, none_v_sel,         a1_none_sh,   'ED8d', 'nonThetaNonSWR_reward';
};

hname_last = 'last';

% 2 x 2 layout with a right margin for the legends.
ax_outer = [0    0.5 0.42 0.5;
            0.42 0.5 0.42 0.5;
            0    0   0.42 0.5;
            0.42 0   0.42 0.5];
hax = gobjects(1, size(s16_axes, 1));
hlg = gobjects(0); lg_ax = [];

figure('Name', ['ExtendedDataFig_8_', hname_last, ' Arm Prediction - ', mode_str], 'Position', [100 100 1050 800]);

for ax = 1:size(s16_axes, 1)
    ttl = s16_axes{ax,1}; mu_arr = s16_axes{ax,3}; err_arr = s16_axes{ax,4};
    ps_arr = s16_axes{ax,5}; b = s16_axes{ax,6}; v_sel = s16_axes{ax,7}; draw_arr = s16_axes{ax,8};
    nv = numel(v_sel);
    ni = numel(i_sel);

    hax(ax) = subplot(2, 2, ax); hold on;
    mu_data  = nan(nv, ni);
    err_data = nan(nv, ni);
    ps_data  = nan(nv, ni);
    draws    = nan(nv, ni, n_shuffle);
    for ci = 1:nv
        for ii = 1:ni
            mu_data(ci, ii)  = mu_arr(b, i_sel(ii), v_sel(ci));
            err_data(ci, ii) = err_arr(b, i_sel(ii), v_sel(ci));
            ps_data(ci, ii)  = ps_arr(b, i_sel(ii), v_sel(ci));
            draws(ci, ii, :) = reshape(draw_arr(b, i_sel(ii), v_sel(ci), :), 1, 1, []);
        end
    end
    % Bars are drawn only to get each violin's position and width, then deleted.
    ba = bar(1:nv, mu_data);
    xpos = vertcat(ba.XEndPoints);                                    % condition x behavior
    half_w = ba(1).BarWidth / 2 * (xpos(2, 1) - xpos(1, 1));
    delete(ba);
    yline(0, 'k', 'HandleVisibility', 'off');
    hv = gobjects(1, ni);
    for ii = 1:ni
        for ci = 1:nv
            [hv(ii), mu, sd] = violin_mean_sd(xpos(ii, ci), squeeze(draws(ci, ii, :)), ...
                half_w, matlab_colors(ii, :));
            assert(abs(mu - mu_data(ci, ii)) < 1e-10 && abs(sd / sqrt(n_shuffle) - err_data(ci, ii)) < 1e-10, ...
                'Violin draws differ from the bar''s: %s, %s, %s.', ...
                ttl, behavior_type{v_sel(ci)}, iname_print{ii});
        end
    end
    % y limits cover the full range of the draws.
    y_lo = min(draws(:)); y_hi = max(draws(:)); y_pad = 0.08 * (y_hi - y_lo);
    for ci = 1:nv
        for ii = 1:ni
            if ps_data(ci, ii) < 0.05
                text(xpos(ii, ci), max(draws(ci, ii, :)) + 0.2 * y_pad, '*', ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                    'FontSize', 15, 'FontWeight', 'bold');
            end
        end
    end
    title({ttl, num2str(ps_data, 2)});
    xticks(1:nv); xticklabels(behavior_type(v_sel)); xtickangle(45);
    xlim([0.5 nv+0.5]);
    ylim([y_lo - y_pad, y_hi + 2 * y_pad]);
    ylabel({['P(' hname_last ' > shuffle) -'], ['P(' hname_last ' < shuffle)']});
    if mod(ax, 2) == 0; hlg(end+1) = legend(hv, iname_print); lg_ax(end+1) = ax; end
end

set(gcf, 'Color', 'w');
set(findobj(gcf, 'type', 'axes'), 'FontSize', 15);
for ax = 1:numel(hax); hax(ax).OuterPosition = ax_outer(ax, :); end
% Place each legend to the right of its axes.
drawnow;
for k = 1:numel(hlg)
    p = hax(lg_ax(k)).Position;
    hlg(k).Position(1:2) = [p(1) + p(3) + 0.01, p(2) + p(4) - hlg(k).Position(4)];
end
save_figure(['ExtendedDataFig_8_violin', save_suffix]);
disp('Figure saved.');

%% Source Data: Extended Data Fig. 8a-d
% One file per panel, one row per shuffle draw.
assert(history_dependent == 1, ...
    'Extended Data Fig. 8 is published from history-dependent decoding; cache says %d.', history_dependent);
assert(isequal(i_sel(:)', [1 4 5]), ...
    'Extended Data Fig. 8 Source Data expects i_sel = [1 4 5]; got [%s].', num2str(i_sel));
beh_tags = behavior_labels('tags');
cond_tags = {'Forced', 'Next_Correct', 'Next_Error'};   % as Figure 4a's columns
for ax = 1:size(s16_axes, 1)
    b = s16_axes{ax,6}; v_sel = s16_axes{ax,7}; a1_arr = s16_axes{ax,8};
    T = table((1:n_shuffle)', 'VariableNames', {'shuffle_draw'});
    for ci = 1:numel(v_sel)
        for k = 1:numel(i_sel)
            T.([s16_axes{ax,10} '_' beh_tags{v_sel(ci)} '_' cond_tags{k}]) = ...
                squeeze(a1_arr(b, i_sel(k), v_sel(ci), :));
        end
    end
    source_data_write(s16_axes{ax,9}, T);
end
