% generate_Figure4_ab_SupplementaryFig8.m
% -----------------------------------------------------------------------------
% Figure 4a, b and Supplementary Fig. 8: next-arm prediction from theta,
% non-theta-non-SWR ("none") and ripple decoding.
%   Figure 4a: next-arm coding vs a within-visit arm shuffle at reward and center, by
%              trial type, shown as violins of the 500 shuffle draws (mean and SD).
%   Figure 4b: reward vs center correlation of next-arm coding (at_pub = 1; set it to
%              1:5 to also draw the last / neighbor / unvisited / visited controls).
%   Supplementary Fig. 8: percent of time, decoding-window counts, state durations
%              and valid-visit counts by state and behavior.
%
% Input: figure4_future_prediction_data_final<suffix> (from
%   Figure4_future_prediction_data_final); history_dependent = 1 for the paper.
% Output: four figures and Source Data for Figure 4a, 4b and Supplementary Fig. 8a, 8b.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------
%% Generate Future Prediction Figures
clear all;close all;
paths = setup_paths();

%% Parameters
homedir = paths.session_index_dir;
datadir = paths.processed_data_dir;
history_dependent = 1;

% Set decoding file based on history_dependent switch
if history_dependent
    % true: Standard decoding (history-dependent)
    save_suffix = '_history_dependent';
    disp('Using history-dependent decoding (original)');
else
    % false: noPositionTransition decoding
    save_suffix = '_history_independent';
    disp('Using history-INdependent decoding: noPositionTransition');
end

cd(datadir);
save_filename = ['figure4_future_prediction_data_final', save_suffix];load(save_filename);
disp('Generating figures...');
% Figure 4a plots three trial conditions: Forced, Next Correct, Next Error (iname([1 4 5])).
i_sel = [1, 4, 5];%[1, 3, 4, 5];%[1, 2, 9, 10];%
% Colors per condition (MATLAB default colors 1, 3 and 4).
matlab_colors = [0.0000 0.4470 0.7410;   % default color 1
                 0.9290 0.6940 0.1250;   % default color 3
                 0.4940 0.1840 0.5560];  % default color 4
reward_dis_cut = 70;
n_cutoff = 5;
if history_dependent; mode_str = 'History Dependent'; else; mode_str = 'History Independent'; end
errbar_width = 2;
plotcolors5 = slanCM('bone', 6); plotcolors5 = plotcolors5(6:-1:1,:);
bname = {'Reward', 'Center'};
behavior_type = behavior_labels();
iname = {'Forced','Free','Correct free','CC','CE','Error free','EC','EE','Correct next','Error next'};
ind_qualifyNext = pksetsall3(:,2)~=pksetsall3(:,44) & pksetsall3(:,44)>0 ;% remove the visits where the next arm is not existent or the current arm
ind_qualifyReward=pksetsall3(:,3) >= reward_dis_cut & pksetsall3(:,3)<125 & pksetsall3(:,27)<=30; % reasonable reward location and duration
ind_qualifyCenter= pksetsall3(:,28)<=30; % reasonable center duration
ind_qualifyLast = pksetsall3(:,43) > 0; % last arm exists
%% Shuffle-based Analysis (Next arm vs Shuffle comparison)

% Initialize shuffle result arrays (b=2, i=10, v=6, h=3)
mu_theta_sh = nan(2,10,6,3); err_theta_sh = nan(2,10,6,3); ns_theta_sh = nan(2,10,6,3); ps_theta_r_sh = nan(2,10,6,3); tstat_theta_sh = nan(2,10,6,3);
mu_none_sh = nan(2,10,6,3); err_none_sh = nan(2,10,6,3); ns_none_sh = nan(2,10,6,3); ps_none_r_sh = nan(2,10,6,3); tstat_none_sh = nan(2,10,6,3);
mu_ripple_sh = nan(2,10,6,3); err_ripple_sh = nan(2,10,6,3); ns_ripple_sh = nan(2,10,6,3); ps_ripple_r_sh = nan(2,10,6,3); tstat_ripple_sh = nan(2,10,6,3);
valid_pk_N_theta = nan(2,10,6,3); valid_pk_N_none = nan(2,10,6,3); valid_pk_N_ripple = nan(2,10,6,3);
% The same counts per session (for the Supplementary Fig. 8b Source Data).
valid_pk_N_theta_ses = nan(2,10,6,3,16); valid_pk_N_none_ses = nan(2,10,6,3,16); valid_pk_N_ripple_ses = nan(2,10,6,3,16);

% Per-draw values behind each bar (the t-test runs over the 500 draws), used for the
% violins and the Source Data. The shuffle comes from the cache (see "Statistics and
% reproducibility" in the README).
n_shuffle = size(deseq_theta_shuffle, 4);
a1_theta_sh = nan(2,10,6,3,n_shuffle); a1_none_sh = nan(2,10,6,3,n_shuffle); a1_ripple_sh = nan(2,10,6,3,n_shuffle);

% Column mapping: next=11, neighbor=23, last=10, unvisited=13, visited=14
pr = [11, 23, 10, 13, 14];

% Velocity group labels
hname_sh = {'Next', 'Neighbor', 'Last', 'Unvisited', 'Visited'};
mu_p = 0;  % baseline for t-test

for i = 1:10
    if i == 1 % correct forced visit
        indi = pksetsall3(:,7) > 0 & pksetsall3(:,7) <= 3 & pksetsall3(:,2)~=pksetsall3(:,43) ;
    elseif i == 2 % free visit
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3;
    elseif i == 3 % free visit correct
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7));
    elseif i == 4 % free visit CC
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) > 0;
    elseif i == 5 % free visit CE
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) < 0;
    elseif i == 6 % free visit error
        indi = pksetsall3(:,7) < -3;
    elseif i == 7 % free visit EC
        indi = pksetsall3(:,7) < -3 & pksetsall3(:,67) > 0;
    elseif i == 8 % free visit EE
        indi = pksetsall3(:,7) < -3 & pksetsall3(:,67) < 0;
    elseif i==9 % correct next free choice
        indi = (((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3) & pksetsall3(:,67) > 0;
    elseif i==10 % error next free choice
        indi = (((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3) & pksetsall3(:,67) < 0;
    end

    for b = 1:2
        if b == 1
            indb = ind_qualifyReward & ind_qualifyNext;
        else
            indb = ind_qualifyCenter & ind_qualifyNext;
        end

        for v = 1:6  % 6 behavior types
            for h = 1:3  % h: next, neighbor, last, unvisited, visited
                pr1 = pr(h);
                if h == 1
                    ind0 = indi & indb & pksetsall3(:,44) > 0; % next
                elseif h == 2
                    ind0 = indi & indb; % neighbor
                elseif h == 3
                    ind0 = indi & indb & pksetsall3(:,43) > 0; % last
                end

                % Theta shuffle analysis
                ind = ind0 & squeeze(deseq_thetaall(:, b, v, 35)) >= n_cutoff;
                valid_pk_N_theta(b, i, v, h) = sum(ind);
                valid_pk_N_theta_ses(b, i, v, h, :) = accumarray(pksetsall3(ind,45), 1, [16 1]);
                a = squeeze(deseq_thetaall(:, b, v, pr1)) - squeeze(deseq_theta_shuffle(:, b, v, :, h));
                a1 = mean(a(ind,:) > 0, 1) - mean(a(ind,:) < 0, 1);
                a1_theta_sh(b, i, v, h, :) = a1;
                ns_theta_sh(b, i, v, h) = sum(~isnan(a1));
                %fprintf('mean=%.4f std=%.4e n=%d\n', mean(a1), std(a1), sum(~isnan(a1)));
                [~, p_r, ~, stats] = ttest(a1, mu_p, 'Tail', 'right');
                ps_theta_r_sh(b, i, v, h) = p_r;
                tstat_theta_sh(b, i, v, h) = stats.tstat;
                mu_theta_sh(b, i, v, h) = mean(a1);
                err_theta_sh(b, i, v, h) = std(a1) .* (ns_theta_sh(b, i, v, h).^(-0.5));

                % None shuffle analysis
                ind = ind0 & squeeze(deseq_noneall(:, b, v, 35)) >= n_cutoff;
                valid_pk_N_none(b, i, v, h) = sum(ind);
                valid_pk_N_none_ses(b, i, v, h, :) = accumarray(pksetsall3(ind,45), 1, [16 1]);
                a = squeeze(deseq_noneall(:, b, v, pr1)) - squeeze(deseq_none_shuffle(:, b, v, :, h));
                a1 = mean(a(ind,:) > 0, 1) - mean(a(ind,:) < 0, 1);
                a1_none_sh(b, i, v, h, :) = a1;
                ns_none_sh(b, i, v, h) = sum(~isnan(a1));
                [~, p_r, ~, stats] = ttest(a1, mu_p, 'Tail', 'right');
                ps_none_r_sh(b, i, v, h) = p_r;
                tstat_none_sh(b, i, v, h) = stats.tstat;
                mu_none_sh(b, i, v, h) = mean(a1);
                err_none_sh(b, i, v, h) = std(a1) .* (ns_none_sh(b, i, v, h).^(-0.5));

                % Ripple shuffle analysis
                ind = ind0 & squeeze(deseq_rippleall(:, b, v, 35)) >= n_cutoff;
                valid_pk_N_ripple(b, i, v, h) = sum(ind);
                valid_pk_N_ripple_ses(b, i, v, h, :) = accumarray(pksetsall3(ind,45), 1, [16 1]);
                a = squeeze(deseq_rippleall(:, b, v, pr1)) - squeeze(deseq_ripple_shuffle(:, b, v, :, h));
                a1 = mean(a(ind,:) > 0, 1) - mean(a(ind,:) < 0, 1);
                a1_ripple_sh(b, i, v, h, :) = a1;
                ns_ripple_sh(b, i, v, h) = sum(~isnan(a1));
                [~, p_r, ~, stats] = ttest(a1, mu_p, 'Tail', 'right');
                ps_ripple_r_sh(b, i, v, h) = p_r;
                tstat_ripple_sh(b, i, v, h) = stats.tstat;
                mu_ripple_sh(b, i, v, h) = mean(a1);
                err_ripple_sh(b, i, v, h) = std(a1) .* (ns_ripple_sh(b, i, v, h).^(-0.5));
            end
        end
    end
end
    
    %% Create Shuffle-based Comparison Figure (Next arm prediction)
    % 2 x 2: theta at reward and theta at center (top), reward-only signals (bottom).
    % Behaviors: immobility & micromovements at reward, micromovements & running at
    % center (widen the *_v_sel below to plot other behaviors).
    h = 1; % next arm
    theta_v_sel_reward = [1 3];   % immobility, micromovements
    theta_v_sel_center = [3 6];   % micromovements, running
    none_v_sel   = [1 3];         % immobility, micromovements
    ripple_v_sel = [1 3];         % immobility, micromovements

    % One row per sub-axis (also used for the Source Data):
    % {title, column prefix, mean, err, p, per-draw, zone b, behavior selection}
    a4_axes = {
        'Theta at reward',            'theta_reward',          mu_theta_sh,  err_theta_sh,  ps_theta_r_sh,  a1_theta_sh,  1, theta_v_sel_reward;
        'Theta at center',            'theta_center',          mu_theta_sh,  err_theta_sh,  ps_theta_r_sh,  a1_theta_sh,  2, theta_v_sel_center;
        'SWR at reward',              'SWR_reward',            mu_ripple_sh, err_ripple_sh, ps_ripple_r_sh, a1_ripple_sh, 1, ripple_v_sel;
        'Non-Theta-Non-SWR at reward','nonThetaNonSWR_reward', mu_none_sh,   err_none_sh,   ps_none_r_sh,   a1_none_sh,   1, none_v_sel;
    };

    % 2 x 2 layout with a right margin for the legends.
    ax_outer = [0    0.5 0.42 0.5;
                0.42 0.5 0.42 0.5;
                0    0   0.42 0.5;
                0.42 0   0.42 0.5];
    hax = gobjects(1, size(a4_axes, 1));
    hlg = gobjects(0); lg_ax = [];

    figure('Name', ['Figure4a_',hname_sh{h}, '_Arm Prediction - ', mode_str], 'Position', [100 100 1050 800]);

    for ax = 1:size(a4_axes, 1)
        ttl = a4_axes{ax,1}; mu_arr = a4_axes{ax,3}; err_arr = a4_axes{ax,4};
        ps_arr = a4_axes{ax,5}; draw_arr = a4_axes{ax,6}; b = a4_axes{ax,7}; v_sel = a4_axes{ax,8};
        nv = numel(v_sel);
        ni = numel(i_sel);

        hax(ax) = subplot(2, 2, ax); hold on;
        mu_data  = nan(nv, ni);
        err_data = nan(nv, ni);
        ps_data  = nan(nv, ni);
        draws    = nan(nv, ni, n_shuffle);
        for ci = 1:nv
            for ii = 1:ni
                mu_data(ci, ii)  = mu_arr(b, i_sel(ii), v_sel(ci), h);
                err_data(ci, ii) = err_arr(b, i_sel(ii), v_sel(ci), h);
                ps_data(ci, ii)  = ps_arr(b, i_sel(ii), v_sel(ci), h);
                draws(ci, ii, :) = reshape(draw_arr(b, i_sel(ii), v_sel(ci), h, :), 1, 1, []);
            end
        end
        % Bars are drawn only to get each violin's position and width, then deleted.
        ba = bar(1:nv, mu_data);
        xpos = vertcat(ba.XEndPoints);                                % condition x behavior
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
                    ttl, behavior_type{v_sel(ci)}, iname{i_sel(ii)});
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
        ylabel({['P(' lower(hname_sh{h}) ' > shuffle) -'], ['P(' lower(hname_sh{h}) ' < shuffle)']});
        if mod(ax, 2) == 0; hlg(end+1) = legend(hv, iname(i_sel)); lg_ax(end+1) = ax; end
    end

    set(gcf, 'color', 'w');
    set(findobj(gcf, 'type', 'axes'), 'FontSize', 15);
    for ax = 1:numel(hax); hax(ax).OuterPosition = ax_outer(ax, :); end
    % Place each legend to the right of its axes.
    drawnow;
    for k = 1:numel(hlg)
        p = hax(lg_ax(k)).Position;
        hlg(k).Position(1:2) = [p(1) + p(3) + 0.01, p(2) + p(4) - hlg(k).Position(4)];
    end
    save_figure(['figure4a_shuffle_next_arm_violin' save_suffix]);

    %% Source Data: Figure 4a
    % One row per shuffle draw; columns by sub-axis, trial condition and behavior
    % (next arm only).
    assert(history_dependent == 1, ...
        'Figure 4a is published from history-dependent decoding; cache says %d.', history_dependent);
    assert(isequal(i_sel(:)', [1 4 5]), ...
        'Figure 4a Source Data expects i_sel = [1 4 5]; got [%s].', num2str(i_sel));
    beh_tags = behavior_labels('tags');
    cond_tags = {'Forced', 'Next_Correct', 'Next_Error'};   % iname([1 4 5]), manuscript wording
    T4a = table((1:n_shuffle)', 'VariableNames', {'shuffle_draw'});
    for ax = 1:size(a4_axes, 1)
        prefix = a4_axes{ax,2}; a1_arr = a4_axes{ax,6};
        b = a4_axes{ax,7}; v_sel = a4_axes{ax,8};
        for ci = 1:numel(v_sel)
            for k = 1:numel(i_sel)
                T4a.([prefix '_' beh_tags{v_sel(ci)} '_' cond_tags{k}]) = ...
                    squeeze(a1_arr(b, i_sel(k), v_sel(ci), h, :));
            end
        end
    end
    source_data_write('4a', T4a);
%-------------------------------------------------------------------------------------------------------------------------------------
 %% Session-level percent of time computation
n_sessions = 16;
ses_pct_theta = nan(2, 10, 6, n_sessions);  % (b, i, v, session)
ses_pct_none = nan(2, 10, 6, n_sessions);
ses_pct_ripple = nan(2, 10, 6, n_sessions);
ses_cnt_theta = nan(2, 10, 6, n_sessions);  % decoding window count (col 35)
ses_cnt_none = nan(2, 10, 6, n_sessions);
ses_cnt_ripple = nan(2, 10, 6, n_sessions);
metric_names = {'Total pos time (s)', 'Theta duration (s)', 'Ripple count', 'Ripple duration (s)', 'None duration (s)'};
ses_pk_behave = nan(2, 10, 6, 5, n_sessions);  % (b, i, v, metric, session)

for i = 1:10
    if i == 1 % correct forced visit
        indi = pksetsall3(:,7) > 0 & pksetsall3(:,7) <= 3 & pksetsall3(:,2)~=pksetsall3(:,43) ;
    elseif i == 2 % free visit
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3;
    elseif i == 3 % free visit correct
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7));
    elseif i == 4 % free visit CC
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) > 0;
    elseif i == 5 % free visit CE
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) < 0;
    elseif i == 6 % free visit error
        indi = pksetsall3(:,7) < -3;
    elseif i == 7 % free visit EC
        indi = pksetsall3(:,7) < -3 & pksetsall3(:,67) > 0;
    elseif i == 8 % free visit EE
        indi = pksetsall3(:,7) < -3 & pksetsall3(:,67) < 0;
    elseif i==9 % correct next free choice
        indi = (((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3) & pksetsall3(:,67) > 0;
    elseif i==10 % error next free choice
        indi = (((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3) & pksetsall3(:,67) < 0;
    end

    for b = 1:2
        if b == 1
            indb =  ind_qualifyReward & ind_qualifyNext;
        else
            indb = ind_qualifyCenter & ind_qualifyNext;
        end

        for v = 1:6
            for sn = 1:n_sessions
                ind_ses = indi & indb & pksetsall3(:,45) == sn;

                % Percent of time from pk_behaveall; metrics are LFP samples (625 Hz), mutually exclusive
                total_time = pk_behaveall(ind_ses, b, v, 1);  % m=1: total LFP time
                theta_dur = pk_behaveall(ind_ses, b, v, 2);   % m=2: theta LFP time (excl. ripple)
                ripple_dur = pk_behaveall(ind_ses, b, v, 4);  % m=4: ripple LFP time
                none_dur = pk_behaveall(ind_ses, b, v, 5);    % m=5: none LFP time (excl. ripple & theta)

                % Percentages (states are mutually exclusive)
                theta_pct = 100 * theta_dur ./ total_time;
                theta_pct(~isfinite(theta_pct) | total_time == 0) = NaN;
                if any(isfinite(theta_pct)); ses_pct_theta(b, i, v, sn) = nanmean(theta_pct); end

                none_pct = 100 * none_dur ./ total_time;
                none_pct(~isfinite(none_pct) | total_time == 0) = NaN;
                if any(isfinite(none_pct)); ses_pct_none(b, i, v, sn) = nanmean(none_pct); end

                ripple_pct = 100 * ripple_dur ./ total_time;
                ripple_pct(~isfinite(ripple_pct) | total_time == 0) = NaN;
                if any(isfinite(ripple_pct)); ses_pct_ripple(b, i, v, sn) = nanmean(ripple_pct); end

                % Window counts still from deseq_*all
                a = squeeze(deseq_thetaall(:, b, v, 35));
                a1 = a(ind_ses & isfinite(a));
                if ~isempty(a1); ses_cnt_theta(b, i, v, sn) = nanmean(a1); end

                a = squeeze(deseq_noneall(:, b, v, 35));
                a1 = a(ind_ses & isfinite(a));
                if ~isempty(a1); ses_cnt_none(b, i, v, sn) = nanmean(a1); end

                a = squeeze(deseq_rippleall(:, b, v, 35));
                a1 = a(ind_ses & isfinite(a));
                if ~isempty(a1); ses_cnt_ripple(b, i, v, sn) = nanmean(a1); end

                for m = 1:5
                    a = pk_behaveall(ind_ses, b, v, m);
                    if any(isfinite(a))
                        ses_pk_behave(b, i, v, m, sn) = nanmean(a);
                    end
                end
            end
        end
    end
end

%% Create summary figures - Percent of Time Analysis (session-level)
% 1x3 subplots: Theta/None/Ripple; b=1 (Reward) & b=2 (Center) on same x-axis
i_sel =[1, 4, 5];
n_cond = length(i_sel);
iname_sel = iname(i_sel);
x_combined = [1:6, 8:13];  % gap at position 7
n1_jitter = 0.03;
signal_names_pct = {'Theta', 'None', 'Ripple'};

figure('Name', ['SupplementaryFig_8_Percent of Time & Window Count (session) - ' mode_str], 'Position', [100 100 1800 900]);

% Tight subplot positions for 2x3 layout
fig2_left = 0.06; fig2_right = 0.02; fig2_hgap = 0.03;
fig2_bot = 0.12; fig2_top = 0.08; fig2_vgap = 0.10;
fig2_w = (1 - fig2_left - fig2_right - 2*fig2_hgap) / 3;
fig2_h = (1 - fig2_bot - fig2_top - fig2_vgap) / 2;
fig2_x = fig2_left + (0:2) * (fig2_w + fig2_hgap);
fig2_y = [fig2_bot + fig2_h + fig2_vgap, fig2_bot];

ses_pct_all = {ses_pct_theta, ses_pct_none, ses_pct_ripple};
for sg = 1:3
    axes('Position', [fig2_x(sg) fig2_y(1) fig2_w fig2_h]);
    hold on;

    data_mu = nan(n_cond, 12);
    data_err = nan(n_cond, 12);
    for b = 1:2
        for k = 1:n_cond
            ii = i_sel(k);
            for v = 1:6
                col = (b-1)*6 + v;
                vals = squeeze(ses_pct_all{sg}(b, ii, v, :));
                data_mu(k, col) = nanmean(vals);
                data_err(k, col) = nanstd(vals) / sqrt(max(1, sum(~isnan(vals))));
            end
        end
    end

    ba = bar(x_combined, data_mu', 'FaceAlpha', 0.6, 'EdgeColor', [0 0 0], 'LineWidth', 1);
    for k = 1:n_cond
        ba(k).FaceColor = matlab_colors(k, :);
        xpos_all = ba(k).XEndPoints;
        errorbar(xpos_all, data_mu(k, :), data_err(k, :), 'k.', 'LineWidth', errbar_width);
        for b = 1:2
            ii = i_sel(k);
            for v = 1:6
                col = (b-1)*6 + v;
                vals = squeeze(ses_pct_all{sg}(b, ii, v, :));
                plot(xpos_all(col)*ones(n_sessions,1) + n1_jitter*randn(n_sessions,1), vals, '.', 'Color', [0.3 0.3 0.3], 'MarkerSize', 6, 'HandleVisibility', 'off');
            end
        end
    end

    xticks(x_combined);
    xticklabels([behavior_type, behavior_type]);
    xtickangle(45);
    title(signal_names_pct{sg});
    if sg == 1; ylabel('Percent of time'); end
    ylim([0, inf]);

    % Add group separator and labels
    yl = ylim;
    plot([7 7], yl, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
    text(3.5, yl(2)*0.95, 'Reward', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
    text(10.5, yl(2)*0.95, 'Center', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
end

%% Decoding Window Count (col 35) - session-level (row 2 of same figure)

ses_cnt_all = {ses_cnt_theta, ses_cnt_none, ses_cnt_ripple};
for sg = 1:3
    axes('Position', [fig2_x(sg) fig2_y(2) fig2_w fig2_h]);
    hold on;

    data_mu = nan(n_cond, 12);
    data_err = nan(n_cond, 12);
    for b = 1:2
        for k = 1:n_cond
            ii = i_sel(k);
            for v = 1:6
                col = (b-1)*6 + v;
                vals = squeeze(ses_cnt_all{sg}(b, ii, v, :));
                data_mu(k, col) = nanmean(vals);
                data_err(k, col) = nanstd(vals) / sqrt(max(1, sum(~isnan(vals))));
            end
        end
    end

    ba = bar(x_combined, data_mu', 'FaceAlpha', 0.6, 'EdgeColor', [0 0 0], 'LineWidth', 1);
    for k = 1:n_cond
        ba(k).FaceColor = matlab_colors(k, :);
        xpos_all = ba(k).XEndPoints;
        errorbar(xpos_all, data_mu(k, :), data_err(k, :), 'k.', 'LineWidth', errbar_width);
        for b = 1:2
            ii = i_sel(k);
            for v = 1:6
                col = (b-1)*6 + v;
                vals = squeeze(ses_cnt_all{sg}(b, ii, v, :));
                plot(xpos_all(col)*ones(n_sessions,1) + n1_jitter*randn(n_sessions,1), vals, '.', 'Color', [0.3 0.3 0.3], 'MarkerSize', 6, 'HandleVisibility', 'off');
            end
        end
    end

    xticks(x_combined);
    xticklabels([behavior_type, behavior_type]);
    xtickangle(45);
    title(signal_names_pct{sg});
    if sg == 1; ylabel('Decoding window N (session mean)'); end
    if sg == 3; legend(iname_sel, 'Location', 'best'); end
    ylim([0, inf]);

    % Add red dashed line at y=10
    yline(n_cutoff, 'r--', 'LineWidth', 1, 'HandleVisibility', 'off');

    % Add group separator and labels
    yl = ylim;
    plot([7 7], yl, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
    text(3.5, yl(2)*0.95, 'Reward', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
    text(10.5, yl(2)*0.95, 'Center', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
end

sgtitle(['Percent of Time & Window Count (session-level) - ' mode_str]);
set(gcf, 'color', 'w');
set(findobj(gcf, 'type', 'axes'), 'FontSize', 15);
save_figure(['SupplementaryFig_8_pct_time_window_count' save_suffix]);

%% pk_behave figure: 1x4 subplots; b=1 & b=2 on same x-axis
% Metrics shown: 1=total_pos_time, 2=theta_duration, 4=ripple_duration, 5=none_duration (skip 3=ripple_count)
metric_sel = [1, 2, 4, 5];  % skip metric 3 (ripple count)
metric_names_sel = metric_names(metric_sel);

figure('Name', ['SupplementaryFig_8_pk_behave & Valid Visit Count (session) - ' mode_str], 'Position', [100 100 1800 900]);

% Tight subplot positions for 2x4 layout
fig3_left = 0.05; fig3_right = 0.02; fig3_hgap = 0.03;
fig3_bot = 0.12; fig3_top = 0.08; fig3_vgap = 0.10;
fig3_w = (1 - fig3_left - fig3_right - 3*fig3_hgap) / 4;
fig3_h = (1 - fig3_bot - fig3_top - fig3_vgap) / 2;
fig3_x = fig3_left + (0:3) * (fig3_w + fig3_hgap);
fig3_y = [fig3_bot + fig3_h + fig3_vgap, fig3_bot];

for mi = 1:4
    m = metric_sel(mi);
    axes('Position', [fig3_x(mi) fig3_y(1) fig3_w fig3_h]);
    hold on;

    data_mu = nan(n_cond, 12);
    data_err = nan(n_cond, 12);
    for b = 1:2
        for k = 1:n_cond
            ii = i_sel(k);
            for v = 1:6
                col = (b-1)*6 + v;
                vals = squeeze(ses_pk_behave(b, ii, v, m, :));
                data_mu(k, col) = nanmean(vals);
                data_err(k, col) = nanstd(vals) / sqrt(max(1, sum(~isnan(vals))));
            end
        end
    end

    ba = bar(x_combined, data_mu', 'FaceAlpha', 0.6, 'EdgeColor', [0 0 0], 'LineWidth', 1);
    for k = 1:n_cond
        ba(k).FaceColor = matlab_colors(k, :);
        xpos_all = ba(k).XEndPoints;
        errorbar(xpos_all, data_mu(k, :), data_err(k, :), 'k.', 'LineWidth', errbar_width);
        for b = 1:2
            ii = i_sel(k);
            for v = 1:6
                col = (b-1)*6 + v;
                vals = squeeze(ses_pk_behave(b, ii, v, m, :));
                plot(xpos_all(col)*ones(n_sessions,1) + n1_jitter*randn(n_sessions,1), vals, '.', 'Color', [0.3 0.3 0.3], 'MarkerSize', 6, 'HandleVisibility', 'off');
            end
        end
    end

    xticks(x_combined);
    xticklabels([behavior_type, behavior_type]);
    xtickangle(45);
    ylim([0, inf]);
    title(metric_names_sel{mi});
    if mi == 1; ylabel('Value'); end

    % Add group separator and labels
    yl = ylim;
    plot([7 7], yl, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
    text(3.5, yl(2)*0.95, 'Reward', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
    text(10.5, yl(2)*0.95, 'Center', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
end

%% Valid visit count (valid_pk_N): row 2, 1x3 subplots for Theta/None/Ripple
% Dimensions: valid_pk_N_*(b, i, v, h); plot h=1 (next arm)
h = 1;

valid_pk_all = {valid_pk_N_theta, valid_pk_N_none, valid_pk_N_ripple};
for sg = 1:3
    axes('Position', [fig3_x(sg) fig3_y(2) fig3_w fig3_h]);
    hold on;

    data_mu = nan(n_cond, 12);
    for b = 1:2
        for k = 1:n_cond
            ii = i_sel(k);
            for v = 1:6
                col = (b-1)*6 + v;
                data_mu(k, col) = valid_pk_all{sg}(b, ii, v, h);
            end
        end
    end

    ba = bar(x_combined, data_mu', 'FaceAlpha', 0.6, 'EdgeColor', [0 0 0], 'LineWidth', 1);
    for k = 1:n_cond
        ba(k).FaceColor = matlab_colors(k, :);
    end

    xticks(x_combined);
    xticklabels([behavior_type, behavior_type]);
    xtickangle(45);
    title(signal_names_pct{sg});
    if sg == 1; ylabel(['Valid N (' hname_sh{h} ')']); end
    if sg == 3; legend(iname_sel, 'Location', 'best'); end
    ylim([0, inf]);

    % Add n_cutoff reference line and group separator
    yl = ylim;
    plot([7 7], yl, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
    text(3.5, yl(2)*0.95, 'Reward', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
    text(10.5, yl(2)*0.95, 'Center', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
end

sgtitle(['pk\_behave & Valid Visit Count - ' hname_sh{h} ' - ' mode_str]);
set(gcf, 'color', 'w');
set(findobj(gcf, 'type', 'axes'), 'FontSize', 15);
save_figure(['SupplementaryFig_8_pk_behave_valid_count' save_suffix]);

%% Source Data: Supplementary Fig. 8a and 8b
% 8a: top row of the pk_behave figure. 8b: the percent-of-time / window-count figure
% and the bottom row of the pk_behave figure. Rows: session x trial condition x zone
% x behavior.
assert(history_dependent == 1, ...
    'Supplementary Fig. 8 is published from history-dependent decoding; cache says %d.', history_dependent);
assert(isequal(i_sel(:)', [1 4 5]) && isequal(metric_sel, [1 2 4 5]) && h == 1, ...
    'Supplementary Fig. 8 Source Data expects i_sel = [1 4 5], metric_sel = [1 2 4 5] and h = 1.');
cond_print = {'Forced phase', 'Next Correct', 'Next Error'};   % legend labels, iname([1 4 5])
zone_tags = lower(bname);
keys15 = table(repelem((1:n_sessions)', n_cond*2*6, 1), ...
               repmat(repelem(cond_print(:), 2*6, 1), n_sessions, 1), ...
               repmat(repelem(zone_tags(:), 6, 1), n_sessions*n_cond, 1), ...
               repmat(behavior_type(:), n_sessions*n_cond*2, 1), ...
               'VariableNames', {'session', 'trial_condition', 'zone', 'behavior'});
% (b, i, v, session) -> one column in key order: behavior fastest, then zone,
% condition, session.
flat15 = @(X) reshape(permute(X(:, i_sel, :, :), [3 1 2 4]), [], 1);
per_ses = @(X) reshape(X, 2, 10, 6, n_sessions);

T15a = keys15;
dur_tags = {'total_duration_s', 'theta_duration_s', 'SWR_duration_s', 'nonThetaNonSWR_duration_s'};
for mi = 1:numel(metric_sel)
    T15a.(dur_tags{mi}) = flat15(per_ses(ses_pk_behave(:, :, :, metric_sel(mi), :)));
end
source_data_write('Supp8a', T15a);

T15b = keys15;
sig_tags = {'theta', 'nonThetaNonSWR', 'SWR'};   % signal_names_pct: Theta / None / Ripple
for sg = 1:3
    T15b.(['pct_time_' sig_tags{sg}]) = flat15(ses_pct_all{sg});
end
for sg = 1:3
    T15b.(['decoding_windows_' sig_tags{sg}]) = flat15(ses_cnt_all{sg});
end
valid_pk_ses_all = {valid_pk_N_theta_ses, valid_pk_N_none_ses, valid_pk_N_ripple_ses};
for sg = 1:3
    cnt = per_ses(valid_pk_ses_all{sg}(:, :, :, h, :));
    assert(isequal(sum(cnt, 4), valid_pk_all{sg}(:, :, :, h)), ...
        'Per-session %s visit counts do not sum to the drawn bars.', sig_tags{sg});
    T15b.(['qualified_visits_' sig_tags{sg}]) = flat15(cnt);
end
source_data_write('Supp8b', T15b);

%% Reward-Center Correlation Analysis (Theta only, 5 arm types)
% All arm types: P(selected arm) - mean(P(6 other arms excl. selected & current))
% Neighbor/Unvisited/Visited: randomly select one arm per visit
% Reward (b=1): weighted mean of v=1 & v=3
% Center (b=2): weighted mean of v=3 & v=6
disp('Computing reward-center correlation (Theta, 5 arm types)...');

n_cutoff_corr = 5;
binum = 20;
arm_names = {'Next', 'Last', 'Neighbor', 'Unvisited', 'Visited'};
n_arm_types = 5;
% Figure 4b shows the next arm only; the other four arm types are controls.
at_pub = 1;

% Arm IDs
nextarmid = pksetsall3(:, 44);   % next arm
currarmid = pksetsall3(:, 2);    % current arm (arm just left at center)
lastarmid = pksetsall3(:, 43);   % last arm

n_vis = size(deseq_thetaall, 1);

% Compute per-visit metric for all arm types and (b, v)
% Arm probabilities in deseq_thetaall(:, b, v, 2:9) for arms 1-8
metric_all = nan(n_vis, 2, 6, n_arm_types);  % (visit, b, v, arm_type)
valid_arm = nextarmid > 0 & nextarmid <= 8 & currarmid > 0 & currarmid <= 8 & nextarmid ~= currarmid;

% Pre-compute random arm selections (one per visit, consistent across b,v)
% Random arm choices for the neighbor / unvisited / visited controls (unseeded).
rng('shuffle');

% Neighbor: randomly select one of 2 adjacent arms on the circular 8-arm maze
rand_neighbor_id = nan(n_vis, 1);
for ii = find(valid_arm)'
    neighbors = [mod(currarmid(ii) - 2, 8) + 1, mod(currarmid(ii), 8) + 1];
    rand_neighbor_id(ii) = neighbors(randi(2));
end

% Unvisited/Visited: group by session (col 45) + trial (col 1) to reconstruct visit history
rand_unvisited_id = nan(n_vis, 1);
rand_visited_id = nan(n_vis, 1);
session_ids = pksetsall3(:, 45);
trial_ids = pksetsall3(:, 1);
% Create unique session-trial key
sess_trial_key = session_ids * 1e6 + trial_ids;
unique_keys = unique(sess_trial_key);
for t = 1:length(unique_keys)
    trial_idx = find(sess_trial_key == unique_keys(t));
    trial_arms = round(pksetsall3(trial_idx, 2));
    for k = 1:length(trial_idx)
        ii = trial_idx(k);
        if ~valid_arm(ii), continue; end
        curr = currarmid(ii);
        % Unvisited: arms not visited up to and including current visit
        visited_so_far = trial_arms(1:k);
        unvisited = setdiff(1:8, visited_so_far);
        if ~isempty(unvisited)
            rand_unvisited_id(ii) = unvisited(randi(length(unvisited)));
        end
        % Visited: previously visited arms excluding current arm
        if k > 1
            prev_arms = unique(trial_arms(1:k-1));
            prev_arms = prev_arms(prev_arms ~= curr);
            if ~isempty(prev_arms)
                rand_visited_id(ii) = prev_arms(randi(length(prev_arms)));
            end
        end
    end
end

for b = 1:2
    for v = 1:6
        all_arms = squeeze(deseq_thetaall(:, b, v, 2:9));  % n_vis x 8
        p_next = nan(n_vis, 1);
        p_curr = nan(n_vis, 1);
        p_last = nan(n_vis, 1);
        p_rand_neighbor = nan(n_vis, 1);
        p_rand_unvisited = nan(n_vis, 1);
        p_rand_visited = nan(n_vis, 1);
        for ii = find(valid_arm)'
            p_next(ii) = all_arms(ii, nextarmid(ii));
            p_curr(ii) = all_arms(ii, currarmid(ii));
            if lastarmid(ii) > 0 && lastarmid(ii) <= 8
                p_last(ii) = all_arms(ii, lastarmid(ii));
            end
            if ~isnan(rand_neighbor_id(ii))
                p_rand_neighbor(ii) = all_arms(ii, rand_neighbor_id(ii));
            end
            if ~isnan(rand_unvisited_id(ii))
                p_rand_unvisited(ii) = all_arms(ii, rand_unvisited_id(ii));
            end
            if ~isnan(rand_visited_id(ii))
                p_rand_visited(ii) = all_arms(ii, rand_visited_id(ii));
            end
        end

        % Next: P(next) - mean(P(6 arms excl. next & current))
        p_remote_mean = (sum(all_arms, 2) - p_next - p_curr) / 6;
        metric_all(:, b, v, 1) = p_next - p_remote_mean;

        % Last: P(last) - mean(P(6 arms excl. last & current))
        p_last_remote_mean = (sum(all_arms, 2) - p_last - p_curr) / 6;
        metric_all(:, b, v, 2) = p_last - p_last_remote_mean;

        % Neighbor: P(rand_neighbor) - mean(P(6 arms excl. rand_neighbor & current))
        p_neighbor_remote_mean = (sum(all_arms, 2) - p_rand_neighbor - p_curr) / 6;
        metric_all(:, b, v, 3) = p_rand_neighbor - p_neighbor_remote_mean;

        % Unvisited: P(rand_unvisited) - mean(P(6 arms excl. rand_unvisited & current))
        p_unvisited_remote_mean = (sum(all_arms, 2) - p_rand_unvisited - p_curr) / 6;
        metric_all(:, b, v, 4) = p_rand_unvisited - p_unvisited_remote_mean;

        % Visited: P(rand_visited) - mean(P(6 arms excl. rand_visited & current))
        p_visited_remote_mean = (sum(all_arms, 2) - p_rand_visited - p_curr) / 6;
        metric_all(:, b, v, 5) = p_rand_visited - p_visited_remote_mean;
    end
end

% Weighted means per arm type: Reward (b=1) = v1 & v3, Center (b=2) = v3 & v6
metric_wm_all = nan(n_vis, 2, n_arm_types);
wm_total_all = nan(n_vis, 2, n_arm_types);

% Base weights (before NaN masking)
w1r = squeeze(deseq_thetaall(:, 1, 1, 35)); w1r(isnan(w1r)) = 0;
w3r = squeeze(deseq_thetaall(:, 1, 3, 35)); w3r(isnan(w3r)) = 0;
w3c = squeeze(deseq_thetaall(:, 2, 3, 35)); w3c(isnan(w3c)) = 0;
w6c = squeeze(deseq_thetaall(:, 2, 6, 35)); w6c(isnan(w6c)) = 0;

for at = 1:n_arm_types
    % b=1 (Reward): weighted v=1 & v=3
    m1 = metric_all(:, 1, 1, at); m3 = metric_all(:, 1, 3, at);
    ew1 = w1r; ew3 = w3r;
    ew1(isnan(m1)) = 0; m1(isnan(m1)) = 0;
    ew3(isnan(m3)) = 0; m3(isnan(m3)) = 0;
    ew_sum = ew1 + ew3;
    wm_total_all(:, 1, at) = ew_sum;
    ew_sum(ew_sum == 0) = NaN;
    metric_wm_all(:, 1, at) = (m1 .* ew1 + m3 .* ew3) ./ ew_sum;

    % b=2 (Center): weighted v=3 & v=6
    m3v = metric_all(:, 2, 3, at); m6v = metric_all(:, 2, 6, at);
    ew3 = w3c; ew6 = w6c;
    ew3(isnan(m3v)) = 0; m3v(isnan(m3v)) = 0;
    ew6(isnan(m6v)) = 0; m6v(isnan(m6v)) = 0;
    ew_sum = ew3 + ew6;
    wm_total_all(:, 2, at) = ew_sum;
    ew_sum(ew_sum == 0) = NaN;
    metric_wm_all(:, 2, at) = (m3v .* ew3 + m6v .* ew6) ./ ew_sum;
end

% Trial groups: Forced & Correct free
indi_forced = pksetsall3(:,7) > 0 & pksetsall3(:,7) <= 3 & pksetsall3(:,2)~=pksetsall3(:,43);
indi_corrfree = (pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7);
corr_groups = {indi_forced, indi_corrfree};
corr_group_names = {'Forced', 'Correct free'};
corr_group_tags = {'Forced', 'Choice_correct'};   % as shown on the panel

% Density scatter, one column per plotted arm type: row 1 = Forced, row 2 = Correct free
figure('Name', ['Figure_4b_Reward-Center Corr (Theta, ' strjoin(arm_names(at_pub), '/') ') - ' mode_str], ...
    'Position', [100 100 100+350*numel(at_pub) 700]);
ds_nbins = 50; ds_ms = 10;
sd4b_rows = cell(1, 2);   % plotted row mask per trial group, for the Source Data below

for ti = 1:2
    indi = corr_groups{ti};
    for ai = 1:numel(at_pub)
        at = at_pub(ai);
        subplot(2, numel(at_pub), (ti-1)*numel(at_pub) + ai); hold on;

        if at == 2  % Last arm: use ind_qualifyLast instead of ind_qualifyNext
            ind0 = indi & ind_qualifyReward & ind_qualifyCenter & ind_qualifyLast;
        else
            ind0 = indi & ind_qualifyReward & ind_qualifyCenter & ind_qualifyNext;
        end
        ind = ind0 & wm_total_all(:, 1, at) >= n_cutoff_corr & wm_total_all(:, 2, at) >= n_cutoff_corr;
        % ind: the plotted points (also used for the Source Data).
        ind = ind & all(isfinite([metric_wm_all(:, 1, at), metric_wm_all(:, 2, at)]), 2);
        if at == 1; sd4b_rows{ti} = ind; end

        a = [metric_wm_all(ind, 1, at), metric_wm_all(ind, 2, at)];
        nn = size(a, 1);

        if nn >= 3
            [rh_val, pv] = corr(a(:, 1), a(:, 2), 'type', 'Spearman');
        else
            rh_val = NaN; pv = NaN;
        end

        if nn > 0
            density_scatter(a(:, 1), a(:, 2), ds_nbins, ds_ms);
            colorbar off;
        end

        title({[corr_group_names{ti} ' - ' arm_names{at}], ...
            ['R=' num2str(rh_val, '%.2f') ' P=' num2str(pv, '%.2e') ' N=' num2str(nn)]});
        xlabel([arm_names{at} ' at Reward']);
        if ai == 1; ylabel('Metric at Center'); end
    end
end

set(gcf, 'color', 'w');
set(findobj(gcf, 'type', 'axes'), 'FontSize', 12);
save_figure(['Figure4b_reward_center_corr' save_suffix]);

%% Source Data: Figure 4b
% One row per plotted point (visit); trial_group: forced or correct free.
assert(history_dependent == 1, ...
    'Figure 4b is published from history-dependent decoding; cache says %d.', history_dependent);
assert(isequal(at_pub, 1), ...
    'Figure 4b Source Data covers the Next arm type only; at_pub is [%s].', num2str(at_pub));
% Session, trial and visit (pksetsall3(:,31)) identify each row.
T4b = table();
for ti = 1:2
    ind = sd4b_rows{ti};
    T4b = [T4b; table(pksetsall3(ind, 45), pksetsall3(ind, 1), pksetsall3(ind, 31), ...
        repmat(corr_group_tags(ti), sum(ind), 1), ...
        metric_wm_all(ind, 1, at_pub), metric_wm_all(ind, 2, at_pub), ...
        'VariableNames', {'session', 'trial', 'visit', 'trial_group', ...
                          'next_minus_others_reward', 'next_minus_others_center'})]; %#ok<AGROW>
end
source_data_write('4b', T4b);

Nn=[];
for i = 1:10
    if i == 1 % correct forced visit
        indi = pksetsall3(:,7) > 0 & pksetsall3(:,7) <= 3 & pksetsall3(:,2)~=pksetsall3(:,43) ;
    elseif i == 2 % free visit
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3;
    elseif i == 3 % free visit correct
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7));
    elseif i == 4 % free visit CC
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) > 0;
    elseif i == 5 % free visit CE
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) < 0;
    elseif i == 6 % free visit error
        indi = pksetsall3(:,7) < -3;
    elseif i == 7 % free visit EC
        indi = pksetsall3(:,7) < -3 & pksetsall3(:,67) > 0;
    elseif i == 8 % free visit EE
        indi = pksetsall3(:,7) < -3 & pksetsall3(:,67) < 0;
    elseif i==9 % correct next free choice
        indi = (((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3) & pksetsall3(:,67) > 0;
    elseif i==10 % error next free choice
        indi = (((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) | pksetsall3(:,7) < -3) & pksetsall3(:,67) < 0;
    end

    for b = 1:2
        if b == 1
            indb = ind_qualifyReward & ind_qualifyNext;
        else
            indb = ind_qualifyCenter & ind_qualifyNext;
        end
        Nn(i,b)=sum(indi & indb);
    end
end
