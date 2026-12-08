% generate_Figure_3.m
% -----------------------------------------------------------------------------
% Figure 3b, d, e, g, h: theta sequences by behavior and maze zone (history-dependent
% decoder; Supplementary Fig. 7 shows the memoryless decoder).
%   Window 1: decoded maze distance by behavior at reward, center and on the arms,
%             with one-way ANOVA and immobility-vs-other signed-rank tests (3g, 3h).
%   Window 2: theta-sequence heatmaps with LFP, spikes and minimum-density phase
%             (3b, 3d, 3e).
%
% Inputs: Figure_3_2026_review_data_ThetaSeq_Quant_hd1_meanseqtype<mst>_v2 and
%   Figure_3_2026_review_data_hd_1_v2 (from theta_sequence_analysis), SessionSet16.
% Output: two figures and Source Data for Figure 3b, d, e, g, h.
% Requires: Statistics and Image Processing toolboxes.
% -----------------------------------------------------------------------------
%% Session-based theta sequence quantification
clear all; close all;

%% Section 1: Setup
paths = setup_paths();
homedir = paths.session_index_dir;
cd(homedir); load('SessionSet16');
datadir = paths.processed_data_dir;

history_dependent = 1;   % the published decoder; not a knob here
mean_seq_type=1;
assert(history_dependent == 1, 'generate_Figure_3 is the hd=1 render; hd=0 is generate_SupplementaryFig_7.');

cd(datadir);
load(['Figure_3_2026_review_data_ThetaSeq_Quant_hd', num2str(history_dependent),'_meanseqtype',num2str(mean_seq_type), '_v2.mat']);
load(['Figure_3_2026_review_data_hd_',num2str(history_dependent),'_v2']);
% Define behavior colors (7 types including unlabeled)
plotcolors = [1.00 0.00 0.00;   % 1 immobility - red
                   0.71 0.06 1.00;   % 2 rear - purple
                   0.84 0.61 1.00;   % 3 micromov - light purple
                   0.69 0.74 1.00;   % 4 head scan - light blue
                   0.68 1.00 0.96;   % 5 turn - cyan
                   0.17 0.30 1.00;   % 6 run - blue
                   0.05 0.15 0.50];     % 7 unlabeled - gray
bname={'reward','center','in','out'};
behavior_type=[behavior_labels(), {'running outbound'}];
behavior_type{6}='running inbound';   % reward visits split running by direction
behavior_type_center=behavior_labels(); % v=6 is running, no v=7

% Decoded distance on the maze (thetacycle_distance_deseq, columns 27:51)
figure; pn1=2; pn2=3;
x_vals = 5:10:245;
anova_meandis_F   = nan(2,1);
anova_meandis_df1 = nan(2,1);
anova_meandis_df2 = nan(2,1);
anova_meandis_p   = nan(2,1);
pw_meandis_p = nan(2, 7);  % b x v_o (v_o=2:7)
pw_meandis_W = nan(2, 7);
for b=1:2
    meandis2=[];
    h_plots = gobjects(1,7);
    v_max = 7;
    if b==2, v_max = 6; end
    md_all = []; md_grp = [];
    md_sess = nan(16, v_max);

    for v=1:v_max
        subplot(pn1,pn2,b); hold on;
        data_dist = squeeze(thetacycle_distance_deseq(:,b,v,27:51));
        y_mean = nanmean(data_dist, 1);
        y_sem  = nanstd(data_dist, 0, 1) ./ sqrt(sum(~isnan(data_dist), 1));

        h_plots(v) = plot(x_vals, y_mean, '-', 'Color', plotcolors(v,:));
        fill([x_vals, fliplr(x_vals)], [y_mean-y_sem, fliplr(y_mean+y_sem)], plotcolors(v,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');

        meandis = sum(data_dist .* x_vals, 2);
        meandis2(v) = nanmean(meandis);
        md_sess(:, v) = meandis;
        vv = meandis(~isnan(meandis));
        md_all = [md_all; vv];
        md_grp = [md_grp; v*ones(length(vv),1)];

        subplot(pn1,pn2,4); hold on;
        plot((b-1)*8+v+randn(16,1)*0.1, meandis, 'k.');
    end
    subplot(pn1,pn2,b);
    if b==1
        legend(h_plots(1:7), behavior_type);
    else
        legend(h_plots(1:6), behavior_type_center);
    end

    subplot(pn1,pn2,4); hold on;
    plot((b-1)*8+[1:v_max], meandis2, 'r');

    if length(unique(md_grp)) > 1
        [p_md, tbl_md, ~] = anova1(md_all, md_grp, 'off');
        anova_meandis_F(b)   = tbl_md{2,5};
        anova_meandis_df1(b) = tbl_md{2,3};
        anova_meandis_df2(b) = tbl_md{3,3};
        anova_meandis_p(b)   = p_md;
    end

    % Pairwise signrank (one-sided): test if immobility (v=1) is HIGHER than other behavior
    for v_o = 2:v_max
        mask = ~isnan(md_sess(:,1)) & ~isnan(md_sess(:,v_o));
        if sum(mask) > 2
            [p_pw, ~, pw_out] = signrank(md_sess(mask,1), md_sess(mask,v_o), 'tail', 'right');
            pw_meandis_p(b, v_o) = p_pw;
            pw_meandis_W(b, v_o) = pw_out.signedrank;
        end
    end
end
beh_abbr_rew = behavior_type;
beh_abbr_cen = behavior_type_center;
h_run = [];
for b=3:4
    for v=6:7
        if (b==3 && v==7) || (b==4 && v==6); continue; end
        subplot(pn1,pn2,3); hold on;
        data_dist = squeeze(thetacycle_distance_deseq(:,b,v,27:51));
        y_mean = nanmean(data_dist, 1);
        y_sem  = nanstd(data_dist, 0, 1) ./ sqrt(sum(~isnan(data_dist), 1));
        if v==6, col = [0 0.3 0.8]; else, col = [0.85 0.1 0.1]; end  % blue=inbound, red=outbound
        
        p = plot(x_vals, y_mean, '-', 'Color', col);
        h_run = [h_run, p];
        fill([x_vals, fliplr(x_vals)], [y_mean-y_sem, fliplr(y_mean+y_sem)], col, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        meandis = sum(data_dist .* x_vals, 2);
        
        subplot(pn1,pn2,4); hold on;
        plot(b+14+randn(16,1)*0.1, meandis, 'k.');
        plot(b+14+[-0.2 0.2], nanmean(meandis)*ones(1,2), 'r');
    end
end
% Plot Center-Specific Distance Metric (thetacycle_distance_center_deseq, deseqall-based)
x_vals_center = -145:10:145; % Bins were -150:10:150 (30 bins), centers are -145...145
h_plots = gobjects(1,6);
subplot(pn1,pn2,5); hold on;
for v=1:6
    % Data matches b=2 (Center)
    data_dist = squeeze(thetacycle_distance_center_deseq(:,v,:));
    y_mean = nanmean(data_dist, 1);
    y_sem  = nanstd(data_dist, 0, 1) ./ sqrt(sum(~isnan(data_dist), 1));
    
    h_plots(v) = plot(x_vals_center, y_mean, '-', 'Color', plotcolors(v,:));
    fill([x_vals_center, fliplr(x_vals_center)], [y_mean-y_sem, fliplr(y_mean+y_sem)], plotcolors(v,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
legend(h_plots, behavior_type_center);
subplot(pn1,pn2,3); legend(h_run, {'Run Inbound', 'Run Outbound'});
subplot(pn1,pn2,1);xlabel('Mean decoded distance on maze (cm)');ylabel('Proportion');title('Rat at reward');xlim([0 220]);
subplot(pn1,pn2,2);xlabel('Mean decoded distance on maze (cm)');ylabel('Proportion');title('Rat at center');xlim([0 150]);
subplot(pn1,pn2,3);xlabel('Mean decoded distance on maze (cm)');ylabel('Proportion');title('RUN');xlim([0 200]);
subplot(pn1,pn2,4);ylabel('Mean decoded distance on maze (cm)');
xticks([1:7,9:14,17:18]);xticklabels([strcat('reward:',{' '},behavior_type),strcat('center:',{' '},behavior_type_center),{'in: running'},{'out: running'}]);
rew_W_str = ''; rew_p_str = '';
for v_o = 2:7
    rew_W_str = [rew_W_str, sprintf(' %.0f,', pw_meandis_W(1, v_o))];
    rew_p_str = [rew_p_str, sprintf(' %.2g,', pw_meandis_p(1, v_o))];
end
cen_W_str = ''; cen_p_str = '';
for v_o = 2:6
    cen_W_str = [cen_W_str, sprintf(' %.0f,', pw_meandis_W(2, v_o))];
    cen_p_str = [cen_p_str, sprintf(' %.2g,', pw_meandis_p(2, v_o))];
end
title(sprintf(['ANOVA  Reward: F(%d,%d)=%.2f, p=%.2e    Center: F(%d,%d)=%.2f, p=%.2e\n' ...
    'Reward pairwise W (vs Immo):%s\nReward pairwise p (vs Immo):%s\n' ...
    'Center pairwise W (vs Immo):%s\nCenter pairwise p (vs Immo):%s'], ...
    anova_meandis_df1(1), anova_meandis_df2(1), anova_meandis_F(1), anova_meandis_p(1), ...
    anova_meandis_df1(2), anova_meandis_df2(2), anova_meandis_F(2), anova_meandis_p(2), ...
    rew_W_str, rew_p_str, cen_W_str, cen_p_str), 'FontSize', 8);
subplot(pn1,pn2,5);xlabel('Distance from Center (Negative = Entry Arm)');ylabel('Proportion');title('Decoded Distance Relative to Entry Arm (Center)');xlim([-1 1]*(120+history_dependent*20));
% Font size 8 so the rotated labels and titles fit.
figure_title=['Figure3_MazeDistance_deseq_historydepend_',num2str(history_dependent)];save_figure(figure_title,8);

%% ---- Source Data 3g, 3h ------------------------------------------------
if ~isequal(behavior_type(6:7), {'running inbound','running outbound'})
    error('generate_Figure_3:behaviorOrder', ...
        'Reward v=6,7 are no longer inbound/outbound running; the 3g and 3h column names assume they are.');
end
beh_tags = behavior_labels('tags');
tags_rew = [strcat('reward_', beh_tags(1:5)), {'reward_running_inbound','reward_running_outbound'}];
tags_cen = strcat('center_', beh_tags);
tags_arm = {'arm_running_inbound','arm_running_outbound'};

% 3g: one mean per session (over all 25 distance bins).
cond_b = [ones(1,7), 2*ones(1,6), 3, 4];
cond_v = [1:7, 1:6, 6, 7];
md = nan(16, numel(cond_b));
for k = 1:numel(cond_b)
    md(:,k) = sum(squeeze(thetacycle_distance_deseq(:,cond_b(k),cond_v(k),27:51)) .* x_vals, 2);
end
source_data_write('3g', array2table([(1:16)', md], ...
    'VariableNames', [{'session'}, tags_rew, tags_cen, tags_arm]));

% 3h: one file per sub-axis (reward, center, arm); rows are session x distance
% bin. Center distance is signed (negative towards the arm the rat came from).
run_tags = {'running_inbound','running_outbound'};
h_parts = {
    'reward', 1, 1:7, x_vals <= 220,  x_vals,        'distance_cm', ...
        [beh_tags(1:5), run_tags];
    'center', 2, 1:6, abs(x_vals_center) <= 120 + history_dependent*20, x_vals_center, ...
        'distance_from_center_cm', beh_tags;
    'arm',  [3 4], [6 7], x_vals <= 200,  x_vals,    'distance_cm', run_tags;
};
for s = 1:size(h_parts,1)
    pname = h_parts{s,1}; hb = h_parts{s,2}; hv = h_parts{s,3};
    keep  = h_parts{s,4}; xgrid = h_parts{s,5};
    xname = h_parts{s,6}; tags = h_parts{s,7};
    if isscalar(hb), hb = repmat(hb, 1, numel(hv)); end
    xk = xgrid(keep); nb = numel(xk);
    M = nan(16*nb, numel(hv));
    for k = 1:numel(hv)
        if strcmp(pname, 'center')
            dd = squeeze(thetacycle_distance_center_deseq(:,hv(k),:));
        else
            dd = squeeze(thetacycle_distance_deseq(:,hb(k),hv(k),27:51));
        end
        M(:,k) = reshape(dd(:,keep)', [], 1);
    end
    source_data_write('3h', array2table( ...
        [reshape(repmat(1:16, nb, 1), [], 1), repmat(xk(:), 16, 1), M], ...
        'VariableNames', [{'session', xname}, tags]), pname);
end

% Detailed Theta Sequence Plotting
figure;
set(gcf, 'Name', 'Theta Sequence Dynamics: Combined Views');
pn1_n = 6; pn2_n = 17;
for b=1:4 
    % Determine behaviors and data concatenation
    as_combined_n = [];
    lfp_combined_1_n = []; lfp_combined_2_n = [];
    bs_combined_1_n = []; bs_combined_2_n = [];
    
    if b == 1
        v_set = 1:7; 
        beh_sub_names = behavior_type;
    elseif b == 2 
        v_set = 1:6; % Center: only 6
        beh_sub_names = behavior_type_center;
    else
        % For In (b=3) and Out (b=4)
        if b==3, v_set=6; elseif b==4, v_set=7; end 
    end
    
    % Accumulate Data: mean_seq_rep
    for v = v_set
        seq_n_v = squeeze(nanmean(mean_seq_rep(:,b,v,1,:,:), 1)); % [201 x 36]
        seq_n_v_2cycle = [seq_n_v, seq_n_v]; % Duplicate to 2 cycles (201 x 72)
        as_combined_n = [as_combined_n, seq_n_v_2cycle];
        
        % LFP (Single cycle in lfpmean_session: 36 bins -> Duplicate to 72)
        if exist('lfpmean_session','var') && ~isempty(lfpmean_session)
            lfp_v = squeeze(nanmean(lfpmean_session(:,b,v,:,:),1));
            if size(lfp_v,1)>1
                lfp_single = lfp_v(1,:)+2;
                lfp_combined_1_n = [lfp_combined_1_n, lfp_single, lfp_single]; % Double it
                lfp_single_2 = lfp_v(4,:);
                lfp_combined_2_n = [lfp_combined_2_n, lfp_single_2, lfp_single_2];
            else
                lfp_combined_1_n = [lfp_combined_1_n, nan(1,72)];
                lfp_combined_2_n = [lfp_combined_2_n, nan(1,72)];
            end
        end
        
        % Spikes (Single cycle -> Duplicate)
        if exist('firemean_session','var') && ~isempty(firemean_session)
            bs = (squeeze(nanmean(firemean_session(:,b,v,:,:,2),1)));
            if size(bs,1)>=4
                temp1 = gaussian_smooth(bs(3,:)); 
                bs_single_1 = temp1(:)'+1/2;
                bs_combined_1_n = [bs_combined_1_n, bs_single_1, bs_single_1];
                temp2 = gaussian_smooth(bs(4,:));
                bs_single_2 = temp2(:)';
                bs_combined_2_n = [bs_combined_2_n, bs_single_2, bs_single_2];
            else
                bs_combined_1_n = [bs_combined_1_n, nan(1,72)];
                bs_combined_2_n = [bs_combined_2_n, nan(1,72)];
            end
        end
    end
    
    % Read group min phase bin from pre-computed group_mins_all (per window)
    % group_mins_all{b} is [7 x 3]: behaviors x windows
    gmin_colors = [1 0 1; 0.5 0 0.5; 0 1 1]; % Rem=magenta, Mid=purple, Loc=cyan
    group_min_bins = nan(length(v_set), 3);  % [n_behaviors x 3 windows]
    for vi = 1:length(v_set)
        v = v_set(vi);
        for w = 1:3
            group_min_bins(vi, w) = group_mins_all{b}(v, w);
        end
    end
    % Which windows to show: center=all 3, others=Remote+Local only
    if b == 2
        gmin_ws = 1:3;
    else
        gmin_ws = [1, 3];
    end

    % Plotting in Spanning Columns (Proportional Width)
    if b == 1
        cols_span = 1:7;      % 7 units wide
        y_lab_on = true;
    elseif b == 2
        cols_span = 8:13;     % 6 units wide (Total 7+6=13 columns used so far)
        y_lab_on = false;
    elseif b == 3
        cols_span = 14;       % 1 unit wide
        y_lab_on = false;
    else
        cols_span = 15;       % 1 unit wide
        y_lab_on = false;
    end
    
    width_n = length(lfp_combined_1_n); % Actual data length
    
    % Row 1: LFP
    subplot(pn1_n, pn2_n, cols_span);
    if ~isempty(lfp_combined_1_n)
        plot(lfp_combined_1_n, 'k'); hold on; plot(lfp_combined_2_n, 'k');
        xlim([0 width_n]); 
        title(bname{b});
        xline([1:floor(width_n/72)]*72, 'k-');
        if y_lab_on
            set(gca, 'YTick', [0, 2], 'YTickLabel', {'DG oml', 'CA1 sp'});
            ylabel('LFP (z)');
        else
            set(gca, 'YTick', []);
        end
        set(gca, 'XTick', []);
        axis on; box off;
        % Group min dashed lines (filtered windows)
        for vi = 1:length(v_set)
            for w = gmin_ws
                gm = group_min_bins(vi, w);
                if ~isnan(gm)
                    xline((vi-1)*72 + gm, '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
                    xline((vi-1)*72 + gm + 36, '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
                end
            end
        end
    end

    % Row 2: Spikes
    subplot(pn1_n, pn2_n, cols_span + pn2_n);
    if ~isempty(bs_combined_1_n)
        plot(bs_combined_1_n, 'k'); hold on; plot(bs_combined_2_n, 'k');
        xlim([0 width_n]); 
        xline([1:floor(width_n/72)]*72, 'k-');
        if y_lab_on
             set(gca, 'YTick', [0, 1], 'YTickLabel', {'CA3/DG PN', 'CA1 PN'});
             ylabel('Spikes (Z)');
        else
             set(gca, 'YTick', []);
        end
        set(gca, 'XTick', []);
        axis on; box off;
        % Group min dashed lines (filtered windows)
        for vi = 1:length(v_set)
            for w = gmin_ws
                gm = group_min_bins(vi, w);
                if ~isnan(gm)
                    xline((vi-1)*72 + gm, '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
                    xline((vi-1)*72 + gm + 36, '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
                end
            end
        end
    end

    % Rows 3-6: Sequence Heatmap
    sp_ind = [];
    for r = 0:3 
        row_offset = (2 + r) * pn2_n;
        sp_ind = [sp_ind, cols_span + row_offset];
    end
    
    subplot(pn1_n, pn2_n, sp_ind);
    imagesc([],[-1, 1]*200,as_combined_n);
    hold on;
    axis xy;colormap('hot');%colorbar;
    xline([1:floor(width_n/72)]*72, 'k-');
    % Group min dashed lines (filtered windows, y-range limited to window extent)
    wins_b = windows_all{b};
    for vi = 1:length(v_set)
        for w = gmin_ws
            gm = group_min_bins(vi, w);
            if ~isnan(gm)
                % Convert window row indices to y-axis cm
                % Row index r -> y_cm = -200 + (r-1)*2
                win_rows = wins_b{w};
                y_lo = -200 + (min(win_rows) - 1) * 2;
                y_hi = -200 + (max(win_rows) - 1) * 2;
                x1 = (vi-1)*72 + gm;
                x2 = (vi-1)*72 + gm + 36;
                plot([x1 x1], [y_lo y_hi], '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
                plot([x2 x2], [y_lo y_hi], '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
            end
        end
    end
    if b==1
        ylim([-30 200]);
    elseif b==2
        ylim([-100 140]);
    elseif b>2
        ylim([-50 80]);
    end
    
    if y_lab_on
         ylabel('Distance from rat: local reward-center-remote reward (cm)');
    end
    set(gca, 'YTickMode', 'auto');
    if b <= 2
        n_behaviors = length(cols_span);
        xt = (1:n_behaviors)*72 - 36;
        set(gca, 'XTick', xt, 'XTickLabel', beh_sub_names);
    else
        set(gca, 'XTick', 36, 'XTickLabel', {'Run'});
    end
    xtickangle(45);
end

% Add two zoomed-in run subplots at columns 16-17 with ylim [-80 170]
for z = 1:2
    if z == 1
        b_z = 3; v_z = 6; col_z = 16; ttl_z = 'In (zoom)';
    else
        b_z = 4; v_z = 7; col_z = 17; ttl_z = 'Out (zoom)';
    end

    % Rebuild data for this run condition
    seq_z = squeeze(nanmean(mean_seq_rep(:,b_z,v_z,1,:,:), 1));
    seq_z_2cycle = [seq_z, seq_z];
    width_z = size(seq_z_2cycle, 2);

    % LFP
    lfp_z_1 = []; lfp_z_2 = [];
    if exist('lfpmean_session','var') && ~isempty(lfpmean_session)
        lfp_v_z = squeeze(nanmean(lfpmean_session(:,b_z,v_z,:,:),1));
        if size(lfp_v_z,1)>1
            lfp_z_1 = [lfp_v_z(1,:)+2, lfp_v_z(1,:)+2];
            lfp_z_2 = [lfp_v_z(4,:), lfp_v_z(4,:)];
        end
    end

    % Spikes
    bs_z_1 = []; bs_z_2 = [];
    if exist('firemean_session','var') && ~isempty(firemean_session)
        bs_z = squeeze(nanmean(firemean_session(:,b_z,v_z,:,:,2),1));
        if size(bs_z,1)>=4
            temp1_z = gaussian_smooth(bs_z(3,:));
            bs_z_1 = [temp1_z(:)'+1/2, temp1_z(:)'+1/2];
            temp2_z = gaussian_smooth(bs_z(4,:));
            bs_z_2 = [temp2_z(:)', temp2_z(:)'];
        end
    end

    % Group min bins
    gm_z = nan(1, 3);
    for w = 1:3
        gm_z(w) = group_mins_all{b_z}(v_z, w);
    end
    gmin_ws_z = [1, 3]; % Remote + Local

    % Row 1: LFP
    subplot(pn1_n, pn2_n, col_z);
    if ~isempty(lfp_z_1)
        plot(lfp_z_1, 'k'); hold on; plot(lfp_z_2, 'k');
        xlim([0 width_z]);
        title(ttl_z);
        xline(72, 'k-');
        set(gca, 'YTick', [], 'XTick', []);
        axis on; box off;
        for w = gmin_ws_z
            gm = gm_z(w);
            if ~isnan(gm)
                xline(gm, '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
                xline(gm + 36, '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
            end
        end
    end

    % Row 2: Spikes
    subplot(pn1_n, pn2_n, col_z + pn2_n);
    if ~isempty(bs_z_1)
        plot(bs_z_1, 'k'); hold on; plot(bs_z_2, 'k');
        xlim([0 width_z]);
        xline(72, 'k-');
        set(gca, 'YTick', [], 'XTick', []);
        axis on; box off;
        for w = gmin_ws_z
            gm = gm_z(w);
            if ~isnan(gm)
                xline(gm, '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
                xline(gm + 36, '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
            end
        end
    end

    % Rows 3-6: Heatmap
    sp_ind_z = [];
    for r = 0:3
        sp_ind_z = [sp_ind_z, col_z + (2 + r) * pn2_n];
    end
    subplot(pn1_n, pn2_n, sp_ind_z);
    imagesc([], [-1, 1]*200, seq_z_2cycle);
    hold on;
    axis xy; colormap('hot');
    xline(72, 'k-');
    wins_z = windows_all{b_z};
    for w = gmin_ws_z
        gm = gm_z(w);
        if ~isnan(gm)
            win_rows = wins_z{w};
            y_lo = -200 + (min(win_rows) - 1) * 2;
            y_hi = -200 + (max(win_rows) - 1) * 2;
            plot([gm gm], [y_lo y_hi], '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
            plot([gm+36 gm+36], [y_lo y_hi], '--', 'Color', gmin_colors(w,:), 'LineWidth', 1);
        end
    end
    ylim([-80 170]);
    set(gca, 'YTickMode', 'auto');
    set(gca, 'XTick', 36, 'XTickLabel', {'Run'});
    xtickangle(45);
end

sgtitle('Theta Sequences: Reward | Center | In | Out | In (zoom) | Out (zoom)');
figure_title=['Figure3_ThetaSeqRep_v3_historydepend_',num2str(history_dependent)];save_figure(figure_title,15);

%% ---- Source Data 3b, 3d, 3e --------------------------------------------
beh_tags = behavior_labels('tags');
y_cm = -200:2:200;                  % the 201 distance rows of mean_seq_rep
phase_deg = ((0:35) + 0.5) * 10;    % 36 bins; the panel repeats them as cycle 2

% panel | b per column | v per column | plotted ylim | column names
seq_panels = {
    '3b', [3 4],       [6 7], [-50 80],   run_tags;
    '3d', ones(1,7),   1:7,   [-30 200],  [beh_tags(1:5), run_tags];
    '3e', 2*ones(1,6), 1:6,   [-100 140], beh_tags;
};

for s = 1:size(seq_panels,1)
    pid = seq_panels{s,1}; pb = seq_panels{s,2}; pv = seq_panels{s,3};
    yl  = seq_panels{s,4}; tags = seq_panels{s,5};
    rows = y_cm >= yl(1) & y_cm <= yl(2);
    nd = sum(rows); nblk = nd*36; nbeh = numel(pb);

    % Heatmap: one row per session, distance bin and phase bin.
    M = nan(16*nblk, nbeh);
    for k = 1:nbeh
        A = squeeze(mean_seq_rep(:,pb(k),pv(k),1,rows,:));    % session x distance x phase
        M(:,k) = reshape(permute(A, [3 2 1]), [], 1);         % phase fastest, then distance
    end
    source_data_write(pid, array2table([ ...
        reshape(repmat(1:16, nblk, 1), [], 1), ...
        repmat(reshape(repmat(y_cm(rows), 36, 1), [], 1), 16, 1), ...
        repmat(phase_deg(:), nd*16, 1), M], ...
        'VariableNames', [{'session','distance_cm','phase_deg'}, tags]), 'heatmap');

    % LFP and spike rows above each heatmap, per session (unsmoothed).
    Tr = nan(16*36, 4*nbeh); trnames = cell(1, 4*nbeh);
    for k = 1:nbeh
        cols = (k-1)*4 + (1:4);
        Tr(:,cols) = [ ...
            reshape(squeeze(lfpmean_session(:,pb(k),pv(k),1,:))', [], 1), ...
            reshape(squeeze(lfpmean_session(:,pb(k),pv(k),4,:))', [], 1), ...
            reshape(squeeze(firemean_session(:,pb(k),pv(k),3,:,2))', [], 1), ...
            reshape(squeeze(firemean_session(:,pb(k),pv(k),4,:,2))', [], 1)];
        trnames(cols) = strcat(tags{k}, ...
            {'_LFP_CA1sp','_LFP_DGoml','_spike_CA1PN','_spike_CA3DGPN'});
    end
    source_data_write(pid, array2table([ ...
        reshape(repmat(1:16, 36, 1), [], 1), repmat(phase_deg(:), 16, 1), Tr], ...
        'VariableNames', [{'session','phase_deg'}, trnames]), 'LFP_spikes');

    % Minimum-density lines, one value per condition.
    if strcmp(pid,'3e'), wsel = 1:3; wname = {'remote','mid','local'};
    else,                wsel = [1 3]; wname = {'remote','local'};
    end
    Mn = nan(nbeh, numel(wsel));
    for k = 1:nbeh
        Mn(k,:) = (mod(group_mins_all{pb(k)}(pv(k),wsel) - 1, 36) + 0.5) * 10;
    end
    source_data_write(pid, [table(tags(:), 'VariableNames', {'condition'}), ...
        array2table(Mn, 'VariableNames', strcat('min_phase_', wname, '_deg'))], 'minimum_density');
end
