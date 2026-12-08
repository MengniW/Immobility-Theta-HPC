% generate_SupplementaryFig_7.m
% -----------------------------------------------------------------------------
% Supplementary Fig. 7: theta sequences under the memoryless decoder (a-e), and the
% sequence metrics under both decoders (f, g).
%   a-c: theta-sequence heatmaps with LFP and spikes (as Figure 3b, d, e).
%   d, e: decoded maze distance by behavior at reward, center and on the arms
%         (as Figure 3h, g).
%   f: peak-density phase, minimal-density phase and peak probability density.
%   g: Spearman correlation, quadrant index and line-sweep slope.
% f and g plot one row per decoder (memoryless on top) and write a statistics
% report (.txt) per decoder.
%
% Inputs: Figure_3_2026_review_data_ThetaSeq_Quant_hd<hd>_meanseqtype<mst>_v2 and
%   Figure_3_2026_review_data_hd_<hd>_v2 (from theta_sequence_analysis), SessionSet16.
% Output: four figures, statistics reports and Source Data for Supplementary Fig. 7a-g.
% Requires: Statistics and Image Processing toolboxes.
% -----------------------------------------------------------------------------
%% Session-based theta sequence quantification
clear all; close all;

%% Section 1: Setup
paths = setup_paths();
homedir = paths.session_index_dir;
cd(homedir); load('SessionSet16');
datadir = paths.processed_data_dir;

history_dependent = 0;   % panels a-e are the memoryless render
mean_seq_type=1;
stat_test = 'signtest';
assert(history_dependent == 0, 'Supplementary Fig. 7 a-e are the hd=0 render; hd=1 is generate_Figure_3.');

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
subplot(pn1,pn2,5);xlabel('Distance from Center (Negative = Entry Arm)');ylabel('Proportion');title('Decoded Distance Relative to Entry Arm (Center)');%xlim([-1 1]*(120+history_dependent*20));
% Font size 8 so the rotated labels and titles fit.
figure_title=['SupplementaryFig_7_MazeDistance_deseq_historydepend_',num2str(history_dependent)];save_figure(figure_title,8);

%% ---- Source Data Supp7e, Supp7d --------------------------------------------
if ~isequal(behavior_type(6:7), {'running inbound','running outbound'})
    error('generate_SupplementaryFig_7:behaviorOrder', ...
        'Reward v=6,7 are no longer inbound/outbound running; the Supp7e and Supp7d column names assume they are.');
end
beh_tags = behavior_labels('tags');
tags_rew = [strcat('reward_', beh_tags(1:5)), {'reward_running_inbound','reward_running_outbound'}];
tags_cen = strcat('center_', beh_tags);
tags_arm = {'arm_running_inbound','arm_running_outbound'};

% Supp7e: one mean per session (over all 25 distance bins).
cond_b = [ones(1,7), 2*ones(1,6), 3, 4];
cond_v = [1:7, 1:6, 6, 7];
md = nan(16, numel(cond_b));
for k = 1:numel(cond_b)
    md(:,k) = sum(squeeze(thetacycle_distance_deseq(:,cond_b(k),cond_v(k),27:51)) .* x_vals, 2);
end
source_data_write('Supp7e', array2table([(1:16)', md], ...
    'VariableNames', [{'session'}, tags_rew, tags_cen, tags_arm]));

% Supp7d: one file per sub-axis (reward, center, arm); rows are session x distance
% bin. Center distance is signed (negative towards the arm the rat came from).
run_tags = {'running_inbound','running_outbound'};
h_parts = {
    'reward', 1, 1:7, x_vals <= 220,  x_vals,        'distance_cm', ...
        [beh_tags(1:5), run_tags];
    'center', 2, 1:6, abs(x_vals_center) <= 150, x_vals_center, ...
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
    source_data_write('Supp7d', array2table( ...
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
figure_title=['SupplementaryFig_7_ThetaSeqRep_v3_historydepend_',num2str(history_dependent)];save_figure(figure_title,15);

%% ---- Source Data Supp7a, Supp7b, Supp7c ---------------------------------------
beh_tags = behavior_labels('tags');
y_cm = -200:2:200;                  % the 201 distance rows of mean_seq_rep
phase_deg = ((0:35) + 0.5) * 10;    % 36 bins; the panel repeats them as cycle 2

% panel | b per column | v per column | plotted ylim | column names
% (Supp7a uses the zoomed y range [-80 170].)
seq_panels = {
    'Supp7a', [3 4],       [6 7], [-80 170],  run_tags;
    'Supp7b', ones(1,7),   1:7,   [-30 200],  [beh_tags(1:5), run_tags];
    'Supp7c', 2*ones(1,6), 1:6,   [-100 140], beh_tags;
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
    if strcmp(pid,'Supp7c'), wsel = 1:3; wname = {'remote','mid','local'};
    else,                wsel = [1 3]; wname = {'remote','local'};
    end
    Mn = nan(nbeh, numel(wsel));
    for k = 1:nbeh
        Mn(k,:) = (mod(group_mins_all{pb(k)}(pv(k),wsel) - 1, 36) + 0.5) * 10;
    end
    source_data_write(pid, [table(tags(:), 'VariableNames', {'condition'}), ...
        array2table(Mn, 'VariableNames', strcat('min_phase_', wname, '_deg'))], 'minimum_density');
end

%% Panels f and g: sequence metrics under both decoders
% Loop over both decoders (memoryless first).
hd_list   = [0 1];
dec_name  = {'memoryless', 'history_dependent'};
dec_label = {'memoryless', 'history-dependent'};

dist_conditions = {
    1, 1, 'Rew:Immo';
    1, 2, 'Rew:Rear';
    1, 3, 'Rew:Mini';
    1, 4, 'Rew:Head';
    1, 5, 'Rew:Turn';
    1, 6, 'Rew:RunI';
    1, 7, 'Rew:RunO';
    2, 1, 'Ctr:Immo';
    2, 2, 'Ctr:Rear';
    2, 3, 'Ctr:Mini';
    2, 4, 'Ctr:Head';
    2, 5, 'Ctr:Turn';
    2, 6, 'Ctr:Run';
    3, 6, 'RunIn';
    4, 7, 'RunOut';
};
nCond = size(dist_conditions, 1);
x_positions = [1 2 3 4 5 6 7,  9 10 11 12 13 14,  16 17];

% Only show Remote (w=1) and Local (w=3)
plot_windows = [1, 3];
plot_win_colors = [0.8 0.1 0.1; 0 0.4 0.8];  % red (Remote), blue (Local)
plot_win_names = {'Remote', 'Local'};

% One condition tag per x position (the same 15 conditions in Supp7e-g).
cond_tags = [tags_rew, tags_cen, tags_arm];
assert(numel(cond_tags) == nCond, 'cond_tags must cover the 15 plotted conditions.');
Supp7f_parts = cell(1, numel(hd_list));
Supp7g_parts = cell(1, numel(hd_list));

h_slope = figure('Name', 'Supplementary Fig. 7g - slope metrics', 'Position', [30 30 1800 900]);
set(gcf, 'Color', 'w');
h_phase = figure('Name', 'Supplementary Fig. 7f - phase and amplitude', 'Position', [30 30 1800 900]);
set(gcf, 'Color', 'w');

for hi = 1:numel(hd_list)
    history_dependent = hd_list(hi);
    cd(datadir);
    load(['Figure_3_2026_review_data_ThetaSeq_Quant_hd', num2str(history_dependent), ...
        '_meanseqtype', num2str(mean_seq_type), '_v2.mat']);
    load(['Figure_3_2026_review_data_hd_', num2str(history_dependent), '_v2']);

    % Section 5: Slope Results Figure (5 metrics x 1, whole sequence)
    % x: 15 behavior types, y: metric value, 2 colors: Remote + Local


    % metric_data: {data, name, plot_type}
    %   plot_type: 'stat' = scatter + median + signtest; 'sem' = scatter + mean +/- SEM
    metric_data = {
        SESSION_SPEARMAN,                 'Spearman Corr',              'stat';
        SESSION_QUAD_IDX,                 'Quad Index',                 'stat';
        SESSION_LINESWEEP_SLOPE_CM_CYCLE, 'Line-sweep Slope (cm/cycle)','stat';
    };
    nMetrics = size(metric_data, 1);


    % Section 5: slope metrics. For center conditions (dc 8-13), Remote = mean(w1, -w2).

    % Pre-build combined metric arrays: [16 x 4 x 7 x 3] -> w=1 replaced for center
    metric_data_comb = cell(nMetrics, 3);
    for m = 1:nMetrics
        data_orig = metric_data{m, 1};
        data_comb = data_orig;
        % For center (b=2, v=1:6), combine w=1 and -w=2
        for v = 1:6
            w1_vals = data_orig(:, 2, v, 1);
            w2_vals = data_orig(:, 2, v, 2);
            for in_s = 1:16
                if ~isnan(w1_vals(in_s)) && ~isnan(w2_vals(in_s))
                    data_comb(in_s, 2, v, 1) = mean([w1_vals(in_s), -w2_vals(in_s)]);
                elseif ~isnan(w2_vals(in_s))
                    data_comb(in_s, 2, v, 1) = -w2_vals(in_s);
                end
            end
        end
        metric_data_comb{m, 1} = data_comb;
        metric_data_comb{m, 2} = metric_data{m, 2};
        metric_data_comb{m, 3} = metric_data{m, 3};
    end

    figure(h_slope);
    slope_stats = struct();  % store stats for each metric
    for m = 1:3
        data_full = metric_data_comb{m, 1};
        metric_name = metric_data_comb{m, 2};
        plot_type   = metric_data_comb{m, 3};

        subplot(2, 3, (hi-1)*3 + m); hold on;
        pvals_all_comb = nan(2, nCond);  % rows: Remote(combined), Local
        tstat_all_comb = nan(2, nCond);  % test statistic (signedrank or sign)
        means_all = nan(2, nCond);       % store means for connecting lines

        for wi = 1:length(plot_windows)
            ww = plot_windows(wi);
            clr = plot_win_colors(wi, :);
            x_off = (wi - 1.5) * 0.25;

            for dc = 1:nCond
                xp = x_positions(dc);
                b_dc = dist_conditions{dc, 1};
                v_dc = dist_conditions{dc, 2};
                vals = squeeze(data_full(:, b_dc, v_dc, ww));
                valid_idx = ~isnan(vals);
                n_v = sum(valid_idx);

                if n_v > 0
                    valid_vals = vals(valid_idx);

                    if strcmp(plot_type, 'sem')
                        x_jit = xp + x_off + 0.04 * randn(n_v, 1);
                        scatter(x_jit, valid_vals, 12, clr, 'filled', 'MarkerFaceAlpha', 0.3);
                        means_all(wi, dc) = nanmean(valid_vals);
                    else
                        x_jit = xp + x_off + 0.04 * randn(n_v, 1);
                        scatter(x_jit, valid_vals, 12, clr, 'filled', 'MarkerFaceAlpha', 0.4);
                        means_all(wi, dc) = nanmean(valid_vals);

                        if n_v >= 5
                            if ww == 1
                                tail_dir = 'both';
                            elseif (b_dc == 1 && v_dc == 7) || (b_dc == 4 && v_dc == 7)
                                tail_dir = 'left';
                            else
                                tail_dir = 'right';
                            end
                            if strcmp(stat_test, 'signrank')
                                [p_st, ~, st_out] = signrank(valid_vals, 0, 'Tail', tail_dir);
                                tstat_all_comb(wi, dc) = st_out.signedrank;
                            else
                                [p_st, ~, st_out] = signtest(valid_vals, 0, 'Tail', tail_dir);
                                tstat_all_comb(wi, dc) = st_out.sign;
                            end
                            pvals_all_comb(wi, dc) = p_st;
                        end
                    end
                end
            end
        end

        % Draw lines connecting means for reward and center groups
        inds_rew = 1:7;   % reward conditions
        inds_cen = 8:13;  % center conditions
        for wi = 1:length(plot_windows)
            clr = plot_win_colors(wi, :);
            x_off = (wi - 1.5) * 0.25;
            % Reward line
            valid_rew = ~isnan(means_all(wi, inds_rew));
            if sum(valid_rew) > 1
                plot(x_positions(inds_rew(valid_rew)) + x_off, means_all(wi, inds_rew(valid_rew)), '-', ...
                    'Color', clr, 'LineWidth', 1.5);
            end
            % Center line
            valid_cen = ~isnan(means_all(wi, inds_cen));
            if sum(valid_cen) > 1
                plot(x_positions(inds_cen(valid_cen)) + x_off, means_all(wi, inds_cen(valid_cen)), '-', ...
                    'Color', clr, 'LineWidth', 1.5);
            end
            % Run conditions: short horizontal line at mean
            for dc_r = 14:15
                if ~isnan(means_all(wi, dc_r))
                    xp_r = x_positions(dc_r) + x_off;
                    plot([xp_r-0.15, xp_r+0.15], means_all(wi, dc_r)*[1 1], '-', ...
                        'Color', clr, 'LineWidth', 1.5);
                end
            end
        end

        % Place significance stars at consistent height, side by side
        yl = ylim;
        y_star = yl(2) + 0.06*(yl(2)-yl(1));
        for dc = 1:nCond
            xp = x_positions(dc);
            for wi = 1:length(plot_windows)
                x_off = (wi - 1.5) * 0.25;
                clr = plot_win_colors(wi, :);
                if ~isnan(pvals_all_comb(wi, dc)) && pvals_all_comb(wi, dc) < 0.05
                    text(xp + x_off, y_star, '*', ...
                        'FontSize', 14, 'FontWeight', 'bold', ...
                        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                        'Color', clr, 'Clipping', 'off');
                end
            end
        end

        if strcmp(plot_type, 'stat')
            yline(0, 'k--', 'LineWidth', 0.5);
        end

        set(gca, 'XTick', x_positions, 'XTickLabel', dist_conditions(:,3), 'FontSize', 7);
        xtickangle(45);
        xlim([0.5 x_positions(end)+0.5]);
        ylabel(metric_name, 'FontSize', 10);

        if m == 1
            h1 = scatter(nan, nan, 30, plot_win_colors(1,:), 'filled');
            h2 = scatter(nan, nan, 30, plot_win_colors(2,:), 'filled');
            legend([h1, h2], {'Remote (w1+w2 for Ctr)', 'Local'}, 'FontSize', 9, 'Location', 'best');
        end

        if strcmp(plot_type, 'stat')
            p_str_rem = 'R(w1+w2):';
            p_str_loc = 'L:';
            for dc = 1:nCond
                if ~isnan(pvals_all_comb(1, dc))
                    p_str_rem = [p_str_rem, sprintf(' %.3f', pvals_all_comb(1, dc))];
                else
                    p_str_rem = [p_str_rem, ' NaN'];
                end
                if ~isnan(pvals_all_comb(2, dc))
                    p_str_loc = [p_str_loc, sprintf(' %.3f', pvals_all_comb(2, dc))];
                else
                    p_str_loc = [p_str_loc, ' NaN'];
                end
            end
            title({sprintf('%s - %s decoder', metric_name, dec_label{hi}), p_str_rem, p_str_loc}, ...
                'FontSize', 7, 'FontWeight', 'normal');
        else
            title(sprintf('%s - %s decoder', metric_name, dec_label{hi}), 'FontSize', 9);
        end
        slope_stats(m).name = metric_name;
        slope_stats(m).test = stat_test;
        slope_stats(m).pvals = pvals_all_comb;
        slope_stats(m).tstat = tstat_all_comb;
    end


    % === Generate descriptive statistics text for the 3 slope-metric subplots ===
    friendly_names_15 = [strcat('reward ', {' '}, behavior_type), ...
        strcat('center ', {' '}, behavior_type_center), ...
        {'running inbound', 'running outbound'}];
    condition_str = '15 conditions (7 behavior subtypes during reward zone + 6 subtypes during center + inbound + outbound)';
    window_label = {'Remote window', 'Local window'};
    test_descr = {
        'two-sided sign test', ...
        'one-sided sign test, right-tailed except left-tailed for Rew:RunO (condition 7) and RunOut (condition 15)'};
    metric_letter = {'(1)', '(2)', '(3)'};

    txt_path = fullfile(datadir, sprintf('SupplementaryFig_7g_SlopeMetrics_stats_hd%d.txt', history_dependent));
    fid = fopen(txt_path, 'w');
    fprintf(fid, 'Supplementary Fig. 7g Slope Metrics Statistics (history_dependent=%d)\n', history_dependent);
    fprintf(fid, '=========================================================\n\n');

    for m = 1:3
        metric_name = slope_stats(m).name;
        pvals_m = slope_stats(m).pvals;  % [2 x 15]: row 1 = Remote, row 2 = Local
        tstat_m = slope_stats(m).tstat;
        fprintf(fid, '%s %s:\n', metric_letter{m}, metric_name);

        for wi = 1:2  % 1=Remote, 2=Local
            z_parts = cell(1, nCond);
            p_parts = cell(1, nCond);
            for dc = 1:nCond
                if isnan(tstat_m(wi, dc))
                    z_parts{dc} = 'NaN';
                else
                    z_parts{dc} = sprintf('%d', tstat_m(wi, dc));
                end
                if isnan(pvals_m(wi, dc))
                    p_parts{dc} = 'NaN';
                else
                    p_parts{dc} = sprintf('%.3g', pvals_m(wi, dc));
                end
            end
            z_str = strjoin(z_parts, ', ');
            p_str = strjoin(p_parts, ', ');

            fprintf(fid, '  %s for %s: z = %s; P = %s; %s.\n', ...
                window_label{wi}, condition_str, z_str, p_str, test_descr{wi});

            sig_idx = find(pvals_m(wi, :) < 0.05);
            if isempty(sig_idx)
                concl = sprintf('  Conclusion: no condition shows a significant deviation from zero in the %s.', window_label{wi});
            else
                sig_names = friendly_names_15(sig_idx);
                concl = sprintf('  Conclusion: %s theta activity shows significant sweep in %s.', ...
                    window_label{wi}, strjoin(sig_names, ', '));
            end
            fprintf(fid, '%s\n\n', concl);
        end
    end
    fclose(fid);
    fprintf('Slope metric stats text saved to: %s\n', txt_path);

    % Section 6: Phase & Amplitude Figure (1x3)
    % Subplots 1-3: Weighted mean phase, Min phase, Amplitude across 15 behavior types
    %   Center: w=1:3 (Remote/Mid/Local), Reward & Run: w=1,3 (Remote/Local)
    %   Circular ANOVA for reward/center x remote/local (4 combos)

    % Read pre-computed phase from loaded quant file
    % indiv_wmean_all: [16 x 4 x 7 x 3] bin index (weighted circular mean)
    % indiv_mins_all:  [16 x 4 x 7 x 3] bin index (min of smoothed max-profile)
    % windows_all: loaded from quant file (same windows used for computation)
    phase_wm  = nan(16, nCond, 3);  % weighted mean phase (degrees)
    phase_min_fig = nan(16, nCond, 3);  % min phase (degrees)
    amp_at_wm = nan(16, nCond, 3);  % probability at weighted mean phase

    for dc = 1:nCond
        b_dc = dist_conditions{dc, 1};
        v_dc = dist_conditions{dc, 2};
        wins = windows_all{b_dc};

        for w = 1:3
            % Phase: convert bin index to degrees
            wm_bins = squeeze(indiv_wmean_all(:, b_dc, v_dc, w));
            mn_bins = squeeze(indiv_mins_all(:, b_dc, v_dc, w));
            phase_wm(:, dc, w)      = (mod(wm_bins - 1, 36) + 0.5) * 10;
            phase_min_fig(:, dc, w) = (mod(mn_bins - 1, 36) + 0.5) * 10;

            % Probability at weighted mean phase (3-bin neighborhood)
            win_idx = wins{w};
            for in_s = 1:16
                wm_idx = round(wm_bins(in_s));
                if isnan(wm_idx) || wm_idx < 1 || wm_idx > 36, continue; end

                map_raw = squeeze(mean_seq_rep(in_s, b_dc, v_dc, 1, :, :));
                map_raw(isnan(map_raw)) = 0;
                if smooth_sigma > 0
                    map_padded = [map_raw, map_raw, map_raw];
                    map_smooth = imgaussfilt(map_padded, smooth_sigma);
                    map_raw = map_smooth(:, 37:72);
                end

                submap = map_raw(win_idx, :);
                avg_prof = nanmean(submap, 1);
                idx_range = mod(([wm_idx-1, wm_idx, wm_idx+1]) - 1, 36) + 1;
                amp_at_wm(in_s, dc, w) = mean(avg_prof(idx_range));
            end
        end
    end

    % Colors for windows
    win_colors_fig = [0 0.4 0.8; 0.2 0.7 0.2; 0.8 0.1 0.1]; % Remote, Mid, Local
    win_names_fig  = {'Remote', 'Coming from reward', 'Local'};

    inds_rew_fig = 1:7;    % Reward conditions (dc 1-7)
    inds_cen_fig = 8:13;   % Center conditions (dc 8-13)

    % Section 7: Phase & Amplitude - Center w1+w2 combined as Remote
    % For center conditions, average w=1 and w=2 into a single "Remote"
    % using circular mean for phase data, regular mean for amplitude.

    % Build combined data: for center conditions (dc 8-13), w=1 becomes circ_mean(w1,w2)
    phase_wm_comb      = phase_wm;
    phase_min_comb     = phase_min_fig;
    amp_at_wm_comb     = amp_at_wm;

    for dc = inds_cen_fig
        for in_s = 1:16
            % Weighted mean phase (circular)
            v1 = phase_wm(in_s, dc, 1); v2 = phase_wm(in_s, dc, 2);
            if ~isnan(v1) && ~isnan(v2)
                cm_ang = angle(mean(exp(1i * [v1 v2] * pi/180)));
                if cm_ang < 0, cm_ang = cm_ang + 2*pi; end
                phase_wm_comb(in_s, dc, 1) = cm_ang * 180/pi;
            elseif ~isnan(v2)
                phase_wm_comb(in_s, dc, 1) = v2;
            end

            % Min phase (circular)
            v1 = phase_min_fig(in_s, dc, 1); v2 = phase_min_fig(in_s, dc, 2);
            if ~isnan(v1) && ~isnan(v2)
                cm_ang = angle(mean(exp(1i * [v1 v2] * pi/180)));
                if cm_ang < 0, cm_ang = cm_ang + 2*pi; end
                phase_min_comb(in_s, dc, 1) = cm_ang * 180/pi;
            elseif ~isnan(v2)
                phase_min_comb(in_s, dc, 1) = v2;
            end

            % Amplitude (regular mean)
            v1 = amp_at_wm(in_s, dc, 1); v2 = amp_at_wm(in_s, dc, 2);
            if ~isnan(v1) && ~isnan(v2)
                amp_at_wm_comb(in_s, dc, 1) = mean([v1 v2]);
            elseif ~isnan(v2)
                amp_at_wm_comb(in_s, dc, 1) = v2;
            end
        end
    end

    % Metric names as in the paper: the weighted circular mean is the peak-density
    % phase, the argmin the minimal-density phase. (w1+w2) marks the combined
    % remote window for center conditions.
    data_sets_comb = {
        phase_wm_comb,   'Peak-density phase (w1+w2)',       'Peak-density phase (deg)',    true;
        phase_min_comb,  'Minimal-density phase (w1+w2)',    'Minimal-density phase (deg)', true;
        amp_at_wm_comb,  'Peak probability density (w1+w2)', 'Peak probability density',    false;
    };

    figure(h_phase);

    % ============= Subplots 1-3: Phase/Amplitude (Remote+Local only) =============
    phase_amp_stats = struct();
    for sp = 1:3
        subplot(2, 3, (hi-1)*3 + sp); hold on;
        curr_data   = data_sets_comb{sp, 1};
        sp_title    = data_sets_comb{sp, 2};
        sp_ylabel   = data_sets_comb{sp, 3};
        is_circular = data_sets_comb{sp, 4};

        means_all_ph = nan(2, nCond);  % store means for connecting lines
        plot_ws = [1 3];

        for dc = 1:nCond
            xp   = x_positions(dc);

            for wi_idx = 1:length(plot_ws)
                w   = plot_ws(wi_idx);
                clr = plot_win_colors(wi_idx, :);
                x_off = (wi_idx - 1.5) * 0.25;

                vals = curr_data(:, dc, w);
                valid_mask = ~isnan(vals);
                n_v = sum(valid_mask);
                if n_v > 0
                    valid_vals = vals(valid_mask);
                    x_jit = xp + x_off + 0.04*randn(n_v, 1);
                    scatter(x_jit, valid_vals, 10, clr, 'filled', 'MarkerFaceAlpha', 0.3);

                    if is_circular
                        scatter(x_jit, valid_vals + 360, 10, clr, 'filled', 'MarkerFaceAlpha', 0.3);
                        rads = valid_vals * pi/180;
                        mean_ang_c = angle(mean(exp(1i*rads)));
                        if mean_ang_c < 0, mean_ang_c = mean_ang_c + 2*pi; end
                        means_all_ph(wi_idx, dc) = mean_ang_c * 180/pi;
                    else
                        means_all_ph(wi_idx, dc) = nanmean(valid_vals);
                    end
                end
            end
        end

        % Draw lines connecting means for reward and center groups
        inds_rew_l = 1:7;   % reward conditions
        inds_cen_l = 8:13;  % center conditions
        for wi_idx = 1:length(plot_ws)
            clr = plot_win_colors(wi_idx, :);
            x_off = (wi_idx - 1.5) * 0.25;
            % Reward line
            valid_rew = ~isnan(means_all_ph(wi_idx, inds_rew_l));
            if sum(valid_rew) > 1
                y_rew = means_all_ph(wi_idx, inds_rew_l(valid_rew));
                if is_circular
                    for k = 2:length(y_rew)
                        opts = y_rew(k) + [-360, 0, 360];
                        [~, best] = min(abs(opts - y_rew(k-1)));
                        y_rew(k) = opts(best);
                    end
                end
                plot(x_positions(inds_rew_l(valid_rew)) + x_off, y_rew, '-', ...
                    'Color', clr, 'LineWidth', 1.5);
                if is_circular
                    plot(x_positions(inds_rew_l(valid_rew)) + x_off, y_rew + 360, '-', ...
                        'Color', clr, 'LineWidth', 1.5);
                end
            end
            % Center line
            valid_cen = ~isnan(means_all_ph(wi_idx, inds_cen_l));
            if sum(valid_cen) > 1
                y_cen = means_all_ph(wi_idx, inds_cen_l(valid_cen));
                if is_circular
                    for k = 2:length(y_cen)
                        opts = y_cen(k) + [-360, 0, 360];
                        [~, best] = min(abs(opts - y_cen(k-1)));
                        y_cen(k) = opts(best);
                    end
                end
                plot(x_positions(inds_cen_l(valid_cen)) + x_off, y_cen, '-', ...
                    'Color', clr, 'LineWidth', 1.5);
                if is_circular
                    plot(x_positions(inds_cen_l(valid_cen)) + x_off, y_cen + 360, '-', ...
                        'Color', clr, 'LineWidth', 1.5);
                end
            end
            % Run conditions: short horizontal line at mean
            for dc_r = 14:15
                if ~isnan(means_all_ph(wi_idx, dc_r))
                    xp_r = x_positions(dc_r) + x_off;
                    plot([xp_r-0.15, xp_r+0.15], means_all_ph(wi_idx, dc_r)*[1 1], '-', ...
                        'Color', clr, 'LineWidth', 1.5);
                    if is_circular
                        plot([xp_r-0.15, xp_r+0.15], (means_all_ph(wi_idx, dc_r)+360)*[1 1], '-', ...
                            'Color', clr, 'LineWidth', 1.5);
                    end
                end
            end
        end

        % ANOVA: reward/center x remote/local (4 combos) + all-15-conditions x remote/local (2 combos)
        inds_all_fig = 1:nCond;  % all 15: 7 reward + 6 center + inbound + outbound
        anova_combos_c = {inds_rew_fig, 1; inds_rew_fig, 3; inds_cen_fig, 1; inds_cen_fig, 3; ...
                          inds_all_fig, 1; inds_all_fig, 3};
        combo_labels_c = {'RewRem', 'RewLoc', 'CenRem(w1+w2)', 'CenLoc', 'AllRem', 'AllLoc'};
        n_combo = size(anova_combos_c, 1);
        p_anova_c   = nan(n_combo,1);
        F_anova_c   = nan(n_combo,1);
        df1_anova_c = nan(n_combo,1);
        df2_anova_c = nan(n_combo,1);
        for ci = 1:n_combo
            all_vals = []; all_grps = [];
            for dc = anova_combos_c{ci, 1}
                vals = curr_data(:, dc, anova_combos_c{ci, 2});
                vals = vals(~isnan(vals));
                if is_circular
                    all_vals = [all_vals; vals * pi/180];
                else
                    all_vals = [all_vals; vals];
                end
                all_grps = [all_grps; repmat(dc, length(vals), 1)];
            end
            if length(unique(all_grps)) > 1
                if is_circular
                    [p_anova_c(ci), F_anova_c(ci), df1_anova_c(ci), df2_anova_c(ci)] = ...
                        circ_anova_local(all_vals, all_grps);
                else
                    [p_anova_c(ci), tbl_a, ~] = anova1(all_vals, all_grps, 'off');
                    F_anova_c(ci)   = tbl_a{2, 5};
                    df1_anova_c(ci) = tbl_a{2, 3};
                    df2_anova_c(ci) = tbl_a{3, 3};
                end
            end
        end

        % Two-way ANOVA: factor1 = v (behavior), factor2 = window (Remote=1 / Local=2)
        % Circular (sp=1,2): Harrison-Kanji via circ_hktest; Linear (sp=3): anovan with interaction.
        tw_defs_c = {'Rew', inds_rew_fig; 'Cen', inds_cen_fig; 'All', inds_all_fig};
        n_tw = size(tw_defs_c, 1);
        p_tw   = nan(n_tw, 3);   % [factor1(v), factor2(win), interaction]
        F_tw   = nan(n_tw, 3);   % F (linear/highkappa) or Chi2 (lowkappa circular)
        df1_tw = nan(n_tw, 3);   % numerator df per effect
        df_err_tw = nan(n_tw, 1);  % residual df (NaN if low-kappa circular)
        tw_stat_kind = cell(n_tw, 1);  % 'F' or 'Chi2'
        for tw_i = 1:n_tw
            dcs = tw_defs_c{tw_i, 2};
            vals_all = []; idp_all = []; idq_all = [];
            for v_i = 1:length(dcs)
                for w_i = 1:2
                    w_sel = plot_ws(w_i);
                    vv = curr_data(:, dcs(v_i), w_sel);
                    vv = vv(~isnan(vv));
                    if is_circular, vv = vv * pi/180; end
                    vals_all = [vals_all; vv(:)];
                    idp_all  = [idp_all;  v_i * ones(length(vv), 1)];
                    idq_all  = [idq_all;  w_i * ones(length(vv), 1)];
                end
            end
            if length(unique(idp_all)) > 1 && length(unique(idq_all)) > 1
                if is_circular
                    [pv2, tbl_hk] = circ_hktest(vals_all, idp_all, idq_all, 1, {'v','win'});
                    p_tw(tw_i, :) = pv2(:)';
                    % tbl_hk has 6 cols (high kappa) or 4 cols (low kappa)
                    if size(tbl_hk, 2) == 6
                        tw_stat_kind{tw_i} = 'F';
                        F_tw(tw_i, 1)   = tbl_hk{2, 5};
                        F_tw(tw_i, 2)   = tbl_hk{3, 5};
                        F_tw(tw_i, 3)   = tbl_hk{4, 5};
                        df1_tw(tw_i, 1) = tbl_hk{2, 2};
                        df1_tw(tw_i, 2) = tbl_hk{3, 2};
                        df1_tw(tw_i, 3) = tbl_hk{4, 2};
                        df_err_tw(tw_i) = tbl_hk{5, 2};
                    else
                        tw_stat_kind{tw_i} = 'Chi2';
                        F_tw(tw_i, 1)   = tbl_hk{2, 3};
                        F_tw(tw_i, 2)   = tbl_hk{3, 3};
                        F_tw(tw_i, 3)   = tbl_hk{4, 3};
                        df1_tw(tw_i, 1) = tbl_hk{2, 2};
                        df1_tw(tw_i, 2) = tbl_hk{3, 2};
                        df1_tw(tw_i, 3) = tbl_hk{4, 2};
                    end
                else
                    [pv2, tbl2, ~] = anovan(vals_all, {idp_all, idq_all}, ...
                        'model', 'interaction', 'varnames', {'v','win'}, 'display', 'off');
                    p_tw(tw_i, :) = pv2(:)';
                    tw_stat_kind{tw_i} = 'F';
                    F_tw(tw_i, 1)   = tbl2{2, 6};
                    F_tw(tw_i, 2)   = tbl2{3, 6};
                    F_tw(tw_i, 3)   = tbl2{4, 6};
                    df1_tw(tw_i, 1) = tbl2{2, 3};
                    df1_tw(tw_i, 2) = tbl2{3, 3};
                    df1_tw(tw_i, 3) = tbl2{4, 3};
                    df_err_tw(tw_i) = tbl2{5, 3};
                end
            end
        end

        if is_circular, ylim([0 720]); end
        set(gca, 'XTick', x_positions, 'XTickLabel', dist_conditions(:,3), 'FontSize', 7);
        xtickangle(45); xlim([0.5 x_positions(end)+0.5]);
        ylabel(sp_ylabel);
        title(sprintf('%s\n%s=%.2e %s=%.2e\n%s=%.2e %s=%.2e', ...
            sprintf('%s - %s decoder', sp_title, dec_label{hi}), ...
            combo_labels_c{1}, p_anova_c(1), combo_labels_c{2}, p_anova_c(2), ...
            combo_labels_c{3}, p_anova_c(3), combo_labels_c{4}, p_anova_c(4)), 'FontSize', 7);

        % Pairwise signrank: Immobility vs each other behavior type
        yl_pw = ylim;
        y_pw_gap = 0.035 * (yl_pw(2) - yl_pw(1));
        % pg=1: reward immobility (dc=1) vs other reward behaviors (2:7) and inbound/outbound run (14,15)
        % pg=2: center immobility (dc=8) vs other center behaviors (9:13)
        pw_defs_c = {1, [2:7, 14, 15], [1 3]; 8, 9:13, [1 3]};
        pw_pvals = nan(2, nCond, 2);  % pg x dc x window
        pw_tstat = nan(2, nCond, 2);  % signed rank statistic
        for pg = 1:2
            immo_dc   = pw_defs_c{pg, 1};
            other_dcs = pw_defs_c{pg, 2};
            pw_wins   = pw_defs_c{pg, 3};
            n_pw      = length(pw_wins);
            for wi_idx = 1:n_pw
                w   = pw_wins(wi_idx);
                clr = plot_win_colors(wi_idx, :);
                x_off_star = (wi_idx - (n_pw+1)/2) * 0.25;
                immo_vals  = curr_data(:, immo_dc, w);
                for od = 1:length(other_dcs)
                    dc_other   = other_dcs(od);
                    other_vals = curr_data(:, dc_other, w);
                    paired_mask = ~isnan(immo_vals) & ~isnan(other_vals);
                    if sum(paired_mask) > 2
                        if is_circular
                            [p_pw, ~, pw_out] = signrank(immo_vals(paired_mask), other_vals(paired_mask));
                        else
                            % Probability: Remote (w=1) -> right tail (immo > other); Local (w=3) -> left tail (immo < other)
                            if w == 1, tail_dir = 'right'; else, tail_dir = 'left'; end
                            [p_pw, ~, pw_out] = signrank(immo_vals(paired_mask), other_vals(paired_mask), 'tail', tail_dir);
                        end
                        pw_pvals(pg, dc_other, wi_idx) = p_pw;
                        pw_tstat(pg, dc_other, wi_idx) = pw_out.signedrank;
                        if p_pw < 0.05
                            xp_other = x_positions(dc_other);
                            text(xp_other + x_off_star, yl_pw(2) + y_pw_gap * wi_idx, '*', ...
                                'FontSize', 12, 'FontWeight', 'bold', ...
                                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                                'Color', clr, 'Clipping', 'off');
                        end
                    end
                end
            end
        end
        phase_amp_stats(sp).name = sp_title;
        phase_amp_stats(sp).anova_p = p_anova_c;
        phase_amp_stats(sp).anova_F = F_anova_c;
        phase_amp_stats(sp).anova_df1 = df1_anova_c;
        phase_amp_stats(sp).anova_df2 = df2_anova_c;
        phase_amp_stats(sp).anova_labels = combo_labels_c;
        phase_amp_stats(sp).anova2_groups    = tw_defs_c(:,1);          % {'Rew','Cen'}
        phase_amp_stats(sp).anova2_effects   = {'v','win','v:win'};
        phase_amp_stats(sp).anova2_stat_kind = tw_stat_kind;            % 'F' or 'Chi2'
        phase_amp_stats(sp).anova2_stat      = F_tw;                    % rows=groups, cols=effects
        phase_amp_stats(sp).anova2_df1       = df1_tw;
        phase_amp_stats(sp).anova2_df_err    = df_err_tw;
        phase_amp_stats(sp).anova2_p         = p_tw;
        phase_amp_stats(sp).pairwise_test = 'signrank';
        phase_amp_stats(sp).pairwise_p = pw_pvals;
        phase_amp_stats(sp).pairwise_tstat = pw_tstat;

        if sp == 1
            h_leg = gobjects(2,1);
            for ww_l = 1:2
                h_leg(ww_l) = scatter(nan, nan, 30, plot_win_colors(ww_l,:), 'filled');
            end
            legend(h_leg, plot_win_names, 'FontSize', 8, 'Location', 'best');
        end
    end

    % ============= Write statistics report (subplots 1-3) to txt =============
    stat_file = fullfile(datadir, ...
        sprintf('SupplementaryFig_7f_PhaseAmp_stats_hd%d.txt', history_dependent));
    fid_stat = fopen(stat_file, 'w');
    fprintf(fid_stat, 'Supplementary Fig. 7f PhaseAmp - Statistics Report (subplots 1-3)\n');
    fprintf(fid_stat, 'history_dependent = %d, mean_seq_type = %d\n', history_dependent, mean_seq_type);
    fprintf(fid_stat, 'Generated: %s\n', datestr(now));
    fprintf(fid_stat, 'ANOVA (1-way): F-statistic with (df1, df2); circular uses Watson-Williams F-test.\n');
    fprintf(fid_stat, 'ANOVA (2-way): factor1=v (behavior), factor2=win (Remote/Local), with interaction.\n');
    fprintf(fid_stat, '   Circular (sp=1,2): Harrison-Kanji (circ_hktest); reports F (high kappa) or Chi2 (low kappa).\n');
    fprintf(fid_stat, '   Linear   (sp=3):   anovan; reports F.\n');
    fprintf(fid_stat, 'Pairwise test: signrank, W = signed-rank statistic.\n\n');

    pw_groups_rep = {1, 'Reward Immobility (dc=1)', [2:7, 14, 15]; ...
                     2, 'Center Immobility (dc=8)', 9:13};
    win_names_rep = {'Remote (w=1)', 'Local  (w=3)'};

    for sp = 1:3
        ss = phase_amp_stats(sp);
        fprintf(fid_stat, '============================================================\n');
        fprintf(fid_stat, 'Subplot %d: %s\n', sp, ss.name);
        fprintf(fid_stat, '============================================================\n');
        fprintf(fid_stat, 'ANOVA (1-way):\n');
        for ci = 1:length(ss.anova_p)
            fprintf(fid_stat, '  %-15s F(%d,%d) = %9.4f, p = %.3e\n', ...
                ss.anova_labels{ci}, ss.anova_df1(ci), ss.anova_df2(ci), ...
                ss.anova_F(ci), ss.anova_p(ci));
        end
        fprintf(fid_stat, '\nANOVA (2-way) v x win:\n');
        eff_names = ss.anova2_effects;
        for gi = 1:length(ss.anova2_groups)
            kind = ss.anova2_stat_kind{gi};
            if isempty(kind), continue; end
            fprintf(fid_stat, '  %s group:\n', ss.anova2_groups{gi});
            for ei = 1:3
                if strcmp(kind, 'F')
                    fprintf(fid_stat, '    %-6s: F(%d,%d) = %9.4f, p = %.3e\n', ...
                        eff_names{ei}, ss.anova2_df1(gi,ei), ss.anova2_df_err(gi), ...
                        ss.anova2_stat(gi,ei), ss.anova2_p(gi,ei));
                else
                    fprintf(fid_stat, '    %-6s: Chi2(%d) = %9.4f, p = %.3e\n', ...
                        eff_names{ei}, ss.anova2_df1(gi,ei), ...
                        ss.anova2_stat(gi,ei), ss.anova2_p(gi,ei));
                end
            end
        end
        for pgi = 1:size(pw_groups_rep, 1)
            pg = pw_groups_rep{pgi, 1};
            fprintf(fid_stat, '\nPairwise signrank: %s vs others\n', pw_groups_rep{pgi, 2});
            for wi_idx = 1:2
                fprintf(fid_stat, '  %s:\n', win_names_rep{wi_idx});
                for dc_other = pw_groups_rep{pgi, 3}
                    p_v = ss.pairwise_p(pg, dc_other, wi_idx);
                    w_v = ss.pairwise_tstat(pg, dc_other, wi_idx);
                    if ~isnan(p_v)
                        fprintf(fid_stat, '    vs %-9s (dc=%2d): W = %9.2f, p = %.3e\n', ...
                            dist_conditions{dc_other, 3}, dc_other, w_v, p_v);
                    end
                end
            end
        end
        fprintf(fid_stat, '\n');
    end
    fclose(fid_stat);
    fprintf('Stats report written to: %s\n', stat_file);

    % ---- Source Data Supp7f, Supp7g: this decoder's rows --------------------------
    % One row per session and condition; for center conditions the remote column is
    % the combined w1/w2 value.
    idx_cols = table(repmat((1:16)', nCond, 1), ...
        reshape(repmat(cond_tags, 16, 1), [], 1), ...
        repmat(dec_name(hi), 16*nCond, 1), ...
        'VariableNames', {'session', 'condition', 'decoder'});
    Gv = nan(16*nCond, 6);
    Fv = nan(16*nCond, 6);
    for dc = 1:nCond
        b_dc = dist_conditions{dc, 1};
        v_dc = dist_conditions{dc, 2};
        rr = (dc-1)*16 + (1:16);
        for m = 1:nMetrics
            Gv(rr, (m-1)*2 + 1) = metric_data_comb{m,1}(:, b_dc, v_dc, 1);
            Gv(rr, (m-1)*2 + 2) = metric_data_comb{m,1}(:, b_dc, v_dc, 3);
        end
        Fv(rr, 1) = phase_wm_comb(:, dc, 1);
        Fv(rr, 2) = phase_wm_comb(:, dc, 3);
        Fv(rr, 3) = phase_min_comb(:, dc, 1);
        Fv(rr, 4) = phase_min_comb(:, dc, 3);
        Fv(rr, 5) = amp_at_wm_comb(:, dc, 1);
        Fv(rr, 6) = amp_at_wm_comb(:, dc, 3);
    end
    Supp7g_parts{hi} = [idx_cols, array2table(Gv, 'VariableNames', ...
        {'spearman_remote', 'spearman_local', ...
         'quad_index_remote', 'quad_index_local', ...
         'linesweep_slope_remote_cm_cycle', 'linesweep_slope_local_cm_cycle'})];
    Supp7f_parts{hi} = [idx_cols, array2table(Fv, 'VariableNames', ...
        {'peak_density_phase_remote_deg', 'peak_density_phase_local_deg', ...
         'minimal_density_phase_remote_deg', 'minimal_density_phase_local_deg', ...
         'peak_probability_density_remote', 'peak_probability_density_local'})];
end

% Font size 8 so the rotated labels and titles fit.
figure(h_phase);
sgtitle('Supplementary Fig. 7f - peak-density phase, minimal-density phase, peak probability density (top: memoryless, bottom: history-dependent)', ...
    'FontSize', 11);
save_figure('SupplementaryFig_7f_PhaseAmp', 8);

figure(h_slope);
sgtitle(sprintf('Supplementary Fig. 7g - theta sequence trajectory metrics, %s (top: memoryless, bottom: history-dependent)', ...
    stat_test), 'FontSize', 11);
save_figure('SupplementaryFig_7g_SlopeMetrics', 8);

source_data_write('Supp7f', vertcat(Supp7f_parts{:}));
source_data_write('Supp7g', vertcat(Supp7g_parts{:}));

% === Local function: Watson-Williams Circular ANOVA ===
function [p, F, df1, df2] = circ_anova_local(rads, groups)
    p = nan; F = nan; df1 = nan; df2 = nan;
    if isempty(rads) || isempty(groups), return; end
    u_grps = unique(groups);
    k = length(u_grps);
    if k < 2, return; end
    N = length(rads);
    df1 = k - 1; df2 = N - k;
    rw_sum = 0;
    for g = 1:k
        cur = rads(groups == u_grps(g));
        Rj = abs(sum(exp(1i * cur)));
        rw_sum = rw_sum + Rj;
    end
    R_all = abs(sum(exp(1i * rads)));
    num = (N - k) * (rw_sum - R_all);
    den = (k - 1) * (N - rw_sum);
    if den <= 0 || rw_sum >= N
        p = 1; F = 0;
    else
        F = num / den;
        p = fcdf(F, df1, df2, 'upper');
    end
end
