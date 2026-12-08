% generate_Figure_2_cycle.m
% -----------------------------------------------------------------------------
% Figure 2a-g: theta-cycle LFP, CSD and cycle properties by behavior, 16 sessions.
% LFP and CSD use 6 behaviors; cycle properties use 8 (running split at 30 and
% 50 cm/s). CSD is correlated with immobility (with a shuffle control), and
% Kruskal-Wallis and paired signed-rank tests compare behaviors.
%
% Inputs (per session): theta_trough_trough_2_v4 and Analyze_Theta_Cycle_Broad (from
%   theta_sequence_ripple_analysis), SessionSummary_behavior_states_efficient,
%   SessionSet16.
% Output: cache Figure2_theta_quantification_review_v3 (built on first run), two
%   figures, statistics files, and Source Data for Figure 2a-g.
% Requires: Statistics toolbox.
%---------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
datadir=paths.processed_data_dir;
puor=slanCM('PuOr');puor=puor(256:-1:1,:);
plotcolors=slanCM('dense',16);
defaultcolor6=slanCM('deep',6);

% Behavior names - 6 categories for LFP/CSD
beh_names_6 = behavior_labels();
beh_names_6_raw = behavior_labels('tags');
% Behavior names - 8 categories for theta cycle properties (running subdivided by velocity)
beh_names_8 = [behavior_labels(), {'run slow','run medium','run fast'}];
beh_names_8(6) = [];   % the undivided 'running' is replaced by the three velocity groups
beh_names_8_raw = [behavior_labels('tags'), {'run_slow_v30','run_medium_v30_50','run_fast_v50'}];
beh_names_8_raw(6) = [];

if ~exist(fullfile(datadir,'Figure2_theta_quantification_review_v3.mat'),'file')  % recompute only if the cached dataset is missing
    % Load behavior data
    cd(datadir); load('SessionSummary_behavior_states_efficient.mat');
    
    HPC_layer_name=hpc_layer_labels('probe11');
    propnamegroup={'Behavior','Duration','Theta Peak Power','Theta Prominence','Ascending Half Dur','Descending Half Dur',...
        'Descend/Ascend','MML Sink','MML Source','Sink Percentile','Source Percentile','Theta Peak Percentile','Theta Trough Percentile'};
    thetacycle_csdset=[];thetacycle_N_6=[];thetacycle_N_8=[];
    thetacyclegroup_6=cell(16,6); % session x behavior (6 categories for CSD)
    thetacyclegroup_8=cell(16,8); % session x behavior (8 categories for properties)
    corr_csd=[];thetacycle_lfp=[];corr_csd_shuffle=[];

    for in=1:16
        savedir=SessionSet16{in};
        cd(savedir);
        load('theta_trough_trough_2_v4','thetacycle');
        load('Analyze_Theta_Cycle_Broad','CSDall_trial','reftheta','lfptime_trial', 'dHPC_layer7channel3','lfpz_trial');
        
        % Exclude sleep box data
        ind=thetacycle(:,79)==0;
        thetacycle=thetacycle(ind,:);
        
        % Assign behavior states to theta cycles using time matching
        S=S_set{in}; P=P_set{in};
        
        % Load Position_Data to get velocity for running subdivision
        %load('Position_Data_Maze','Position_Data');velocity = Position_Data(:,5); % velocity in cm/s
        behavior_position=Position_Video_Set{in};
        velocity=behavior_position(:,5); % centroid speed
        
        % Create 6-category behavior state vector (for LFP/CSD)
        states_6 = double(S.immobility) + 2*double(S.rear_like) + 3*double(S.mini_movement) + ...
            4*double(S.head_scan) + 5*double(S.in_place_turn) + 6*double(S.running);
        
        % Create 8-category behavior state vector (for theta cycle properties)
        % 1=immobility, 2=rear_like, 3=mini_movement, 4=head_scan, 5=in_place_turn
        % 6=run_slow (v<=30), 7=run_medium (30<v<=50), 8=run_fast (v>50)
        states_8 = double(S.immobility) + 2*double(S.rear_like) + 3*double(S.mini_movement) + ...
            4*double(S.head_scan) + 5*double(S.in_place_turn);
        run_slow = S.running & (velocity <= 30);
        run_medium = S.running & (velocity > 30) & (velocity <= 50);
        run_fast = S.running & (velocity > 50);
        states_8 = states_8 + 6*double(run_slow) + 7*double(run_medium) + 8*double(run_fast);
        
        ruler=P.time_sec;
        template=thetacycle(:,6); % theta cycle time
        [outputindex,~] = match(template, ruler, 0);
        thetacycle(:,86) = states_6(outputindex);  % 6-category for CSD/LFP
        thetacycle(:,87) = states_8(outputindex);  % 8-category for properties
        
        % Count theta cycles per behavior (both 6 and 8 categories)
        for b=1:6
            thetacycle_N_6(in,b) = sum(thetacycle(:,86)==b);
        end
        for b=1:8
            thetacycle_N_8(in,b) = sum(thetacycle(:,87)==b);
        end
        
        % Compute CSD and LFP for each behavior (6 categories)
        thetacycle_csd=[];
        for i=1:36  % 36 phase bins (10 degrees each)
            indi=ceil(reftheta(:,4)/10)==i;
            for b=1:6
                indb=thetacycle(:,86)==b;
                lia=ismember(lfptime_trial(:,5),thetacycle(indb,13));
                ind_phase = lia & indi;
                thetacycle_csd(b,i,:)=nanmean(CSDall_trial(:,ind_phase),2);
                thetacycle_lfp(b,i,:,in)=nanmean(lfpz_trial(ind_phase,:),1);
            end
        end
        thetacycle_csdset{in}=thetacycle_csd;
        
        % Compute CSD correlation between behaviors (compare each to immobility) - 6 categories
        a1=squeeze(thetacycle_csd(1,:,:));a1=a1(:); % immobility as reference
        for b=2:6
            a=squeeze(thetacycle_csd(b,:,:));a=a(:);
            [r,p]=corrcoef(a,a1);
            corr_csd(in,b-1,:)=[r(2),p(2)];
        end
        
        % Shuffle test for correlation - 6 categories
        for sh=1:100
            psh=randperm(length(a1));
            a1_sh=a1(psh);
            for b=2:6
                a=squeeze(thetacycle_csd(b,:,:));a=a(:);
                [r,p]=corrcoef(a,a1_sh);
                corr_csd_shuffle(sh,b-1,:,in)=[r(2),p(2)];
            end
        end
        
        % Store theta cycle properties grouped by behavior (both 6 and 8 categories)
        for b=1:6
            indb=thetacycle(:,86)==b;
            thetacyclegroup_6{in,b}=thetacycle(indb,[10,3,4,8,15,14,16,17,19,18,20,7,5]);
        end
        for b=1:8
            indb=thetacycle(:,87)==b;
            % Columns: 10=velocity, 3=duration, 4=power, 8=prominence, 15=asc half, 14=desc half, 16=ratio, 17=MML sink, 19=MML source, 18=sink pct, 20=source pct, 7=peak pct, 5=trough pct
            thetacyclegroup_8{in,b}=thetacycle(indb,[10,3,4,8,15,14,16,17,19,18,20,7,5]);
        end
        % Save checkpoint after each session
        cd(datadir);save('Figure2_theta_quantification_review_v3_checkpoint','corr_csd_shuffle','corr_csd',...
            'thetacyclegroup_6','thetacyclegroup_8','thetacycle_csdset','thetacycle_N_6','thetacycle_N_8',...
            'thetacycle_lfp','HPC_layer_name','propnamegroup','beh_names_6','beh_names_6_raw','beh_names_8','beh_names_8_raw','-v7.3');
        fprintf('Session %d/16 completed and saved\n', in);
    end
    
    cd(datadir);save('Figure2_theta_quantification_review_v3','corr_csd_shuffle','corr_csd',...
        'thetacyclegroup_6','thetacyclegroup_8','thetacycle_csdset','thetacycle_N_6','thetacycle_N_8',...
        'thetacycle_lfp','HPC_layer_name','propnamegroup','beh_names_6','beh_names_6_raw','beh_names_8','beh_names_8_raw','-v7.3');
else
    cd(datadir);load('Figure2_theta_quantification_review_v3');
    % Reset the behavior and layer names after loading the cache.
    HPC_layer_name = hpc_layer_labels('probe11');
    beh_names_6 = behavior_labels();
    beh_names_6_raw = behavior_labels('tags');
    beh_names_8 = [behavior_labels(), {'run slow','run medium','run fast'}];
    beh_names_8(6) = [];
    beh_names_8_raw = [behavior_labels('tags'), {'run_slow_v30','run_medium_v30_50','run_fast_v50'}];
    beh_names_8_raw(6) = [];
end

%---------------------------------------------------------------------------------
% 1. below generate Figure 2b - mean LFP by layer, 6 behaviors x 36 phase bins, averaged across 16 sessions
pn1=1;pn2=3;
figure(3);clf;set(gcf,'Color','w');subplot(pn1,pn2,1);
for h=1:7
    as=[];
    for b=1:6
        a=squeeze(thetacycle_lfp(b,:,h,:));
        as=[as;a];
    end
    hold on;plot([5:10:6*360-5],8-h+nanmean(as,2),'k');
end
xticks([0:360:360*6]);xlabel('Theta Phase');ylabel('Mean LFP Voltage (z)');xlim([0 360*6]);
yticks([1:7]);yticklabels(HPC_layer_name(7:-1:1));xline([0:360:6*360],'k');
title('Mean LFP by Layer');

% ---- Source Data 2b -------------------------------------------------------
% The 16 per-session curves for the 7 dorsal layers (without the plotting offset).
layer_tag = hpc_layer_labels('tags');
beh_disp  = behavior_labels();
nPhase    = size(thetacycle_lfp,2);
phase_deg = (5:10:(nPhase*10-5))';
T2b = table(repelem((1:16)', 6*nPhase, 1), ...
            repmat(repelem(beh_disp(:), nPhase, 1), 16, 1), ...
            repmat(phase_deg, 16*6, 1), ...
            'VariableNames', {'session','behavior','phase_deg'});
for h = 1:7
    col = nan(16*6*nPhase, 1);
    for s = 1:16
        for b = 1:6
            col(((s-1)*6 + (b-1))*nPhase + (1:nPhase)) = thetacycle_lfp(b,:,h,s);
        end
    end
    T2b.([layer_tag{h} '_LFPz']) = col;
end
source_data_write('2b', T2b);

% 2. below generate Figure 2e - mean theta CSD, rat 1149 session 1 (in=1), 6 behaviors, LFP traces overlaid
a1=subplot(pn1,pn2,2);in=1;
savedir=SessionSet16{in};
cd(savedir);load('Analyze_Theta_Cycle_Broad','dHPC_layer7channel3');
thetacycle_csd=thetacycle_csdset{in};
% Concatenate CSD for all 6 behaviors
a=[];b_lfp=[];
for b=1:6
    a=[a,squeeze(thetacycle_csd(b,:,:))'];
    b_lfp=[b_lfp,squeeze(thetacycle_lfp(b,:,1:7,in))'];
end
imagesc([0 36*6],[],a);set(gca,'YDir','normal');
for bline=1:6
    xline(bline*36,'k');
end
colormap(a1,puor);
for i=1:7
    hold on;plot([1:36*6],b_lfp(i,:)*3+dHPC_layer7channel3(i,4),'k');
end
hold on;plot([0 0],[0 1]*3+dHPC_layer7channel3(2,4),'r');
yticks(dHPC_layer7channel3(end:-1:1,4));yticklabels(HPC_layer_name(7:-1:1));ylabel('Channel on Probe');
xticks([0.5:1:5.5]*36);xticklabels(beh_names_6);xlabel('Theta cycles grouped by behavior type');
title('Mean Theta CSD for Example Session');colorbar;caxis(max(abs(a(:)))*[-1 1]);

% ---- Source Data 2e -------------------------------------------------------
% Rows: theta phase; columns: probe channels (CSD, layer rows named), then the 7
% overlaid LFP traces.
csd_ex = thetacycle_csdset{in};
nCSD   = size(csd_ex,3);
csd_names = arrayfun(@(c) sprintf('CSD_ch%03d', c), (1:nCSD)', 'UniformOutput', false)';
lay_row = round(dHPC_layer7channel3(1:7,4));
if ~isequal(lay_row, dHPC_layer7channel3(1:7,4)) || any(lay_row < 1 | lay_row > nCSD)
    error('generate_Figure_2_cycle:layerRow', ...
        'dHPC_layer7channel3(:,4) is not a CSD row index in 1..%d; 2e column names would be wrong.', nCSD);
end
csd_names(lay_row) = strcat(csd_names(lay_row), '_', layer_tag);
csd_block = nan(6*nPhase, nCSD);
lfp_block = nan(6*nPhase, 7);
for b = 1:6
    csd_block((b-1)*nPhase + (1:nPhase), :) = squeeze(csd_ex(b,:,:));
    lfp_block((b-1)*nPhase + (1:nPhase), :) = squeeze(thetacycle_lfp(b,:,1:7,in));
end
T2e = [table(repelem(beh_disp(:), nPhase, 1), repmat(phase_deg, 6, 1), ...
             'VariableNames', {'behavior','phase_deg'}), ...
       array2table(csd_block, 'VariableNames', csd_names), ...
       array2table(lfp_block, 'VariableNames', strcat(layer_tag,'_LFPz'))];
source_data_write('2e', T2e);

% 3. below generate Figure 2f - CSD correlation with immobility, 16 sessions over the shuffle swarm
figure(3);subplot(pn1,pn2,3);
nShuffle = size(corr_csd_shuffle,1);
nSessions = 16;
x = [];y = [];
for b=2:6
    x = [x, (b-1)*ones(1,nShuffle*nSessions)];
    y_shuff = corr_csd_shuffle(:,b-1,1,:);
    y = [y, y_shuff(:)'];
end
swarmchart(x,y,5,[1 1 1]*0.4,'.');
for in=1:16
    hold on;plot([1:5],corr_csd(in,:,1),'ko-');
end
xlim([0.5 5.5]);xticks([1:5]);
xticklabels(strcat('immobility vs', {' '}, beh_names_6(2:6)));
ylabel('Correlation coefficient');ylim([-0.2 1.1]);
xlabel('Theta CSD Pair: immobility vs');title('CSD Correlation with Immobility');
legend('Shuffle','Session Data');

% ---- Source Data 2f -------------------------------------------------------
% Two files: observed correlations (one row per session) and the shuffle (one row
% per draw), both from the cache.
cmp_tag = strcat('corr_immobility_vs_', beh_names_6_raw(2:6));
T2f = array2table([(1:16)', corr_csd(:,:,1)], ...
    'VariableNames', [{'session'}, cmp_tag]);
source_data_write('2f', T2f);

T2f_shuffle = table(repmat((1:nShuffle)', 16, 1), repelem((1:16)', nShuffle, 1), ...
    'VariableNames', {'shuffle_draw','session'});
for k = 1:5
    T2f_shuffle.(cmp_tag{k}) = reshape(squeeze(corr_csd_shuffle(:,k,1,:)), [], 1);
end
source_data_write('2f', T2f_shuffle, 'shuffle');

% 4. below generate Figures 2c, 2a, 2d, 2g - theta cycle properties by behavior, 8 categories
defaultcolor8=slanCM('deep',8);
propset=[2,3,5,6,7,8,9];
propnamegroup_short = {'Duration (s)', 'Theta Power', 'Asc Half (s)', 'Desc Half (s)', ...
    'Desc/Asc Ratio', 'MML Sink', 'MML Source'};
% Signrank tail direction (imm vs other): higher=imm>other -> 'right', lower=imm<other -> 'left'
tail_dirs = {'right', 'left', 'both', 'right', 'right', 'right', 'left'};
% Columns: 1=velocity, 2=duration, 3=power, 4=prominence, 5=asc half, 6=desc half, 7=ratio, 8=MML sink, 9=MML source, 10=sink pct, 11=source pct, 12=peak pct, 13=trough pct

% Create separate figure for 8-category theta cycle properties
figure(4);clf;set(gcf,'Color','w');
t = tiledlayout(2,4,'TileSpacing','compact','Padding','compact');

% Initialize stats_KW cell array: {Property, pval, chi2, df}
stats_KW = cell(length(propset)+1, 4);
stats_KW(1,:) = {'Property', 'pval', 'chi2', 'df'};

% Initialize stats_SR cell array: {Property, Comparison, pval, zval}
stats_SR = cell(length(propset)*7 + 1, 4);
stats_SR(1,:) = {'Property', 'Comparison', 'pval', 'zval'};
sr_row_idx = 2;

% Initialize stats_table for pairwise comparisons
stats_table = cell(length(propset)+1, 10);
stats_table{1,1} = 'Property';
stats_table{1,2} = 'Kruskal-Wallis chi2';
stats_table{1,3} = 'Kruskal-Wallis p';
stats_table{1,4} = 'imm vs rear p';
stats_table{1,5} = 'imm vs mini p';
stats_table{1,6} = 'imm vs head p';
stats_table{1,7} = 'imm vs turn p';
stats_table{1,8} = 'imm vs run_slow p';
stats_table{1,9} = 'imm vs run_med p';
stats_table{1,10} = 'imm vs run_fast p';

% Numeric arrays of paired signrank W (signedrank) and P, rows=property, cols=behavior 2:8
W_mat = nan(length(propset), 7);
P_mat = nan(length(propset), 7);

% Keep the session medians of every property for the Source Data.
session_medians_all = nan(16, 8, length(propset));

% pid   propset column   quantity                published panel
%  1      2              duration                2c
%  2      3              peak theta power        2a
%  3      5              ascending half          2d (middle sub-axis)
%  4      6              descending half         2d (bottom sub-axis)
%  5      7              descending/ascending    2d (top sub-axis)
%  6      8              DG mml sink             2g (left sub-axis)
%  7      9              DG mml source           2g (right sub-axis)
for pid=1:7
    p=propset(pid);
    nexttile;
    
    % Collect all data points for boxplot (session medians)
    all_data = [];
    group_labels = [];
    session_medians = nan(16, 8);
    
    for b = 1:8
        for in = 1:16
            if ~isempty(thetacyclegroup_8{in,b})
                vals = thetacyclegroup_8{in,b}(:,p);
                med_val = nanmedian(vals);
                all_data = [all_data; med_val];
                group_labels = [group_labels; b];
                session_medians(in, b) = med_val;
            end
        end
    end
    
    session_medians_all(:,:,pid) = session_medians;

    % Remove NaN values
    valid_idx = ~isnan(all_data);
    all_data = all_data(valid_idx);
    group_labels = group_labels(valid_idx);
    
    % Calculate Mean and SEM for Bar Plot
    mean_vals = nan(1,8);
    sem_vals = nan(1,8);
    for b = 1:8
        vals = all_data(group_labels == b);
        mean_vals(b) = mean(vals);
        sem_vals(b) = std(vals) / sqrt(length(vals));
    end
    
    % Create Bar Plot with Error Bars
    x_bar=[1,3:1:6,8:1:10];
    b_plot = bar(x_bar, mean_vals, 'FaceColor', 'none', 'EdgeColor', 'k');
    hold on;
    errorbar(x_bar, mean_vals, sem_vals, 'k', 'linestyle', 'none', 'CapSize', 10);
    
    % Overlay individual session medians with color by behavior
    for b = 1:8
        idx = group_labels == b;
        x_jitter = x_bar(b) + 0.1*(rand(sum(idx),1)-0.5);
        scatter(x_jitter, all_data(idx), 30, defaultcolor8(b,:), 'filled', 'MarkerFaceAlpha', 0.7);
    end
    
    % Statistics: Kruskal-Wallis test
    [pval, tbl, stats] = kruskalwallis(all_data, group_labels, 'off');
    chi2_val = tbl{2,5};
    df = tbl{2,3};
    fprintf('%s: chi2 = %.3f, df = %d, p = %.4f\n', propnamegroup_short{pid}, chi2_val, df, pval);
    stats_KW(pid+1, :) = {propnamegroup_short{pid}, pval, chi2_val, df};
    
    stats_table{pid+1, 1} = propnamegroup_short{pid};
    stats_table{pid+1, 2} = chi2_val;
    stats_table{pid+1, 3} = pval;
    
    % Pairwise comparisons: immobility vs each other behavior
    imm_data = session_medians(:, 1);
    tail_dir = tail_dirs{pid};
    for b = 2:8
        other_data = session_medians(:, b);
        valid_pair = ~isnan(imm_data) & ~isnan(other_data);
        if sum(valid_pair) >= 5
            % Use 'exact' method to get Z-score; tail set per property
            [p_pair, ~, stats_sr] = signrank(imm_data(valid_pair), other_data(valid_pair), ...
                'method', 'exact', 'tail', tail_dir);
            stats_table{pid+1, b+2} = p_pair;
            W_mat(pid, b-1) = stats_sr.signedrank;
            P_mat(pid, b-1) = p_pair;

            comparison_label = ['imm vs ' beh_names_8{b} ' (' tail_dir ')'];
            stats_SR(sr_row_idx, :) = {propnamegroup_short{pid}, comparison_label, p_pair, stats_sr.signedrank};
            sr_row_idx = sr_row_idx + 1;
        else
            stats_table{pid+1, b+2} = NaN;

            comparison_label = ['imm vs ' beh_names_8{b} ' (' tail_dir ')'];
            stats_SR(sr_row_idx, :) = {propnamegroup_short{pid}, comparison_label, NaN, NaN};
            sr_row_idx = sr_row_idx + 1;
        end
    end
    
    xticks(x_bar);xticklabels(beh_names_8);xlabel('Behavior Type');
    ylabel(propnamegroup_short{pid});
    title([propnamegroup_short{pid}, ' (p=', num2str(pval,2), ')']);
    
    % Post-hoc: compare run_fast (8) vs immobility (1)
    idx1 = group_labels == 1;
    idx8 = group_labels == 8;
    if sum(idx1) > 0 && sum(idx8) > 0
        [p_pair, ~, ~] = signrank(all_data(idx1), all_data(idx8));
        %text(0.5, 0.95, ['imm vs run\_fast: p=', num2str(p_pair,2)], 'Units', 'normalized', 'FontSize', 8);
    end
    
end

% ---- Source Data 2a, 2c, 2d, 2g -------------------------------------------
% One row per session, one column per behavior (sub-axis name as column prefix).
beh_tag_ref = behavior_labels('tags');
if numel(beh_names_8_raw) ~= 8 || ~isequal(beh_names_8_raw(1:5), beh_tag_ref(1:5))
    error('generate_Figure_2_cycle:behOrder', ...
        'beh_names_8_raw no longer starts with behavior_labels(''tags''); Source Data column names would be wrong.');
end
sd_cols = @(prefix) strcat(prefix, beh_names_8_raw);

T2a = array2table([(1:16)', session_medians_all(:,:,2)], ...
    'VariableNames', [{'session'}, sd_cols('peak_theta_power_z_')]);
source_data_write('2a', T2a);

T2c = array2table([(1:16)', session_medians_all(:,:,1)], ...
    'VariableNames', [{'session'}, sd_cols('cycle_duration_s_')]);
source_data_write('2c', T2c);

T2d = array2table([(1:16)', session_medians_all(:,:,5), ...
                            session_medians_all(:,:,3), ...
                            session_medians_all(:,:,4)], ...
    'VariableNames', [{'session'}, sd_cols('desc_asc_ratio_'), ...
                      sd_cols('ascending_half_s_'), sd_cols('descending_half_s_')]);
source_data_write('2d', T2d);

T2g = array2table([(1:16)', session_medians_all(:,:,6), session_medians_all(:,:,7)], ...
    'VariableNames', [{'session'}, sd_cols('DGmml_sink_'), sd_cols('DGmml_source_')]);
source_data_write('2g', T2g);

% 5. Theta cycle count by behavior, 8 categories - not published
figure(4);%subplot(pn1_prop,pn2_prop,8);
nexttile;
bar(x_bar,mean(thetacycle_N_8,1),'FaceColor',[0.5 0.5 0.5]);
hold on;errorbar(x_bar,mean(thetacycle_N_8,1),std(thetacycle_N_8,1)/sqrt(16),'k','LineStyle','none');
xticks([1:8]);xticklabels(beh_names_8);xlabel('Behavior Type');
ylabel('Number of Theta Cycles');title('Theta Cycle Count by Behavior (8 cat)');

% Save figure(3) - panels 2b, 2e, 2f
figure(3);
figure_title='Figure_2_theta_CSD';
save_figure(figure_title);

% Save figure(4) - panels 2c, 2a, 2d, 2g, and the unpublished count tile
figure(4);
figure_title='Figure_2_theta_properties';
save_figure(figure_title);

cd(datadir);save('Figure_2_theta_statistics','stats_table','stats_KW','stats_SR','W_mat','P_mat');

% summary of paired Wilcoxon signed-rank results ---
tail_label = struct('right','one-sided (imm > other)', ...
                    'left','one-sided (imm < other)', ...
                    'both','two-sided');
mul_sym = char(215); % ×
fmt_W = @(x) sprintf('%g', x);
fmt_P = @(x) regexprep(sprintf('%.3g', x), 'e([+-]?)0*(\d+)', [mul_sym '10^$1$2']);
txt_path = fullfile(datadir, 'Figure_2_signrank_summary.txt');
fid = fopen(txt_path, 'w');
fprintf(fid, 'Paired Wilcoxon signed rank test: immobility vs each other behavior\n');
fprintf(fid, 'Order: %s\n\n', strjoin(beh_names_8(2:end), ', '));
for pid = 1:length(propset)
    Wstr = strjoin(arrayfun(fmt_W, W_mat(pid,:), 'UniformOutput', false), ', ');
    Pstr = strjoin(arrayfun(fmt_P, P_mat(pid,:), 'UniformOutput', false), ', ');
    fprintf(fid, '%s (immobility v.s. rearing (R), micromovements (M), head scanning (H), turning (T), three velocity groups during running): W = %s; P = %s; paired %s Wilcoxon signed rank test\n\n', ...
        propnamegroup_short{pid}, Wstr, Pstr, tail_label.(tail_dirs{pid}));
end
fclose(fid);
fprintf('Wrote signrank summary to %s\n', txt_path);
