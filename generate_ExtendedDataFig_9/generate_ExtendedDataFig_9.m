% generate_ExtendedDataFig_9.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 9: CSD and LFP around awake sharp-wave ripples (SWR) across the
% dorsal layers, compared with matched non-SWR periods (same velocity, theta power and
% theta phase; one random match per CA1 ripple). Awake ripples are split into high
% and low theta, plus SWS ripples. Also: ripple rate by behavior (a), theta power of
% awake SWRs (b) and the mean LFP across sessions (d).
%
% Run ExtendedDataFig_9_theta_SWR and generate_Figure4_cd_ripple first.
% Inputs: fig_ripple_theta_csd_lfp_v2_sync_layer and
%   fig5_ripple_theta_csd_lfp_mean_v2_sync_layer (from ExtendedDataFig_9_theta_SWR),
%   theta_delta_LFP_HPC, CSD_LFP_Visualization, HPC_Layer_Channel_LFP,
%   ripple_analysis_review_v2<suffix> (from generate_Figure4_cd_ripple), SessionSet16.
% Output: CA1_ripple1_match_sync_layer per session and cache
%   SupFigure_SWR_match_sync_layer (built on first run), two figures, and Source Data
%   for Extended Data Fig. 9a-d (9c is session 1 of the per-session figure).
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
velocity_dif=1;thetapower_dif=0.1;thetaphase_dif=5;halfwinN=150;
HPC_layer_name=hpc_layer_labels('probe11');
puor=slanCM('PuOr');puor=puor(256:-1:1,:);
if ~exist(fullfile(paths.processed_data_dir,'SupFigure_SWR_match_sync_layer.mat'),'file')  % recompute per-session matches + aggregate only if missing
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('fig_ripple_theta_csd_lfp_v2_sync_layer','ripple1');
    load('theta_delta_LFP_HPC.mat','thetapower', 'thetaphase','lfptime');
    load('CSD_LFP_Visualization.mat', 'CSDall');
    load('HPC_Layer_Channel_LFP.mat','LFP_HPC');   % base dorsal channels
    phase=thetaphase(:,4)-180;phase=phase+(phase<0)*360; % make thetapeak as 180; trough as 0
    ripple1=ripple1(ripple1(:,6)==1,:);
    LFP_HPC_z=zscore(LFP_HPC(:,1:7),0,1);
    lfptime(:,5:6)=[zscore(thetapower(:,4)),phase];
    % below randomly match a non-SWR period to each ripple with same velocity,
    % theta phase and theta power
    lfptime(:,7:8)=0;
    for i=1:size(ripple1,1)
        ind= lfptime(:,1)>=ripple1(i,1) & lfptime(:,1)<=ripple1(i,2) ;
        lfptime(ind,7)=lfptime(ind,7)+1;
    end
    lfptime(halfwinN+1:end,9)=lfptime(halfwinN+1: end,1)-lfptime(1:end-halfwinN,1);
    lfptime(1:end-halfwinN,10)=lfptime(halfwinN+1:end,1)-lfptime(1:end-halfwinN,1);
    lfptime(:,11)= (lfptime(:,9)*625/(halfwinN)>=0.9 & lfptime(:,9)*625/(halfwinN)<=1.1) & ...
        (lfptime(:,10)*625/(halfwinN)>=0.9 & lfptime(:,10)*625/(halfwinN)<=1.1);   
    ripple1match_csd=nan*ones(size(ripple1,1),size(CSDall,1),2*halfwinN+1);
    ripple1match_lfp=nan*ones(size(ripple1,1),7,2*halfwinN+1);
    ripple1match_lfp_z=nan*ones(size(ripple1,1),7,2*halfwinN+1);
    ripple1(:,26:27)=0;
    for i=1:size(ripple1,1)
        indmatch=lfptime(:,8)==0 & lfptime(:,11)==1 & lfptime(:,7)==0 & lfptime(:,3)>=0 & ...
            abs(ripple1(i,10)-lfptime(:,3))<velocity_dif & ...
            abs(ripple1(i,16)-lfptime(:,5))<thetapower_dif & ( abs(ripple1(i,17)-lfptime(:,6))<thetaphase_dif | abs(ripple1(i,17)-lfptime(:,6))>360-thetaphase_dif );
        ripple1(i,26)=sum(indmatch);
        if ripple1(i,26)>0
            lfpid=find(indmatch>0);
            shid=randperm(sum(indmatch),1);
            ripple1(i,27:28)=[lfpid(shid),lfptime(lfpid(shid),6)];
            ind= [ripple1(i,27)-halfwinN:ripple1(i,27)+halfwinN];
            ind2= [ripple1(i,27)-50:ripple1(i,27)+50];
            lfptime(ind2,8)=lfptime(ind2,8)+1;
            ripple1match_csd(i,:,:)=CSDall(:,ind);
            ripple1match_lfp(i,:,:)=LFP_HPC(ind,1:7)';
            ripple1match_lfp_z(i,:,:)=LFP_HPC_z(ind,1:7)';
        end
    end  
    cd(savedir);save('CA1_ripple1_match_sync_layer','ripple1match_lfp_z','ripple1match_lfp','ripple1match_csd','ripple1',...
        'halfwinN','velocity_dif','thetaphase_dif','thetapower_dif','lfptime','-v7.3');
    in
end

datadir=paths.processed_data_dir;
HPC_layer_name=hpc_layer_labels('probe11');
puor=slanCM('PuOr');puor=puor(256:-1:1,:); 
theta_time_cutoff=0.05;nn=[];mean_lfpmatch=[];mean_lfp_zmatch=[];mean_csdmatch=[];ripple1all=[];
figure(10);   % QC plot of the matched controls (not saved)
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('CA1_ripple1_match_sync_layer');
    load('HPC_Layer_Channel_LFP.mat','dHPC_layer7channel3');   % base dorsal channels
    load('CSD_LFP_Visualization.mat','channels');
    dHPC_layer7channel3(:,4)=0;   % recompute CSD row (col 4 not stored in the base 7x3 table)
    for i=1:7
        dHPC_layer7channel3(i,4)=find(channels(:,3)==dHPC_layer7channel3(i,2));
    end
    ripple1(:,22)=0;
    ind= ripple1(:,16)>0;%ripple1(:,15)<=theta_time_cutoff &
    ripple1(ind,22)=1;
    ripple1(:,29)=in;
    ripple1all=[ripple1all;ripple1];
    a1=[];a2=[];a3=[];a4=[];
    for r=1%:2
        for t=1:2
            if t==1
                ind=ripple1(:,22)==1 & ripple1(:,6)==r & ripple1(:,26)>0;
            elseif t==2
                ind=ripple1(:,22)==0 & ripple1(:,6)==r & ripple1(:,26)>0;
            end
            nn(in,r,t)=[sum(ind)];
            a=squeeze(nanmean(ripple1match_csd(ind,:,:),1));
            a1=[a1,a];mean_csdmatch{in,r,t}=a;
            a=squeeze(nanmean(ripple1match_lfp(ind,:,:),1));
            a2=[a2,a];mean_lfpmatch(in,r,t,:,:)=a;
            a=squeeze(nanmean(ripple1match_lfp_z(ind,:,:),1));
            a4=[a4,a];mean_lfp_zmatch(in,r,t,:,:)=a;
        end
    end
    a=squeeze(nn(in,:,:));
    subplot(4,4,in);
    imagesc(a1);set(gca,'YDir','normal');title(num2str(a(:)'));
    xline([1:6]*(2*halfwinN+1));colormap(puor);caxis(0.9*max(abs(a1(:)))*[-1 1]);colorbar;
    for k=1:7
        hold on;plot(a4(k,:)*6+dHPC_layer7channel3(k,4),'k');
    end
    yticks(dHPC_layer7channel3(end:-1:1,4));yticklabels(HPC_layer_name(7:-1:1));ylabel('Channel on Probe');%set(gca,'TickLength',[0 0]);
    xticks([0.5:1.5]*(2*halfwinN+1));xticklabels({'High theta-match','Low theta-match'});
    xlabel('Time around match peak (s)');
end
cd(datadir);save('SupFigure_SWR_match_sync_layer','mean_lfp_zmatch',"mean_csdmatch",'mean_lfpmatch','ripple1all','nn','-v7.3');
end

datadir=paths.processed_data_dir;
cd(homedir);load('fig5_ripple_theta_csd_lfp_mean_v2_sync_layer');nn1=nn;
cd(datadir);load('SupFigure_SWR_match_sync_layer');
m=2;
sess_names=session_labels();
% Five blocks for panels c and d: awake SWRs (high and low theta), sleep SWRs, and
% matched non-SWR periods (high and low theta).
block_names={'High theta power','Low theta power','Slow wave sleep', ...
             'Matched, high theta','Matched, low theta'};
for r=1%:2
    for in=1:16
        savedir=SessionSet16{in};
        cd(savedir);
        load('HPC_Layer_Channel_LFP.mat','dHPC_layer7channel3');   % base dorsal channels
        load('CSD_LFP_Visualization.mat','channels');
        dHPC_layer7channel3(:,4)=0;   % recompute CSD row (col 4 not stored in the base 7x3 table)
        for i=1:7
            dHPC_layer7channel3(i,4)=find(channels(:,3)==dHPC_layer7channel3(i,2));
        end
        n1=squeeze(nn1(in,r,:));n2=squeeze(nn(in,r,:));n=[n1(:);n2(:)];
        a1=[];a2=[];
        for t=1:3
            a=mean_csd{in,r,t};
            a=squeeze(a(:,:,m));a1=[a1,a];
            a=squeeze(mean_lfp_z(in,r,t,:,:,m));
            a2=[a2,a];
        end
        for t=1:2
            a=mean_csdmatch{in,r,t};a1=[a1,a];
            a=squeeze(mean_lfp_zmatch(in,r,t,:,:));
            a2=[a2,a];
        end
        figure(r);subplot(4,4,in);
        imagesc(a1);set(gca,'YDir','normal');title(sess_names{in});
        xline([1:5]*(2*halfwinN+1));colormap(puor);caxis(0.7*max(abs(a1(:)))*[-1 1]);colorbar;
        for k=1:7
            hold on;plot(a2(k,:)*3+dHPC_layer7channel3(k,4),'k');
        end
        hold on;plot([0 0]+3,[0 3]*3+dHPC_layer7channel3(4,4),'r');
        ylim([0.5 ceil(max(a2(1,:))*3)+dHPC_layer7channel3(1,4)+0.5]);
        yticks(dHPC_layer7channel3(end:-1:1,4));yticklabels(HPC_layer_name(7:-1:1));ylabel('Channel on Probe');%set(gca,'TickLength',[0 0]);
        xticks([0.5:4.5]*(2*halfwinN+1));
        if r==1
            xticklabels(block_names);
        else
            xticklabels({'theta-CA3','none-CA3','SWS-CA3'});
        end
        xlabel('Time around ripple peak (s)');
        if r==1 && in==1   % rat 1149 session 1 (panel 9c)
            sd17c_csd=a1; sd17c_lfp=a2; sd17c_layer_row=dHPC_layer7channel3(1:7,4);
            sd17c_ytop=ceil(max(a2(1,:))*3)+dHPC_layer7channel3(1,4);
        end
    end
    figure(r);figure_title=['ExtendedDataFig_9_csd_lfp_match_16sessions_SWRs'];save_figure(figure_title,12);
end

%% Source Data: Extended Data Fig. 9c (session 1)
% Rows: block x time sample. Columns: CSD rows within the plotted range (layer rows
% named), then the z-scored LFP traces.
layer_tag=hpc_layer_labels('tags');
nT=2*halfwinN+1; nBlk=numel(block_names);
t_s=(-halfwinN:halfwinN)'/625;
nCh=min(size(sd17c_csd,1), sd17c_ytop);
if any(sd17c_layer_row<1 | sd17c_layer_row>nCh | sd17c_layer_row~=round(sd17c_layer_row))
    error('generate_ExtendedDataFig_9:layerRow', ...
        'dHPC_layer7channel3(:,4) is not a CSD row inside the drawn 1..%d; 17c column names would be wrong.', nCh);
end
csd_names=arrayfun(@(c) sprintf('CSD_ch%03d', c), (1:nCh)', 'UniformOutput', false)';
csd_names(sd17c_layer_row)=strcat(csd_names(sd17c_layer_row), '_', layer_tag);
T17c=[table(repelem(block_names(:), nT, 1), repmat(t_s, nBlk, 1), 'VariableNames', {'block','time_s'}), ...
      array2table(sd17c_csd(1:nCh,:)', 'VariableNames', csd_names), ...
      array2table(sd17c_lfp', 'VariableNames', strcat(layer_tag, '_LFPz'))];
source_data_write('ED9c', T17c);

%% Combined Extended Data Fig. 9 panels abd (2x2)
% Load data needed for subplots 1-2 (from generate_Figure4_cd_ripple.m)
history_dependent = 1;
if history_dependent
    save_suffix = '_history_dependent';
else
    save_suffix = '_history_independent';
end
datadir2=paths.processed_data_dir;
cd(datadir2);load(['ripple_analysis_review_v2', save_suffix],'ripple_rate_b','ripple_rate_b2');

b_names = {'Reward', 'Center', 'Inbound', 'Outbound'};
sub_names = behavior_labels();
colors_dist = [0 0.4470 0.7410; 0.8500 0.3250 0.0980]; % Blue/Red

figure(2);
set(gcf, 'Position', [50 50 1200 900]);
set(gcf, 'Color', 'w');

% --- Subplot 1: Ripple occurrence rate by main behavior (subplot 9 from generate_Figure4_cd_ripple.m) ---
subplot(2, 2, 1);
mean_rate_b = nanmean(ripple_rate_b, 1);
sem_rate_b = nanstd(ripple_rate_b, 0, 1) / sqrt(16);
bar(1:4, mean_rate_b, 'FaceColor', [0.7 0.7 0.7]); hold on;
errorbar(1:4, mean_rate_b, sem_rate_b, 'k', 'linestyle', 'none', 'LineWidth', 2);
for i = 1:4
    x_jit = i + (rand(16,1)-0.5)*0.2;
    scatter(x_jit, ripple_rate_b(:,i), 10, [0.3 0.3 0.3], 'filled', 'MarkerFaceAlpha', 0.5);
end
xticks(1:4); xticklabels(b_names); xtickangle(45);
ylabel('Awake-SWRs occurrence rate (Hz)'); title('a: by maze zone');
yl = ylim; ylim([0 yl(2)]);
box off; set(gca,'TickDir','out');

% --- Subplot 2: Rate by sub-behavior for Reward & Center (subplot 10 from generate_Figure4_cd_ripple.m) ---
subplot(2, 2, 2);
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
ylabel('Rate (Hz)'); title('a: by behavior type, rat at reward or center');
legend(hb, {'Reward', 'Center'}, 'Location', 'northeast', 'FontSize', 8);
yl = ylim; ylim([0 yl(2)]);
box off; set(gca,'TickDir','out');

% --- Subplot 3: Panel b - Theta power histogram of awake SWRs ---
% ripple1all is loaded from SupFigure_SWR_match_sync_layer
% Column 16 = z-scored theta power at ripple peak
% Column 6  = ripple type (1 = CA1)
subplot(2, 2, 3);
edges = [-2.4:0.2:5.2];
edges_plot = [-2.3:0.2:5.1];
r = 1; % CA1 ripples
indr = ripple1all(:,6) == r;
[a] = histcounts(ripple1all(indr,16), edges);
a = a / sum(a);
bar(edges_plot, a, 'FaceAlpha', 0.7, 'FaceColor', [1 1 1]*0.3, 'EdgeColor', [0 0 0], 'LineWidth', 1);
hold on;
xline(0, 'r--', 'LineWidth', 2);
text(-1.5, max(a)*0.95, 'Low theta', 'FontSize', 12, 'HorizontalAlignment', 'center');
text(1.5, max(a)*0.95, 'High theta', 'FontSize', 12, 'HorizontalAlignment', 'center');
xlabel('Theta power at ripple peak (z-score)');
ylabel('Awake-SWR proportion');
title('b: theta power at the CA1 ripple peak');
xlim([-2.4 4]);
box off; set(gca,'TickDir','out');

% --- Subplot 4: Panel d - Average LFP across 16 sessions ---
% mean_lfp_z: dimensions (16, r, t, 7channels, timepoints, m)
%   r=1 CA1 ripples; t=1 high-theta awake, t=2 low-theta awake, t=3 SWS
% mean_lfp_zmatch: dimensions (16, r, t, 7channels, timepoints)
%   t=1 high-theta match, t=2 low-theta match
subplot(2, 2, 4);
m = 2; r = 1;
a1 = [];
for t = 1:3
    a = squeeze(nanmean(mean_lfp_z(:,r,t,:,:,m), 1));
    a1 = [a1, a];
end
for t = 1:2
    a = squeeze(nanmean(mean_lfp_zmatch(:,r,t,:,:), 1));
    a1 = [a1, a];
end
for k = 1:7
    hold on; plot(a1(k,:) + 8 - k, 'k');
end
yticks([1:7]);
yticklabels(HPC_layer_name(7:-1:1));
ylabel('Channel on probe');
xticks([0.5:4.5] * (2*halfwinN+1));
xline([1:4] * (2*halfwinN+1), 'k');
xlim([0 5*(2*halfwinN+1)]);
xticklabels(block_names);
xlabel('Time around ripple peak (s)');
title('d: average LFP across 16 sessions');
% add scale bar (1 z-score)
hold on;
plot([3 3], [0 1] + 1, 'k', 'LineWidth', 2);
text(10, 1.5, '1 z-score', 'FontSize', 10);
box off; set(gca,'TickDir','out');

set(findobj(gcf,'type','axes'),'FontSize', 12);
figure_title = 'ExtendedDataFig_9_combined_abd';
save_figure(figure_title,12);

%% Source Data: Extended Data Fig. 9a, 9b, 9d
% a: one row per session. b: one row per awake CA1 ripple (theta power, z).
% d: the 16 per-session curves.
zone_tags = lower(b_names);
beh_tags = behavior_labels('tags');
T17a = table((1:16)', 'VariableNames', {'session'});
for i = 1:4
    T17a.(['rate_hz_' zone_tags{i}]) = ripple_rate_b(:, i);
end
for b = 1:2
    for v = 1:6
        T17a.(['rate_hz_' zone_tags{b} '_' beh_tags{v}]) = ripple_rate_b2(:, b, v);
    end
end
source_data_write('ED9a', T17a);

indr = ripple1all(:,6) == 1;
source_data_write('ED9b', table(ripple1all(indr,29), ripple1all(indr,3), ripple1all(indr,16), ...
    'VariableNames', {'session', 'ripple_peak_time_s', 'theta_power_z'}));

lfp_d = nan(16*nBlk*nT, 7);
for s = 1:16
    for t = 1:nBlk
        if t <= 3
            x = squeeze(mean_lfp_z(s,r,t,:,:,m));
        else
            x = squeeze(mean_lfp_zmatch(s,r,t-3,:,:));
        end
        lfp_d(((s-1)*nBlk + (t-1))*nT + (1:nT), :) = x';
    end
end
T17d = [table(repelem((1:16)', nBlk*nT, 1), repmat(repelem(block_names(:), nT, 1), 16, 1), repmat(t_s, 16*nBlk, 1), ...
              'VariableNames', {'session', 'block', 'time_s'}), ...
        array2table(lfp_d, 'VariableNames', strcat(layer_tag, '_LFPz'))];
source_data_write('ED9d', T17d);