% generate_ExtendedDataFig_6.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 6: theta phase precession by behavior. For each dorsal
% hippocampal principal cell, spikes are grouped into spike trains by behavior
% (inbound run, outbound run, immobility theta and non-theta at reward and center),
% and theta phase is regressed on normalized time within the spike train
% (circular-linear regression, Kempter method; at least 30 spikes per condition).
% Slopes are in degrees per spike-train duration. Running and immobility are compared
% with signrank (slope < 0) and ranksum (R^2).
%
% Inputs (per session): Spike_Data_decode_trial_sleepbox, Field_Data_trial_sleepbox,
%   Analyze_Theta_Cycle_Broad, ThetaCycle_Decode_Info_dHPC2, Position_Data_Maze,
%   new_reward_center_in_out, SessionSummary_behavior_states_efficient, SessionSet16.
% Output: cache neuron_precession_analysis_review per session (rebuilt only if
%   missing), one figure, and Source Data for Extended Data Fig. 6a-c.
% Requires: FMAToolbox (CircularRegression; not included, see THIRD_PARTY_NOTICES.md),
%   Statistics and Curve Fitting toolboxes.
% -----------------------------------------------------------------------------

close all;clear all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
datadir=paths.processed_data_dir;
cd(datadir); load('SessionSummary_behavior_states_efficient.mat','Position_Video_Set');
neuron_colname={'1.Neuron ID','2.Depth on Probe','3. Quality Class','4.Unit Type'};
spike_colname={'1.Spike Time','2.Neuron ID'};
if ~exist(fullfile(SessionSet16{1},'neuron_precession_analysis_review.mat'),'file')  % recompute per-session caches only if missing
spiketrainall=[];neuronall=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('Spike_Data_decode_trial_sleepbox.mat','unit_decode','spike_trial','spikedata_columnname','cluster_columnname');
    load('Analyze_Theta_Cycle_Broad','reftheta','lfptime_trial');
    load('Field_Data_trial_sleepbox.mat', 'Field_Data');
    load('ThetaCycle_Decode_Info_dHPC2.mat','maze1d');
    load('Position_Data_Maze.mat');
    load('new_reward_center_in_out');

    velocity_dir=diff(Position_Data(:,1:3),1,1);
    velocity_dir=[velocity_dir;velocity_dir(end,:)];
    ind=velocity_dir(:,1)>0.5;
    velocity_dir(ind,2:3)=0;
    velocity_dir(:,2)=smooth(velocity_dir(:,2),'rloess');
    velocity_dir(:,3)=smooth(velocity_dir(:,3),'rloess');

    indgo=unit_decode(:,10)<3 & ismember(unit_decode(:,16),[1,2,5,6]);
    neuron=unit_decode(indgo,[1,5,10,16,17]);
    Field_Data=Field_Data(:,:,indgo);
    neuron(:,1)=[1:size(neuron,1)];
    ind=spike_trial(:,4)<3 & ismember(spike_trial(:,5),[1,2,5,6]);
    spike=spike_trial(ind,1:2);spike(:,3)=0;
    for i=1:size(neuron,1)
        ind=spike(:,2)==neuron(i,5);
        spike(ind,3)=neuron(i,1);
    end
    spike=spike(:,[1,3]);
    neuron=neuron(:,1:4); 
    position=Position_Data(:,2:3);
    [linear_field,~,fieldinfo,linear_field_change,position_1d]=linearize_8arm_placefield(Field_Data,maze1d,position);
    ruler=lfptime_trial(:,1);template=spike(:,1);[outputindex,error]=match(template,ruler,0);
    spike(:,[3:5])=[reftheta(outputindex,3:4),lfptime_trial(outputindex,3)]; % theta power | theta phase | velocity | arm id | arm dis | behavior zone |
    ruler=Position_Data(:,1);template=spike(:,1);[outputindex,error]=match(template,ruler,0);
    spike(:,6:12)=[position_1d(outputindex,:),pos_behave_marker(outputindex,3),velocity_dir(outputindex,2:3),position(outputindex,:)];
    % Match behavior types to spike times
    behavior_position=Position_Video_Set{in};
    ruler_behav=behavior_position(:,1);
    [outputindex_behav,~] = match(spike(:,1), ruler_behav, 0);
    spike_behav_type=behavior_position(outputindex_behav,4);
    spike(:,13)=0; % field-relative position
    for i=1:size(spike,1)
        sn=spike(i,2);
        sa=spike(i,6);
        sd=spike(i,7);
        sb=spike(i,8);
        sr=squeeze(linear_field(sn,sd,sa));
        pa=fieldinfo(sn,3);
        pd=fieldinfo(sn,4);
        pc=fieldinfo(sn,5:6)-spike(i,11:12);
        if pd<=15 % field center at the center platform
            d=dot(pc,spike(i,9:10));
            D=-(d>0)+(d<=0);
            spike(i,13)=D*(1-sr/fieldinfo(sn,1));
        elseif pd>15 % field center at one arm
            if sa==pa | spike(i,7)<=15 | sb==2% same arm as rat or rat at the center
                d=dot(pc,spike(i,9:10));
                D=-(d>0)+(d<=0);
                spike(i,13)=D*(1-sr/fieldinfo(sn,1));
            elseif sb==3 | sb==4
                D=-(sb==3)+(sb==4);
                spike(i,13)=D*(1-sr/fieldinfo(sn,1));
            elseif sb==1
                d=dot(-spike(i,11:12),spike(i,9:10));
                D=-(d>0)+(d<=0);
                spike(i,13)=D*(1-sr/fieldinfo(sn,1));
            else
                spike(i,13)=nan;
            end
        end
    end
    [spike_train_idx,spiketrainset,neuron_spiketrain]=detect_spike_train(spike, spike_behav_type);
    spike(:,14:16)=spike_train_idx; % spike train id | relative time in spike train | behavior code
    neuron=[neuron,neuron_spiketrain];
    neuron(:,end+1)=in;
    neuronall=[neuronall;neuron];
    cd(savedir);save('neuron_precession_analysis_review','spiketrainset','neuron','spike','-v7.3');
    for i=1:length(spiketrainset)
        a=spiketrainset{i};
        a(:,end+1)=i;
        a(:,end+1)=neuron(i,4);
        a(:,end+1)=in;
        spiketrainall=[spiketrainall;a];
    end
    in
end
% 1. spike start index | 2. spike end index | 3. spike # | 4. time length (s) | 5. theta
% ratio | 6. mean theta power | 7. immobility ratio | 8. median velocity | 9-13. behavior
% prob. dist.
% neuron + 4: 1.neuron id | 2. spike N | 3. in spike N | 4. out | 5. immobility
% theta reward | 6. immobility non theta reward | 7. not immobility reward
% | 8. immobility theta center | 9. immobility non theta center | 10. not
% immobility center
mean( spiketrainall(:,9:13)>0 & spiketrainall(:,9:13)<1, 1)
end
min_spike_N=30;neuronall=[];precessionall=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('neuron_precession_analysis_review','spiketrainset','neuron','spike');
    precession=nan*ones(size(neuron,1),8,6);
    for i=1:size(neuron,1)
        if neuron(i,7)>=min_spike_N
            ind=spike(:,2)==neuron(i,1) & spike(:,16)==3;
            [beta,r2,p] = CircularRegression(spike(ind,15),spike(ind,4)*pi/180);
            precession(i,1,:)=[sum(ind),beta*180/pi,r2,p,abs(beta(1)*180/pi)];
            %[sliding_min,sliding_set]=sliding_correlation_shuffle(spike(ind,4),spike(ind,15));
            %precession(i,1,:)=[sum(ind),sliding_min];
        end
        if neuron(i,8)>=min_spike_N
            ind=spike(:,2)==neuron(i,1) & spike(:,16)==4;
            [beta,r2,p] = CircularRegression(spike(ind,15),spike(ind,4)*pi/180);
            precession(i,2,:)=[sum(ind),beta*180/pi,r2,p,abs(beta(1)*180/pi)];
            %[sliding_min,sliding_set]=sliding_correlation_shuffle(spike(ind,4),spike(ind,15));
            %precession(i,2,:)=[sum(ind),sliding_min];
        end
        for k=1:3
            if neuron(i,8+k)>=min_spike_N
                ind=spike(:,2)==neuron(i,1) & spike(:,16)==1+(k-1)*0.1;
                [beta,r2,p] = CircularRegression(spike(ind,15),spike(ind,4)*pi/180);
                precession(i,2+k,:)=[sum(ind),beta*180/pi,r2,p,abs(beta(1)*180/pi)];
                %[sliding_min,sliding_set]=sliding_correlation_shuffle(spike(ind,4),spike(ind,15));
                %precession(i,2+k,:)=[sum(ind),sliding_min];
            end
            if neuron(i,11+k)>=min_spike_N
                ind=spike(:,2)==neuron(i,1) & spike(:,16)==2+(k-1)*0.1;
                [beta,r2,p] = CircularRegression(spike(ind,15),spike(ind,4)*pi/180);
                precession(i,5+k,:)=[sum(ind),beta*180/pi,r2,p,abs(beta(1)*180/pi)];
                %[sliding_min,sliding_set]=sliding_correlation_shuffle(spike(ind,4),spike(ind,15));
                %precession(i,5+k,:)=[sum(ind),sliding_min];
            end
        end
    end
    neuron(:,end+1)=in;
    neuronall=[neuronall;neuron];
    precessionall=cat(1,precessionall,precession);
    in
end
precessionall(:,:,3)=precessionall(:,:,3)+(precessionall(:,:,3)<0)*360;
% precession: 1. spike N | 2. slope | 3. intercept | 4. r2 | 5. P value | 6. precession range (|slope|)
behave_code={'In','Out','immobility theta reward','immobility non theta reward','not immobility reward','immobility theta center','immobility non theta center','not immobility center'};
% The four conditions plotted (kset below).
behave_code_pub={'At reward','At center','Inbound','Outbound'};
P_cut=0.05;
kset=[3,6,1,2];
figure;
subplot(1,3,1);
yyaxis left
a=sum(precessionall(:,:,1)>=min_spike_N,1);
plot(1:length(kset),a(kset),'o-');ylabel('Cell N');ylim([0 180]);
yyaxis right
ratio=[];
for kk=1:length(kset)
    k=kset(kk);
    ind=squeeze(precessionall(:,k,1))>=min_spike_N ;
    ratio(kk,:)=mean(precessionall(ind,k,5)<=P_cut & precessionall(ind,k,2)<0,1);
end
plot(1:length(kset),ratio(:,1),'o-');xlim([0.5 4.5]);
xticks(1:length(kset));xticklabels(behave_code_pub);ylabel('Significant precession ratio');
 
subplot(1,3,2);
slope_data=cell(length(kset),1);
sr_lines=cell(length(kset),1);
for kk=1:length(kset)
    k=kset(kk);
    ind=squeeze(precessionall(:,k,1))>=min_spike_N;
    data=precessionall(ind,k,2);
    slope_data{kk}=data;
    hold on;swarmchart(2*kk*ones(sum(ind),1),data,'.');
    [p_sr,~,sr_stats]=signrank(data,0,'tail','left');
    if isfield(sr_stats,'zval')
        stat_str=sprintf('z=%.2f',sr_stats.zval);
    else
        stat_str=sprintf('W=%g',sr_stats.signedrank);
    end
    sr_lines{kk}=sprintf('%s: %s, P=%.3g, N=%d',behave_code{k},stat_str,p_sr,length(data));
end
yline(0,'r');ylabel('Precession slope');
xticks(2*[1:length(kset)]);xticklabels(behave_code_pub);
title(strjoin(sr_lines,newline));

subplot(1,3,3);
r2_data=cell(length(kset),1);
for kk=1:length(kset)
    k=kset(kk);
    ind=squeeze(precessionall(:,k,1))>=min_spike_N;
    data=precessionall(ind,k,4);
    r2_data{kk}=data;
    hold on;swarmchart(2*kk*ones(sum(ind),1),data,'.');
end
ylabel('R^2');
xticks(2*[1:length(kset)]);xticklabels(behave_code_pub);
% kset=[3,6,1,2]: 1=ImmThetaReward, 2=ImmThetaCenter, 3=Inbound, 4=Outbound
rs_pairs={3,1,'In','ImmRew'; 3,2,'In','ImmCen'; 4,1,'Out','ImmRew'; 4,2,'Out','ImmCen'};
rs_lines=cell(size(rs_pairs,1),1);
for ii=1:size(rs_pairs,1)
    a=r2_data{rs_pairs{ii,1}}; b=r2_data{rs_pairs{ii,2}};
    [p_rs,~,rs_stats]=ranksum(a,b,'tail','right');
    if isfield(rs_stats,'zval')
        stat_str=sprintf('z=%.2f',rs_stats.zval);
    else
        stat_str=sprintf('W=%g',rs_stats.ranksum);
    end
    rs_lines{ii}=sprintf('%s vs %s: %s, P=%.3g',rs_pairs{ii,3},rs_pairs{ii,4},stat_str,p_rs);
end
title(strjoin(rs_lines,newline));
set(findall(gcf, 'Type', 'Line'),'LineWidth',2,'MarkerSize', 10);set(gcf,'color','w');set(findobj(gcf,'type','axes'),'FontSize',15);
figure_title='ExtendedDataFig_6_precession_running_vs_immobility';
save_figure(figure_title);

%% ---- Source Data ED6a, ED6bc ----
% One row per cell, the four conditions in kset order; NaN where a condition has
% too few spikes.
if ~isequal(kset, [3 6 1 2])
    error('generate_ExtendedDataFig_6:kset', 'Source Data expects kset = [3 6 1 2]; got [%s].', num2str(kset));
end
cond_tags={'reward_immobility_theta','center_immobility_theta','arm_running_inbound','arm_running_outbound'};
T13a=table(neuronall(:,end), neuronall(:,1), 'VariableNames', {'session','neuron_id'});
T13b=T13a;
for kk=1:length(kset)
    k=kset(kk);
    T13a.([cond_tags{kk} '_n_spikes'])=precessionall(:,k,1);
    T13a.([cond_tags{kk} '_slope_deg_per_train'])=precessionall(:,k,2);
    T13a.([cond_tags{kk} '_p_value'])=precessionall(:,k,5);
    T13b.([cond_tags{kk} '_slope_deg_per_train'])=precessionall(:,k,2);
    T13b.([cond_tags{kk} '_r2'])=precessionall(:,k,4);
end
source_data_write('ED6a', T13a);
source_data_write('ED6bc', T13b);

function [spike_train_idx,spiketrainset,neuron]=detect_spike_train(spike, spike_behav_type)
% 1. spike start index | 2. spike end index | 3. spike # | 4. time length (s) | 5. theta
% ratio | 6. mean theta power | 7. immobility ratio | 8. median velocity | 9-13. behavior
% prob. dist.
% neuron: 1.neuron id | 2. spike N | 3. in spike N | 4. out | 5. immobility
% theta reward | 6. immobility non theta reward | 7. not immobility reward
% | 8. immobility theta center | 9. immobility non theta center | 10. not
% immobility center
max_inter_spike_interval=0.5;min_spike_N=5;dur=[0.3, 10];behavior_dominance_ratio_cut=0.8;
neuron=unique(spike(:,2));neuron=neuron(:);
neuronN=length(neuron);
spike_train_idx=zeros(size(spike,1),3);
spiketrainset=[];
for i=1:neuronN
    indspi=spike(:,2)==neuron(i,1);neuron(i,2)=sum(indspi);
    spi=spike(spike(:,2)==neuron(i,1),1);
    spidiff=diff(spi);
    cut=find(spidiff>max_inter_spike_interval);
    spiketrain=[1;cut(:)+1];
    spiketrain(:,2)=[cut(:);length(spi)];
    spiketrain(:,3)=spiketrain(:,2)-spiketrain(:,1)+1;
    spiketrain(:,4)=spi(spiketrain(:,2))-spi(spiketrain(:,1));
    ind=spiketrain(:,3)>=min_spike_N & spiketrain(:,4)>=dur(1) & spiketrain(:,4)<=dur(2);
    spiketrain=spiketrain(ind,:);
    spi(:,2:4)=0;
    for j=1:size(spiketrain,1)
        idx=spiketrain(j,1):spiketrain(j,2);
        spi(idx,2)=j;
        spi(idx,3)=(spi(idx,1)-min(spi(idx,1)))/spiketrain(j,4);
    end
    if size(spike,2)>=8
        spi_p=spike(spike(:,2)==neuron(i,1),3);
        spi_behav=spike_behav_type(spike(:,2)==neuron(i,1));
        spi_b=spike(spike(:,2)==neuron(i,1),8);
        spiketrain_pvb=zeros(size(spiketrain,1),9);
        for j=1:size(spiketrain,1)
            idx=spiketrain(j,1):spiketrain(j,2);
            spiketrain_pvb(j,:)=[mean(spi_p(idx)>=0),mean(spi_p(idx)),mean(spi_behav(idx)==1),mean(spi_behav(idx)==6),histcounts(spi_b(idx),-0.5:1:4.5)/length(idx)];
        end
        spiketrain=[spiketrain,spiketrain_pvb];
        for k=3:4
            idx_b=find(spiketrain_pvb(:,5+k)>=0.9 & spiketrain_pvb(:,4)>=behavior_dominance_ratio_cut); % running in/out bound (behav_type==6)
            lia=ismember(spi(:,2),idx_b);
            spi(lia,4)=k;
            neuron(i,k)=sum(lia);
        end
        k=1;idx_b=find(spiketrain_pvb(:,5+k)>=0.9 & spiketrain_pvb(:,1)>=0.5 & spiketrain_pvb(:,3)>=behavior_dominance_ratio_cut); % immobility theta at reward
        lia=ismember(spi(:,2),idx_b);spi(lia,4)=k;neuron(i,5)=sum(lia);
        idx_b=find(spiketrain_pvb(:,5+k)>=0.9 & spiketrain_pvb(:,1)<0.5 & spiketrain_pvb(:,3)>=behavior_dominance_ratio_cut); % immobility non theta at reward
        lia=ismember(spi(:,2),idx_b);spi(lia,4)=1.1;neuron(i,6)=sum(lia);
        idx_b=find(spiketrain_pvb(:,5+k)>=0.9 & spiketrain_pvb(:,3)<behavior_dominance_ratio_cut); % not immobility at reward
        lia=ismember(spi(:,2),idx_b);spi(lia,4)=1.2; neuron(i,7)=sum(lia);
        k=2;idx_b=find(spiketrain_pvb(:,5+k)>=0.9 & spiketrain_pvb(:,1)>=0.5 & spiketrain_pvb(:,3)>=behavior_dominance_ratio_cut); % immobility theta at center
        lia=ismember(spi(:,2),idx_b);spi(lia,4)=k;neuron(i,8)=sum(lia);
        idx_b=find(spiketrain_pvb(:,5+k)>=0.9 & spiketrain_pvb(:,1)<0.5 & spiketrain_pvb(:,3)>=behavior_dominance_ratio_cut); % immobility non theta at center
        lia=ismember(spi(:,2),idx_b);spi(lia,4)=2.1;neuron(i,9)=sum(lia);
        idx_b=find(spiketrain_pvb(:,5+k)>=0.9 & spiketrain_pvb(:,3)<behavior_dominance_ratio_cut); % not immobility at center
        lia=ismember(spi(:,2),idx_b);spi(lia,4)=2.2;neuron(i,10)=sum(lia);
    end
    spike_train_idx(indspi,:)=spi(:,2:4);
    spiketrainset{i}=spiketrain;
end
end
