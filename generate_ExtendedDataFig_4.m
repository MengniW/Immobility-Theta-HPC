% generate_ExtendedDataFig_4.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 4: velocity (a), theta/delta power ratio (b; signed-rank test,
% error vs correct, per zone) and behavior-state proportions (c) along the maze
% trajectory (center, outbound, reward, inbound), by visit type (forced correct,
% free correct, error).
%
% Inputs (per session): pksets_interrun_new (from generate_ExtendedDataFig_3),
%   theta_delta_LFP_HPC (from figure_1_spectrum_HPC_layer_trial_sleep),
%   new_reward_center_in_out, Position_Data_Maze,
%   SessionSummary_behavior_states_efficient, SessionSet16.
% Output: caches theta_velocity_inoutbound_inter_reward_new (a, b) and
%   SupFigure2_behave_pct_inoutbound_inter_reward (c), each rebuilt only if missing;
%   figures and Source Data for a-c.
% Requires: Signal Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
clear all; close all;
paths = setup_paths();
datadir2 = paths.processed_data_dir;
%----------------------------------------------------------------------------------
if ~exist(fullfile(paths.session_index_dir,'theta_velocity_inoutbound_inter_reward_new.mat'),'file')  % recompute only if the cached dataset is missing
% below to quantify velocity & theta power during behaviors
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
load('pksets_interrun_new');
velocity_cutoff=0;binum=10;posbin=round(40/binum);region_num=11;
theta_outset=[];theta_inset=[];theta_interset=[];theta_rewardset=[];
vel_outall=[];vel_inall=[];vel_rewardall=[];vel_interall=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('theta_delta_LFP_HPC.mat', 'lfptime','thetapower','deltapower');
    load('new_reward_center_in_out','pos_behave_marker');pos_behave_marker=pos_behave_marker(:,3:4);
    %load('InOutBound_Behavior_Analysis.mat', 'pos_behave_marker');
    load('Position_Data_Maze.mat'); 
    ind=interrunall(:,21)==in;inter_run=interrunall(ind,:);
    ind=pksetsall(:,42)==in;pksets=pksetsall(ind,:);
    [velocity,vel_angle,locdis,loc_angle,locdis_change,~,vel_angle_accelerate]=calculate_location_movement(Position_Data);
    thetadelta=thetapower./deltapower;
    thetapower=zscore(thetapower,0,1);
    ind=lfptime(:,2)>0;lfptime_trial=lfptime(ind,:);thetapower=thetapower(ind,:);thetadelta=thetadelta(ind,:);
    %for i=1:11
        %thetadelta(:,i) = smooth(lfptime_trial(:,1),thetadelta(:,i),0.01,'rloess');
    %end
    theta_out=zeros(size(pksets,1),binum,region_num,2,2);
    theta_in=zeros(size(pksets,1),binum,region_num,2,2);
    theta_reward=zeros(size(pksets,1),binum,region_num,2);
    theta_inter=zeros(size(inter_run,1),binum,region_num,2);
    vel_out=zeros(size(pksets,1),binum,2);
    vel_in=zeros(size(pksets,1),binum,2);
    vel_reward=zeros(size(pksets,1),binum);
    vel_inter=zeros(size(inter_run,1),binum);
    for i=1:size(pksets,1)
    % outbound
    ind= pos_behave_marker(:,1)==4 & pos_behave_marker(:,2)==i & velocity>=velocity_cutoff &...
        locdis_change>0;
    if sum(ind)>0
        p1=pksets(i,17);
        p2=pksets(i,18);
        a=ceil((locdis-p1)/(p2-p1)*binum);
        a1=ceil((locdis-30)/posbin);
        for j=1:binum
            ind0=ind & a==j;
            lia=ismember(lfptime_trial(:,4),find(ind0==1));
            theta_out(i,j,:,1,1)=nanmean(thetapower(lia,:),1);
            theta_out(i,j,:,1,2)=nanmean(thetadelta(lia,:),1);
            vel_out(i,j,1)=nanmean(velocity(ind0));
            
            ind0=ind & a1==j;
            lia=ismember(lfptime_trial(:,4),find(ind0==1));
            theta_out(i,j,:,2,1)=nanmean(thetapower(lia,:),1);
            theta_out(i,j,:,2,2)=nanmean(thetadelta(lia,:),1);
            vel_out(i,j,2)=nanmean(velocity(ind0));
        end
    end

    % inbound
    ind= pos_behave_marker(:,1)==3 & pos_behave_marker(:,2)==i & ...
        velocity>=velocity_cutoff & locdis_change<0;
    if sum(ind)>0
        p1=pksets(i,19);
        p2=pksets(i,20);
        a=ceil((locdis-p1)/(p2-p1)*binum);
        a1=ceil((locdis-30)/posbin);
        for j=1:binum
            ind0=ind & a==j;
            lia=ismember(lfptime_trial(:,4),find(ind0==1));
            theta_in(i,j,:,1,1)=nanmean(thetapower(lia,:),1);
            theta_in(i,j,:,1,2)=nanmean(thetadelta(lia,:),1);
            vel_in(i,j,1)=nanmean(velocity(ind0));

            ind0=ind & a1==j;
            lia=ismember(lfptime_trial(:,4),find(ind0==1));
            theta_in(i,j,:,2,1)=nanmean(thetapower(lia,:),1);
            theta_in(i,j,:,2,2)=nanmean(thetadelta(lia,:),1);
            vel_in(i,j,2)=nanmean(velocity(ind0));
        end
    end

    % reward
    ind= pos_behave_marker(:,1)==1 & pos_behave_marker(:,2)==i ;
    if sum(ind)>0
        posid=find(ind==1);
        posid=posid(:);
        posid(:,2)=ceil([1:size(posid,1)]*binum/size(posid,1));
        for j=1:binum
            ind0=posid(:,2)==j;
            lia=ismember(lfptime_trial(:,4),posid(ind0,1));
            theta_reward(i,j,:,1)=nanmean(thetapower(lia,:),1);
            theta_reward(i,j,:,2)=nanmean(thetadelta(lia,:),1);
            vel_reward(i,j)=nanmean(velocity(posid(ind0,1)));
        end
    end
    end

    for i=1:size(inter_run,1)
        % inter run
    ind= abs(pos_behave_marker(:,1))==2 & pos_behave_marker(:,2)==i ;
    if sum(ind)>0
        posid=find(ind==1);
        posid=posid(:);
        posid(:,2)=ceil([1:size(posid,1)]*binum/size(posid,1));
        for j=1:binum
            ind0=posid(:,2)==j;
            lia=ismember(lfptime_trial(:,4),posid(ind0,1));
            theta_inter(i,j,:,1)=nanmean(thetapower(lia,:),1);
            theta_inter(i,j,:,2)=nanmean(thetadelta(lia,:),1);
            vel_inter(i,j)=nanmean(velocity(posid(ind0,1)));
        end    
    end
    end
    theta_outset{in}=theta_out;
    theta_inset{in}=theta_in;
    theta_rewardset{in}=theta_reward;
    theta_interset{in}=theta_inter;
    vel_outall=cat(1,vel_outall,vel_out);
    vel_inall=cat(1,vel_inall,vel_in);
    vel_rewardall=[vel_rewardall;vel_reward];
    vel_interall=[vel_interall;vel_inter];
    disp(['Session Completed: ',num2str(in)]);
end

theta_out_mean=[];theta_in_mean=[];theta_reward_mean=[];theta_inter_mean=[];
vel_out_mean=[];vel_in_mean=[];vel_reward_mean=[];vel_inter_mean=[];
runduration_cutoff=4;
for in=1:16
    ind=interrunall(:,21)==in;
    inter_run=interrunall(ind,:);
    vel_inter=vel_interall(ind,:);
    ind=pksetsall(:,42)==in;
    pksets=pksetsall(ind,:);
    vel_out=vel_outall(ind,:,:);
    vel_in=vel_inall(ind,:,:);
    vel_reward=vel_rewardall(ind,:);
    theta_out=theta_outset{in};
    theta_in=theta_inset{in};
    theta_reward=theta_rewardset{in};
    theta_inter=theta_interset{in};
    pksets(:,7)=round(pksets(:,7));
    inter_run(:,4)=round(inter_run(:,4));
    for i=1:3
    if i==1 % correct forced visit
        indout= pksets(:,7)>0 & pksets(:,7)<=4 & pksets(:,43)==1;%& pksets(:,14)<=runduration_cutoff & pksets(:,17)<=30 & pksets(:,18)>=60 
        indin= pksets(:,7)>0 & pksets(:,7)<=4 & pksets(:,43)==1;%& pksets(:,15)<=runduration_cutoff & pksets(:,19)<=30 & pksets(:,20)>=60 
        indreward= pksets(:,7)>0 & pksets(:,7)<=4 & pksets(:,43)==1;%& pksets(:,11)>=60 & pksets(:,13)>=60 
        indinter= inter_run(:,4)>0 & inter_run(:,4)<4 & inter_run(:,11)<=60 & inter_run(:,22)==1;
    elseif i==2 % correct free visit
        indout= pksets(:,7)>4 & pksets(:,7)<=8 & pksets(:,43)==1;%& pksets(:,14)<=runduration_cutoff & pksets(:,17)<=30 & pksets(:,18)>=60 
        indin= pksets(:,7)>4 & pksets(:,7)<=8 & pksets(:,43)==1;%& pksets(:,15)<=runduration_cutoff & pksets(:,19)<=30 & pksets(:,20)>=60 
        indreward= pksets(:,7)>4 & pksets(:,7)<=8 & pksets(:,43)==1;%& pksets(:,11)>=60 & pksets(:,13)>=60 
        indinter= inter_run(:,4)>=4 & inter_run(:,4)<8 & inter_run(:,22)==1;%& inter_run(:,11)<=40 
    elseif i==3 % error visit
        indout= pksets(:,7)<-3 & pksets(:,43)==1;%& pksets(:,14)<=runduration_cutoff & pksets(:,17)<=30 & pksets(:,18)>=60 
        indin= pksets(:,7)<-3 & pksets(:,43)==1;%& pksets(:,15)<=runduration_cutoff & pksets(:,19)<=30 & pksets(:,20)>=60 
        indreward= pksets(:,7)<-3 & pksets(:,43)==1;%& pksets(:,11)>=60 & pksets(:,13)>=60 
        indinter= inter_run(:,4)<-3 & inter_run(:,22)==1;%& inter_run(:,11)<=40 
    end
    theta_out_mean(i,:,:,:,:,in)=squeeze(nanmean(theta_out(indout,:,:,:,:),1));
    theta_in_mean(i,:,:,:,:,in)=squeeze(nanmean(theta_in(indin,:,:,:,:),1));
    theta_reward_mean(i,:,:,:,in)=squeeze(nanmean(theta_reward(indreward,:,:,:),1));
    theta_inter_mean(i,:,:,:,in)=squeeze(nanmean(theta_inter(indinter,:,:,:),1));

    vel_out_mean(i,:,:,in)=squeeze(nanmean(vel_out(indout,:,:),1));
    vel_in_mean(i,:,:,in)=squeeze(nanmean(vel_in(indin,:,:),1));
    vel_reward_mean(i,:,in)=squeeze(nanmean(vel_reward(indreward,:),1));
    vel_inter_mean(i,:,in)=squeeze(nanmean(vel_inter(indinter,:),1));
    end
end
cd(homedir);save('theta_velocity_inoutbound_inter_reward_new',"theta_interset",'theta_rewardset','theta_inset',...
    'theta_outset','theta_inter_mean',"theta_reward_mean","theta_in_mean","theta_out_mean","vel_interall",...
    'vel_rewardall','vel_inall','vel_outall','vel_inter_mean',"vel_reward_mean","vel_in_mean","vel_out_mean",'-v7.3');
end

if ~exist(fullfile(paths.processed_data_dir,'SupFigure2_behave_pct_inoutbound_inter_reward.mat'),'file')  % recompute only if the cached dataset is missing
%% Compute behavior type percentage at each position/time bin
    homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
    load('pksets_interrun_new');
load(fullfile(datadir2,'SessionSummary_behavior_states_efficient.mat'),'Position_Video_Set');
binum=10;posbin=round(40/binum);
behave_pct_outall=[];behave_pct_inall=[];behave_pct_rewardall=[];behave_pct_interall=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('new_reward_center_in_out','pos_behave_marker');pos_behave_marker=pos_behave_marker(:,3:4);
    load('Position_Data_Maze.mat');
    [velocity,vel_angle,locdis,loc_angle,locdis_change]=calculate_location_movement(Position_Data);
    % Get behavior type for each position sample
    behavior_position=Position_Video_Set{in};
    ruler=behavior_position(:,1);template=Position_Data(:,1);
    [outputindex,~]=match(template,ruler,0);
    positiondata_behavior=behavior_position(outputindex,4);
    ind_sess=pksetsall(:,42)==in;pksets=pksetsall(ind_sess,:);
    ind_inter=interrunall(:,21)==in;inter_run=interrunall(ind_inter,:);

    behave_pct_out=zeros(size(pksets,1),binum,6);
    behave_pct_in=zeros(size(pksets,1),binum,6);
    behave_pct_reward=zeros(size(pksets,1),binum,6);
    behave_pct_inter=zeros(size(inter_run,1),binum,6);

    for i=1:size(pksets,1)
        % outbound
        ind=pos_behave_marker(:,1)==4 & pos_behave_marker(:,2)==i;
        if sum(ind)>0
            a1=ceil((locdis-30)/posbin);
            for j=1:binum
                ind0=ind & a1==j;
                ntotal=sum(ind0);
                if ntotal>0
                    for v=1:6
                        behave_pct_out(i,j,v)=sum(ind0 & positiondata_behavior==v)/ntotal;
                    end
                end
            end
        end

        % inbound
        ind=pos_behave_marker(:,1)==3 & pos_behave_marker(:,2)==i;
        if sum(ind)>0
            a1=ceil((locdis-30)/posbin);
            for j=1:binum
                ind0=ind & a1==j;
                ntotal=sum(ind0);
                if ntotal>0
                    for v=1:6
                        behave_pct_in(i,j,v)=sum(ind0 & positiondata_behavior==v)/ntotal;
                    end
                end
            end
        end

        % reward
        ind=pos_behave_marker(:,1)==1 & pos_behave_marker(:,2)==i;
        if sum(ind)>0
            posid=find(ind==1);posid=posid(:);
            posid(:,2)=ceil([1:size(posid,1)]*binum/size(posid,1));
            for j=1:binum
                ind0=posid(posid(:,2)==j,1);
                ntotal=length(ind0);
                if ntotal>0
                    for v=1:6
                        behave_pct_reward(i,j,v)=sum(positiondata_behavior(ind0)==v)/ntotal;
                    end
                end
            end
        end
    end

    for i=1:size(inter_run,1)
        % center/inter-run
        ind=abs(pos_behave_marker(:,1))==2 & pos_behave_marker(:,2)==i;
        if sum(ind)>0
            posid=find(ind==1);posid=posid(:);
            posid(:,2)=ceil([1:size(posid,1)]*binum/size(posid,1));
            for j=1:binum
                ind0=posid(posid(:,2)==j,1);
                ntotal=length(ind0);
                if ntotal>0
                    for v=1:6
                        behave_pct_inter(i,j,v)=sum(positiondata_behavior(ind0)==v)/ntotal;
                    end
                end
            end
        end
    end

    behave_pct_outall=cat(1,behave_pct_outall,behave_pct_out);
    behave_pct_inall=cat(1,behave_pct_inall,behave_pct_in);
    behave_pct_rewardall=[behave_pct_rewardall;behave_pct_reward];
    behave_pct_interall=[behave_pct_interall;behave_pct_inter];
    disp(['Behavior Pct Session Completed: ',num2str(in)]);
end

% Compute session-level means by visit type
behave_pct_out_mean=[];behave_pct_in_mean=[];behave_pct_reward_mean=[];behave_pct_inter_mean=[];
for in=1:16
    ind=interrunall(:,21)==in;inter_run=interrunall(ind,:);
    behave_inter=behave_pct_interall(ind,:,:);
    ind=pksetsall(:,42)==in;pksets=pksetsall(ind,:);
    behave_out=behave_pct_outall(ind,:,:);
    behave_in=behave_pct_inall(ind,:,:);
    behave_reward=behave_pct_rewardall(ind,:,:);
    pksets(:,7)=round(pksets(:,7));
    inter_run(:,4)=round(inter_run(:,4));
    for i=1:3
    if i==1 % correct forced visit
        indout=pksets(:,7)>0 & pksets(:,7)<=4 & pksets(:,43)==1;
        indin=pksets(:,7)>0 & pksets(:,7)<=4 & pksets(:,43)==1;
        indreward=pksets(:,7)>0 & pksets(:,7)<=4 & pksets(:,43)==1;
        indinter=inter_run(:,4)>0 & inter_run(:,4)<4 & inter_run(:,11)<=60 & inter_run(:,22)==1;
    elseif i==2 % correct free visit
        indout=pksets(:,7)>4 & pksets(:,7)<=8 & pksets(:,43)==1;
        indin=pksets(:,7)>4 & pksets(:,7)<=8 & pksets(:,43)==1;
        indreward=pksets(:,7)>4 & pksets(:,7)<=8 & pksets(:,43)==1;
        indinter=inter_run(:,4)>=4 & inter_run(:,4)<8 & inter_run(:,22)==1;
    elseif i==3 % error visit
        indout=pksets(:,7)<-3 & pksets(:,43)==1;
        indin=pksets(:,7)<-3 & pksets(:,43)==1;
        indreward=pksets(:,7)<-3 & pksets(:,43)==1;
        indinter=inter_run(:,4)<-3 & inter_run(:,22)==1;
    end
    behave_pct_out_mean(i,:,:,in)=squeeze(nanmean(behave_out(indout,:,:),1));
    behave_pct_in_mean(i,:,:,in)=squeeze(nanmean(behave_in(indin,:,:),1));
    behave_pct_reward_mean(i,:,:,in)=squeeze(nanmean(behave_reward(indreward,:,:),1));
    behave_pct_inter_mean(i,:,:,in)=squeeze(nanmean(behave_inter(indinter,:,:),1));
    end
end
cd(datadir2);save('SupFigure2_behave_pct_inoutbound_inter_reward','behave_pct_outall','behave_pct_inall',...
    'behave_pct_rewardall','behave_pct_interall','behave_pct_out_mean','behave_pct_in_mean',...
    'behave_pct_reward_mean','behave_pct_inter_mean','-v7.3');
end

homedir=paths.session_index_dir;cd(homedir);
load('SessionSet16');
load('theta_velocity_inoutbound_inter_reward_new');
HPC_layer_name=hpc_layer_labels('probe11');
powertypename={'Theta Power (z)','Theta / Delta Power Ratio'};
plotcolors=[0 0.4470 0.7410];
plotcolors(2,:)=[0.8500 0.3250 0.0980];
plotcolors(3,:)=0;
powerid=2;ns=[];
n_layer_pub=7;   % plot the 7 dorsal layers (of 11 sites)
for postype=2
figure;
for i=1:2
    subplot(2,4,n_layer_pub-1+i);
    plot(0,0,'-','Color',plotcolors(1,:));hold on;
    plot(0,0,'-','Color',plotcolors(2,:));hold on;plot(0,0,'k-');
end
for h=1:n_layer_pub
    subplot(2,4,h);
    for i=1:3
        a1=squeeze(theta_out_mean(i,:,h,postype,powerid,:));
        a2=squeeze(theta_in_mean(i,:,h,postype,powerid,:));
        a3=squeeze(theta_reward_mean(i,:,h,powerid,:));
        a4=squeeze(theta_inter_mean(i,:,h,powerid,:));
        %% 
        hold on;shaded_errbar([0.1:0.1:1]+1,a1,plotcolors(i,:));
        hold on;shaded_errbar(-[0.1:0.1:1]+4,a2,plotcolors(i,:));
        hold on;shaded_errbar([0.1:0.1:1],a4,plotcolors(i,:));
        hold on;shaded_errbar(2+[0.1:0.1:1],a3,plotcolors(i,:));
    end
    b1=squeeze(nanmean(theta_out_mean(3,:,h,postype,powerid,:),2));
    b2=squeeze(nanmean(nanmean(theta_out_mean(1:2,:,h,postype,powerid,:),2),1));
    p1=signrank(b1-b2);

    b1=squeeze(nanmean(theta_in_mean(3,:,h,postype,powerid,:),2));
    b2=squeeze(nanmean(nanmean(theta_in_mean(1:2,:,h,postype,powerid,:),2),1));
    p2=signrank(b1-b2);

    b1=squeeze(nanmean(theta_reward_mean(3,:,h,powerid,:),2));
    b2=squeeze(nanmean(nanmean(theta_reward_mean(1:2,:,h,powerid,:),2),1));
    p3=signrank(b1-b2);

    b1=squeeze(nanmean(theta_inter_mean(3,:,h,powerid,:),2));
    b2=squeeze(nanmean(nanmean(theta_inter_mean(1:2,:,h,powerid,:),2),1));
    p4=signrank(b1-b2);
    xticks([0.5:1:3.5]);xticklabels({'Center','Outbound','Reward','Inbound'});
    xlabel('Position or Time Index : Choice Point | Out | Reward | In');ylim([0 21]);
    ylabel(powertypename{powerid});title([HPC_layer_name{h} '; P = ',num2str([p4,p1,p3,p2],2)]);
end
legend('Forced Visit','Free Visit','Error Visit');
% below plot velocity profile
subplot(2,4,n_layer_pub+1);
for i=1:3
    a1=squeeze(vel_out_mean(i,:,postype,:));
    a2=squeeze(vel_in_mean(i,:,postype,:));
    a3=squeeze(vel_reward_mean(i,:,:));
    a4=squeeze(vel_inter_mean(i,:,:));
    hold on;shaded_errbar([0.1:0.1:1]+1,a1,plotcolors(i,:));
    hold on;shaded_errbar(-[0.1:0.1:1]+4,a2,plotcolors(i,:));
    hold on;shaded_errbar([0.1:0.1:1],a4,plotcolors(i,:));
    hold on;shaded_errbar(2+[0.1:0.1:1],a3,plotcolors(i,:));
end
b1=squeeze(nanmean(vel_out_mean(3,:,postype,:),2));
b2=squeeze(nanmean(nanmean(vel_out_mean(1:2,:,postype,:),2),1));
p1=signrank(b1-b2);

b1=squeeze(nanmean(vel_in_mean(3,:,postype,:),2));
b2=squeeze(nanmean(nanmean(vel_in_mean(1:2,:,postype,:),2),1));
p2=signrank(b1-b2);

b1=squeeze(nanmean(vel_reward_mean(3,:,:),2));
b2=squeeze(nanmean(nanmean(vel_reward_mean(1:2,:,:),2),1));
p3=signrank(b1-b2);

b1=squeeze(nanmean(vel_inter_mean(3,:,:),2));
b2=squeeze(nanmean(nanmean(vel_inter_mean(1:2,:,:),2),1));
p4=signrank(b1-b2);
xticks([0.5:1:3.5]);xticklabels({'Center','Outbound','Reward','Inbound'});
xlabel('Position or Time Index : Choice Point | Out | Reward | In');
ylabel('Velocity (cm/s)');title(['Velocity : P = ',num2str([p4,p1,p3,p2],2)]);
legend('Forced Visit','Free Visit','Error Visit');
figure_title=['ExtendedDataFig_4_ab_Theta_Velocity_InOutInterReward_',num2str(postype)];save_figure(figure_title,12);
end

%% Figure: Behavior Type Time Percentage by Visit Type (6 subplots, binned)
% Load precomputed binned behavior percentages
cd(datadir2);load('SupFigure2_behave_pct_inoutbound_inter_reward');
% behave_pct_*_mean dimensions: (3 visit_types, binum, 6 behaviors, 16 sessions)
behavior_type_name = behavior_labels();
figure;
for v=1:6
    subplot(2,3,v);
    % dummy plots for correct legend handles
    plot(0,0,'-','Color',plotcolors(1,:));hold on;
    plot(0,0,'-','Color',plotcolors(2,:));hold on;
    plot(0,0,'k-');hold on;
    for i=1:3
        a1=squeeze(behave_pct_out_mean(i,:,v,:));     % binum x 16
        a2=squeeze(behave_pct_in_mean(i,:,v,:));
        a3=squeeze(behave_pct_reward_mean(i,:,v,:));
        a4=squeeze(behave_pct_inter_mean(i,:,v,:));
        hold on;shaded_errbar([0.1:0.1:1]',a4,plotcolors(i,:));
        hold on;shaded_errbar(([0.1:0.1:1]+1)',a1,plotcolors(i,:));
        hold on;shaded_errbar((2+[0.1:0.1:1])',a3,plotcolors(i,:));
        hold on;shaded_errbar((-[0.1:0.1:1]+4)',a2,plotcolors(i,:));
    end
    xticks([0.5:1:3.5]);xticklabels({'Center','Outbound','Reward','Inbound'});
    xlabel('Position or Time Index');
    ylabel('Time Percentage');title(behavior_type_name{v});
    if v==1;legend('Forced Visit','Free Visit','Error Visit','Location','best');end
end
figure_title='ExtendedDataFig_4c_BehaviorPct_byVisitType';save_figure(figure_title,12);

%% ---- Source Data ED4a, ED4b, ED4c ----
% One row per session x visit type x zone x bin, in plotted order.
if postype~=2 || powerid~=2
    error('generate_ExtendedDataFig_4:slice', ...
        'Source Data expects the drawn slice postype = 2, powerid = 2; got %d, %d.', postype, powerid);
end
visit_tag = {'Forced phase', 'Choice correct', 'Choice error'};   % legend labels
zone_tag = {'center', 'outbound', 'reward', 'inbound'};          % x-axis order
hpc_tags = hpc_layer_labels('tags');
beh_tags = behavior_labels('tags');
n_bin = 10; n_ses = 16;
keys = table(repelem((1:n_ses)', 3*4*n_bin, 1), ...
             repmat(repelem(visit_tag(:), 4*n_bin, 1), n_ses, 1), ...
             repmat(repelem(zone_tag(:), n_bin, 1), n_ses*3, 1), ...
             repmat((1:n_bin)', n_ses*3*4, 1), ...
             'VariableNames', {'session', 'visit_type', 'zone', 'bin'});
Va = nan(height(keys), 1); Vb = nan(height(keys), n_layer_pub); Vc = nan(height(keys), 6);
r0 = 0;
for in = 1:n_ses
    for i = 1:3
        for z = 1:4
            rows = r0 + (1:n_bin); r0 = r0 + n_bin;
            switch zone_tag{z}
                case 'center'
                    Va(rows) = vel_inter_mean(i, :, in);
                    Vb(rows, :) = squeeze(theta_inter_mean(i, :, 1:n_layer_pub, powerid, in));
                    Vc(rows, :) = squeeze(behave_pct_inter_mean(i, :, :, in));
                case 'outbound'
                    Va(rows) = vel_out_mean(i, :, postype, in);
                    Vb(rows, :) = squeeze(theta_out_mean(i, :, 1:n_layer_pub, postype, powerid, in));
                    Vc(rows, :) = squeeze(behave_pct_out_mean(i, :, :, in));
                case 'reward'
                    Va(rows) = vel_reward_mean(i, :, in);
                    Vb(rows, :) = squeeze(theta_reward_mean(i, :, 1:n_layer_pub, powerid, in));
                    Vc(rows, :) = squeeze(behave_pct_reward_mean(i, :, :, in));
                case 'inbound'
                    Va(rows) = vel_in_mean(i, n_bin:-1:1, postype, in);
                    Vb(rows, :) = squeeze(theta_in_mean(i, n_bin:-1:1, 1:n_layer_pub, postype, powerid, in));
                    Vc(rows, :) = squeeze(behave_pct_in_mean(i, n_bin:-1:1, :, in));
            end
        end
    end
end
source_data_write('ED4a', [keys, table(Va, 'VariableNames', {'velocity_cm_s'})]);
source_data_write('ED4b', [keys, array2table(Vb, 'VariableNames', strcat(hpc_tags, '_theta_delta_ratio'))]);
source_data_write('ED4c', [keys, array2table(Vc, 'VariableNames', beh_tags)]);
