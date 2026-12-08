% generate_ExtendedDataFig_3.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 3: theta power, velocity, distance and decoded remote coding
% around each reward stop, aligned to the stop and to movement onset (16 sessions).
%
% Inputs (per session): figure4_future_prediction_data_final_history_dependent (from
%   Figure4_future_prediction_data_final), ThetaCycle_Decode_Info_dHPC2 and
%   Analyze_Theta_Cycle_Broad (from theta_sequence_ripple_analysis),
%   InOutBound_Behavior_Analysis, theta_delta_LFP_HPC (from
%   figure_1_spectrum_HPC_layer_trial_sleep), Ripple_Events_PAPER5, Position_Data_Maze,
%   new_reward_center_in_out, SessionSet16.
% Output: caches pksets_interrun_new and Reviewer2_point8_v4_data, one figure, and
%   Source Data for Extended Data Fig. 3.
% Requires: Signal Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
clear all; close all;
paths = setup_paths();
homedir=paths.session_index_dir; cd(homedir);
load('SessionSet16');
datadir=paths.processed_data_dir;
history_dependent=1;

if ~exist(fullfile(paths.session_index_dir,'pksets_interrun_new.mat'),'file')  % recompute only if the cached dataset is missing
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
% pksets is loaded from both sources below: they are identical except for visit id.
pksetsall0=[];pksetsall=[];interrunall0=[];interrunall1=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('ThetaCycle_Decode_Info_dHPC2','pksets','inter_run');
    pksets(:,end+1)=in;pksetsall=[pksetsall;pksets];
    inter_run(:,end+1)=in;interrunall1=[interrunall1;inter_run];
    load('InOutBound_Behavior_Analysis.mat','pksets','inter_run');
    pksets(:,end+1)=in;pksetsall0=[pksetsall0;pksets];
    inter_run(:,end+1)=in;interrunall0=[interrunall0;inter_run];
end
% below recalculate the next visit id for inter_run
interrunall=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    %load('ThetaCycle_Decode_Info_dHPC2','pksets','inter_run');
    load('InOutBound_Behavior_Analysis.mat','pksets','inter_run');
    inter_run(:,9)=pksets(inter_run(:,2)+1,7); % next visit id
    a=pksets(inter_run(:,2)+1,1);
    ind=a~=inter_run(:,1);
    inter_run(ind,9)=0;
    inter_run(:,end+1)=in;interrunall=[interrunall;inter_run];
end
% only consider pk with good behaviors
indexcludepk= ( round(pksetsall(:,7))>-4 & round(pksetsall(:,7))<=0 ) | ( round(pksetsall(:,7))~=pksetsall(:,7) );
indexcludeinter= ( round(interrunall(:,9))>-4 & round(interrunall(:,9))<=0 ) | abs(round(interrunall(:,9))-interrunall(:,9))>0.1 ; 
pksetsall(:,43)=1;pksetsall(indexcludepk,43)=0;
interrunall(:,22)=1;interrunall(indexcludeinter,22)=0;
cd(homedir);save('pksets_interrun_new','pksetsall','interrunall');
figure;
subplot(1,2,1);
a=pksetsall(~indexcludepk,12)-pksetsall(~indexcludepk,10);histogram(a,[0:2:80]);xline(30,'r');
xlabel('Time Spent at Reward Site (s)');ylabel('Count');title(num2str(mean(a<=30),2));
subplot(1,2,2);
a=interrunall(~indexcludeinter,7)-interrunall(~indexcludeinter,5);histogram(a,[0:1:30]);xline(20,'r');
xlabel('Time Spent at Choice Point (s)');ylabel('Count');title(num2str(mean(a<=20),2));
end

if ~exist(fullfile(datadir,'Reviewer2_point8_v4_data.mat'),'file')  % recompute only if the cached dataset is missing
if history_dependent
    load(fullfile(datadir,'figure4_future_prediction_data_final_history_dependent'),'pksetsall3');
else
    load(fullfile(datadir,'figure4_future_prediction_data_final_history_independent'),'pksetsall3');
end
load('pksets_interrun_new','interrunall');

% Time bins for theta power (625Hz sampling, ±10s around stops)
LFP_Frequency=625;
binum_theta1=625;   % 10s after/before at 625Hz = 625 samples * 0.016s
binum_theta0=320;   % 5.12s before/after
binum_theta=binum_theta1+binum_theta0+1;
time_theta(1,:)=[-binum_theta0:binum_theta1]*0.016;  % after stop: -5s to +10s
time_theta(2,:)=[-binum_theta1:binum_theta0]*0.016;  % before move: -10s to +5s

% Time bins for velocity (0.1s resolution, ±10s around stops)
binum_mt1=100;  % 10s after/before at 0.1s resolution
binum_mt0=50;   % 5s before/after
binum_mt=binum_mt1+binum_mt0+1;
time_mt(1,:)=[-binum_mt0:binum_mt1]*0.1;  % after stop: -5s to +10s
time_mt(2,:)=[-binum_mt1:binum_mt0]*0.1;  % before move: -10s to +5s

reward_dis_cut=70;
error_tolerant=0.1;
lowtheta_dur=0.2;
none_cutoff=-1;
doPlot=0;

%% Process each session
reward_theta_stop=cell(16,1);
center_theta_stop=cell(16,1);
reward_velocity_stop=cell(16,1);
center_velocity_stop=cell(16,1);
reward_remote_state_stop=cell(16,1);
center_remote_state_stop=cell(16,1);
pksets_all=cell(16,1);
inter_run_all=cell(16,1);

figure('Name','Session Quality Check');
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);

    % Load decode data for state-based remote coding analysis
    if history_dependent
        load('ThetaCycle_Decode_Info_dHPC2','deseqall','linear_pos');
    else
        load('ThetaCycle_Decode_Info_dHPC2_noPositionTransition','deseqall','linear_pos');
    end
    load('Analyze_Theta_Cycle_Broad', 'reftheta');
    load('Ripple_Events_PAPER5.mat', 'ripples');
    % Filter ripples
    ind_rip = ripples(:,10) < 10 & ripples(:,2) - ripples(:,1) > 0.035 & ripples(:,6) == 1;
    ripples = ripples(ind_rip,:);

    % Load LFP data
    load('theta_delta_LFP_HPC.mat', 'lfptime','thetapower','deltapower');

    % Z-score and compute theta/delta
    thetadelta=thetapower./deltapower;
    thetapower=zscore(thetapower,0,1);

    % Select trial data only
    ind=lfptime(:,2)>0;
    lfptime_trial=lfptime(ind,:);
    thetapower=thetapower(ind,:);
    thetadelta=thetadelta(ind,:);

    % Downsample LFP (625Hz to 62.5Hz)
    lfptime_trial_d=lfptime_trial(1:10:end,:);
    thetapower_d=thetapower(1:10:end,1:7);
    thetadelta_d=thetadelta(1:10:end,1:7);

    % Load position and behavioral data
    load('Position_Data_Maze.mat');
    load('new_reward_center_in_out','pos_behave_marker');
    pos_behave_marker=pos_behave_marker(:,3:4);

    % Prepare low theta mask for "none" state
    ruler=Position_Data(:,1); template=reftheta(:,1);
    [outputindex,error]=match(template,ruler,0);
    valid_ind=abs(error)<error_tolerant;
    reftheta(:,7)=NaN;
    reftheta(valid_ind,7)=Position_Data(outputindex(valid_ind),5); % velocity
    [segments,lowtheta_mask]=find_low_theta_segments(reftheta(:,3),reftheta(:,7),LFP_Frequency,lowtheta_dur,doPlot,none_cutoff);

    % Match reftheta to deseqall for lowtheta_mask
    ruler=reftheta(:,1); template=deseqall(:,1);
    [outputindex2,error2]=match(template,ruler,0);
    valid_ind2=abs(error2)<error_tolerant;
    deseqall(:,45)=NaN;
    deseqall(valid_ind2,45)=lowtheta_mask(outputindex2(valid_ind2)); % lowtheta_mask duration for none state

    % Mark decode frames during ripples
    timewin=0.01;
    deseqall(:,46)=0; % overlap with ripple
    deseqall(:,43:44)=0; % associated ripple id ca1 | ca3
    for ri=1:size(ripples,1)
        ind_rip_time=deseqall(:,1)>=ripples(ri,1)-timewin & deseqall(:,1)<=ripples(ri,2)+timewin;
        deseqall(ind_rip_time,46)=1;
        deseqall(ind_rip_time,42+ripples(ri,6))=ri;
    end
    % Update col 46: theta or ripple associated
    deseqall(:,46)=deseqall(:,40)>0 | deseqall(:,46)>0;

    % Build time grid at 0.1s resolution for velocity
    trials=unique(lfptime_trial(:,2));
    mt_time=[];
    for tr=1:length(trials)
        indtr=lfptime_trial(:,2)==trials(tr);
        t_trial=lfptime_trial(indtr,1);
        t=(min(t_trial)+0.1:0.1:max(t_trial)-0.1)';
        t(:,2)=trials(tr);
        mt_time=[mt_time;t];
    end

    % Match position data to mt_time grid
    ruler=Position_Data(:,1);
    template=mt_time(:,1);
    [outputindex,error]=match(template,ruler,0);
    mt_time(:,3)=Position_Data(outputindex,5); % velocity
    mt_time(:,4:5)=pos_behave_marker(outputindex,:);
    mt_time(:,6)=vecnorm(Position_Data(outputindex,2:3),2,2); % distance to center

    % Get stops for this session
    ind=pksetsall3(:,45)==in;
    pksets=pksetsall3(ind,:);

    ind=interrunall(:,21)==in;
    inter_run=interrunall(ind,:);

    % Match inter_run to pksets to extract next arm
    % Use inter_run(:,2) as row index into pksets
    inter_run(:,end+1) = pksets(inter_run(:,2),44); % next arm

    % Quality filters
    ind_qualifyReward = pksets(:,3)>=reward_dis_cut & pksets(:,3)<125 & pksets(:,27)<=30;
    ind_qualifyCenter = (inter_run(:,7)-inter_run(:,5))<=30;

    % Store original indices before filtering
    pksets_original_idx = find(ind_qualifyReward);
    inter_run_original_idx = find(ind_qualifyCenter);

    pksets=pksets(ind_qualifyReward,:);
    inter_run=inter_run(ind_qualifyCenter,:);

    % Match stop times to LFP indices and mt_time indices
    reward_index=[10,12];  % cols in pksets: stop time, move time
    center_index=[5,7];    % cols in inter_run: stop time, move time

    reward_lfp_index=nan(size(pksets,1),2);
    center_lfp_index=nan(size(inter_run,1),2);
    reward_mt_index=nan(size(pksets,1),2);
    center_mt_index=nan(size(inter_run,1),2);

    for i=1:2
        % LFP indices
        ruler=lfptime_trial_d(:,1);
        template=pksets(:,reward_index(i));
        [outputindex,error]=match(template,ruler,0);
        reward_lfp_index(:,i)=outputindex;

        ruler=lfptime_trial_d(:,1);
        template=inter_run(:,center_index(i));
        [outputindex,error]=match(template,ruler,0);
        center_lfp_index(:,i)=outputindex;

        % mt_time indices for velocity
        ruler=mt_time(:,1);
        template=pksets(:,reward_index(i));
        [outputindex,error]=match(template,ruler,0);
        reward_mt_index(:,i)=outputindex;

        ruler=mt_time(:,1);
        template=inter_run(:,center_index(i));
        [outputindex,error]=match(template,ruler,0);
        center_mt_index(:,i)=outputindex;
    end

    % Extract theta power around stops
    reward_theta_i=nan(size(pksets,1),2,binum_theta,7,2);
    center_theta_i=nan(size(inter_run,1),2,binum_theta,7,2);

    for k=1:2
        if k==1 % after stop
            binum_left=binum_theta0;
            binum_right=binum_theta1;
        else % before move
            binum_left=binum_theta1;
            binum_right=binum_theta0;
        end

        % Reward stops
        for i=1:size(pksets,1)
            indk=reward_lfp_index(i,k)-binum_left:reward_lfp_index(i,k)+binum_right;
            if any(indk<1 | indk>size(lfptime_trial_d,1))
                continue;
            end
            reward_theta_i(i,k,:,:,1)=thetapower_d(indk,:);
            reward_theta_i(i,k,:,:,2)=thetadelta_d(indk,:);
            % Set to NaN if trial mismatch
            indnan=lfptime_trial_d(indk,2)~=pksets(i,1);
            reward_theta_i(i,k,indnan,:,:)=nan;
        end

        % Center stops
        for i=1:size(inter_run,1)
            indk=center_lfp_index(i,k)-binum_left:center_lfp_index(i,k)+binum_right;
            if any(indk<1 | indk>size(lfptime_trial_d,1))
                continue;
            end
            center_theta_i(i,k,:,:,1)=thetapower_d(indk,:);
            center_theta_i(i,k,:,:,2)=thetadelta_d(indk,:);
            % Set to NaN if trial mismatch
            indnan=lfptime_trial_d(indk,2)~=inter_run(i,1);
            center_theta_i(i,k,indnan,:,:)=nan;
        end
    end

    % Extract velocity and distance around stops
    reward_velocity_i=nan(size(pksets,1),2,binum_mt,2);
    center_velocity_i=nan(size(inter_run,1),2,binum_mt,2);

    % Remote coding by state arrays: (stop, before/after, time_bin, [remote_theta, remote_none, remote_ripple])
    reward_remote_state_i=nan(size(pksets,1),2,binum_mt,3);
    center_remote_state_i=nan(size(inter_run,1),2,binum_mt,3);

    % Nearby coding by state arrays: (stop, before/after, time_bin, [nearby_theta, nearby_none, nearby_ripple])
    reward_nearby_state_i=nan(size(pksets,1),2,binum_mt,3);
    center_nearby_state_i=nan(size(inter_run,1),2,binum_mt,3);

    % State-normalized remote coding arrays: divided by sum of each state
    reward_remote_state_norm_i=nan(size(pksets,1),2,binum_mt,3);
    center_remote_state_norm_i=nan(size(inter_run,1),2,binum_mt,3);

    % State-normalized nearby coding arrays: divided by sum of each state
    reward_nearby_state_norm_i=nan(size(pksets,1),2,binum_mt,3);
    center_nearby_state_norm_i=nan(size(inter_run,1),2,binum_mt,3);

    % Next arm coding by state arrays: (stop, before/after, time_bin, [next_theta, next_none, next_ripple])
    reward_next_state_i=nan(size(pksets,1),2,binum_mt,3);
    center_next_state_i=nan(size(inter_run,1),2,binum_mt,3);

    % State-normalized next arm coding arrays: divided by sum of each state
    reward_next_state_norm_i=nan(size(pksets,1),2,binum_mt,3);
    center_next_state_norm_i=nan(size(inter_run,1),2,binum_mt,3);

    % Reward zone indicator for remote coding
    ind_reward_zone=linear_pos(:,4)>=reward_dis_cut;

    % Compute distance between decoded and actual positions for nearby coding
    decode_dist=sqrt((deseqall(:,2)-deseqall(:,4)).^2 + (deseqall(:,3)-deseqall(:,5)).^2);
    ind_nearby=decode_dist<=30;

    for k=1:2
        if k==1 % after stop
            binum_left=binum_mt0;
            binum_right=binum_mt1;
        else % before move
            binum_left=binum_mt1;
            binum_right=binum_mt0;
        end

        % Reward stops
        for i=1:size(pksets,1)
            indk=reward_mt_index(i,k)-binum_left:reward_mt_index(i,k)+binum_right;
            if any(indk<1 | indk>size(mt_time,1))
                continue;
            end
            reward_velocity_i(i,k,:,:)=mt_time(indk,[3,6]); % col 3=velocity, col 6=distance
            % Set to NaN if trial mismatch
            indnan=mt_time(indk,2)~=pksets(i,1);
            reward_velocity_i(i,k,indnan,:)=nan;
        end

        % Center stops
        for i=1:size(inter_run,1)
            indk=center_mt_index(i,k)-binum_left:center_mt_index(i,k)+binum_right;
            if any(indk<1 | indk>size(mt_time,1))
                continue;
            end
            center_velocity_i(i,k,:,:)=mt_time(indk,[3,6]); % col 3=velocity, col 6=distance
            % Set to NaN if trial mismatch
            indnan=mt_time(indk,2)~=inter_run(i,1);
            center_velocity_i(i,k,indnan,:)=nan;
        end
    end

    % Extract remote coding by state (theta/none/ripple)
    % Pre-compute bin assignments for deseqall
    bin_edges=[mt_time(:,1)-0.05; mt_time(end,1)+0.05];
    [~,~,deseqall_bin_idx]=histcounts(deseqall(:,1),bin_edges);

    for k=1:2
        if k==1 % after stop
            binum_left=binum_mt0;
            binum_right=binum_mt1;
        else % before move
            binum_left=binum_mt1;
            binum_right=binum_mt0;
        end

        % Reward stops
        for i=1:size(pksets,1)
            % Skip forced error visits
            if pksets(i,7)>-4 & pksets(i,7)<=0
                continue;
            end

            % Use original pkset index for deseqall selection
            original_idx = pksets_original_idx(i);

            % Define state selections
            lia_theta_i=deseqall(:,29)==original_idx & deseqall(:,40)>0 & deseqall(:,43)==0 & deseqall(:,44)==0;
            lia_none_i=deseqall(:,29)==original_idx & deseqall(:,46)==0 & deseqall(:,45)>=lowtheta_dur;
            lia_i=deseqall(:,29)==original_idx;

            indk=reward_mt_index(i,k)-binum_left:reward_mt_index(i,k)+binum_right;
            for tb=1:length(indk)
                if indk(tb)<1 || indk(tb)>size(mt_time,1)
                    continue;
                end
                if mt_time(indk(tb),2)~=pksets(i,1)
                    continue;
                end

                ind_bin=deseqall_bin_idx==indk(tb);
                n_total=sum(ind_bin & lia_i);
                if n_total==0
                    continue;
                end

                % Theta state: remote reward coding
                sel_theta=ind_bin & lia_theta_i;
                remote_theta=sel_theta & linear_pos(:,6)~=pksets(i,2) & linear_pos(:,6)>0 & ind_reward_zone;
                reward_remote_state_i(i,k,tb,1)=sum(remote_theta)/n_total;
                n_theta=sum(sel_theta);
                if n_theta>0
                    reward_remote_state_norm_i(i,k,tb,1)=sum(remote_theta)/n_theta;
                end

                % None state: remote reward coding
                sel_none=ind_bin & lia_none_i;
                remote_none=sel_none & linear_pos(:,6)~=pksets(i,2) & linear_pos(:,6)>0 & ind_reward_zone;
                reward_remote_state_i(i,k,tb,2)=sum(remote_none)/n_total;
                n_none=sum(sel_none);
                if n_none>0
                    reward_remote_state_norm_i(i,k,tb,2)=sum(remote_none)/n_none;
                end

                % Ripple state: remote reward coding
                sel_ripple=ind_bin & (deseqall(:,43)>0 | deseqall(:,44)>0) & lia_i;
                remote_ripple=sel_ripple & linear_pos(:,6)~=pksets(i,2) & linear_pos(:,6)>0 & ind_reward_zone;
                reward_remote_state_i(i,k,tb,3)=sum(remote_ripple)/n_total;
                n_ripple=sum(sel_ripple);
                if n_ripple>0
                    reward_remote_state_norm_i(i,k,tb,3)=sum(remote_ripple)/n_ripple;
                end

                % Next arm coding (only if valid next arm exists and differs from current)
                if pksets(i,44)>0 && pksets(i,44)~=pksets(i,2)
                    % Theta state: next arm coding
                    next_theta=sel_theta & linear_pos(:,6)==pksets(i,44) & ind_reward_zone;
                    reward_next_state_i(i,k,tb,1)=sum(next_theta)/n_total;
                    if n_theta>0
                        reward_next_state_norm_i(i,k,tb,1)=sum(next_theta)/n_theta;
                    end

                    % None state: next arm coding
                    next_none=sel_none & linear_pos(:,6)==pksets(i,44) & ind_reward_zone;
                    reward_next_state_i(i,k,tb,2)=sum(next_none)/n_total;
                    if n_none>0
                        reward_next_state_norm_i(i,k,tb,2)=sum(next_none)/n_none;
                    end

                    % Ripple state: next arm coding
                    next_ripple=sel_ripple & linear_pos(:,6)==pksets(i,44) & ind_reward_zone;
                    reward_next_state_i(i,k,tb,3)=sum(next_ripple)/n_total;
                    if n_ripple>0
                        reward_next_state_norm_i(i,k,tb,3)=sum(next_ripple)/n_ripple;
                    end
                end

                % Theta state: nearby coding
                nearby_theta=sel_theta & ind_nearby;
                reward_nearby_state_i(i,k,tb,1)=sum(nearby_theta)/n_total;
                if n_theta>0
                    reward_nearby_state_norm_i(i,k,tb,1)=sum(nearby_theta)/n_theta;
                end

                % None state: nearby coding
                nearby_none=sel_none & ind_nearby;
                reward_nearby_state_i(i,k,tb,2)=sum(nearby_none)/n_total;
                if n_none>0
                    reward_nearby_state_norm_i(i,k,tb,2)=sum(nearby_none)/n_none;
                end

                % Ripple state: nearby coding
                nearby_ripple=sel_ripple & ind_nearby;
                reward_nearby_state_i(i,k,tb,3)=sum(nearby_ripple)/n_total;
                if n_ripple>0
                    reward_nearby_state_norm_i(i,k,tb,3)=sum(nearby_ripple)/n_ripple;
                end
            end
        end

        % Center stops (simplified - use time-based selection)
        for i=1:size(inter_run,1)
            indk=center_mt_index(i,k)-binum_left:center_mt_index(i,k)+binum_right;
            for tb=1:length(indk)
                if indk(tb)<1 || indk(tb)>size(mt_time,1)
                    continue;
                end
                if mt_time(indk(tb),2)~=inter_run(i,1)
                    continue;
                end

                ind_bin=deseqall_bin_idx==indk(tb);
                n_total=sum(ind_bin);
                if n_total==0
                    continue;
                end

                % Theta state: remote center coding
                sel_theta=ind_bin & deseqall(:,40)>0 & deseqall(:,43)==0 & deseqall(:,44)==0;
                remote_theta=sel_theta & linear_pos(:,6)~=inter_run(i,3) & linear_pos(:,6)>0 & ind_reward_zone;
                center_remote_state_i(i,k,tb,1)=sum(remote_theta)/n_total;
                n_theta=sum(sel_theta);
                if n_theta>0
                    center_remote_state_norm_i(i,k,tb,1)=sum(remote_theta)/n_theta;
                end

                % None state: remote center coding
                sel_none=ind_bin & deseqall(:,46)==0 & deseqall(:,45)>=lowtheta_dur;
                remote_none=sel_none & linear_pos(:,6)~=inter_run(i,3) & linear_pos(:,6)>0 & ind_reward_zone;
                center_remote_state_i(i,k,tb,2)=sum(remote_none)/n_total;
                n_none=sum(sel_none);
                if n_none>0
                    center_remote_state_norm_i(i,k,tb,2)=sum(remote_none)/n_none;
                end

                % Ripple state: remote center coding
                sel_ripple=ind_bin & (deseqall(:,43)>0 | deseqall(:,44)>0);
                remote_ripple=sel_ripple & linear_pos(:,6)~=inter_run(i,3) & linear_pos(:,6)>0 & ind_reward_zone;
                center_remote_state_i(i,k,tb,3)=sum(remote_ripple)/n_total;
                n_ripple=sum(sel_ripple);
                if n_ripple>0
                    center_remote_state_norm_i(i,k,tb,3)=sum(remote_ripple)/n_ripple;
                end

                % Next arm coding (only if valid next arm exists and differs from current)
                next_arm_center=inter_run(i,end);
                if  next_arm_center>0 && next_arm_center~=inter_run(i,3)
                    % Theta: next arm coding
                    next_theta=sel_theta & linear_pos(:,6)==next_arm_center & ind_reward_zone;
                    center_next_state_i(i,k,tb,1)=sum(next_theta)/n_total;
                    if n_theta>0
                        center_next_state_norm_i(i,k,tb,1)=sum(next_theta)/n_theta;
                    end

                    % None: next arm coding
                    next_none=sel_none & linear_pos(:,6)==next_arm_center & ind_reward_zone;
                    center_next_state_i(i,k,tb,2)=sum(next_none)/n_total;
                    if n_none>0
                        center_next_state_norm_i(i,k,tb,2)=sum(next_none)/n_none;
                    end

                    % Ripple: next arm coding
                    next_ripple=sel_ripple & linear_pos(:,6)==next_arm_center & ind_reward_zone;
                    center_next_state_i(i,k,tb,3)=sum(next_ripple)/n_total;
                    if n_ripple>0
                        center_next_state_norm_i(i,k,tb,3)=sum(next_ripple)/n_ripple;
                    end
                end

                % Theta state: nearby coding
                nearby_theta=sel_theta & ind_nearby;
                center_nearby_state_i(i,k,tb,1)=sum(nearby_theta)/n_total;
                if n_theta>0
                    center_nearby_state_norm_i(i,k,tb,1)=sum(nearby_theta)/n_theta;
                end

                % None state: nearby coding
                nearby_none=sel_none & ind_nearby;
                center_nearby_state_i(i,k,tb,2)=sum(nearby_none)/n_total;
                if n_none>0
                    center_nearby_state_norm_i(i,k,tb,2)=sum(nearby_none)/n_none;
                end

                % Ripple state: nearby coding
                nearby_ripple=sel_ripple & ind_nearby;
                center_nearby_state_i(i,k,tb,3)=sum(nearby_ripple)/n_total;
                if n_ripple>0
                    center_nearby_state_norm_i(i,k,tb,3)=sum(nearby_ripple)/n_ripple;
                end
            end
        end
    end

    % Store results
    reward_theta_stop{in}=reward_theta_i;
    center_theta_stop{in}=center_theta_i;
    reward_velocity_stop{in}=reward_velocity_i;
    center_velocity_stop{in}=center_velocity_i;
    reward_remote_state_stop{in}=reward_remote_state_i;
    center_remote_state_stop{in}=center_remote_state_i;
    reward_nearby_state_stop{in}=reward_nearby_state_i;
    center_nearby_state_stop{in}=center_nearby_state_i;
    reward_remote_state_norm_stop{in}=reward_remote_state_norm_i;
    center_remote_state_norm_stop{in}=center_remote_state_norm_i;
    reward_nearby_state_norm_stop{in}=reward_nearby_state_norm_i;
    center_nearby_state_norm_stop{in}=center_nearby_state_norm_i;
    reward_next_state_stop{in}=reward_next_state_i;
    center_next_state_stop{in}=center_next_state_i;
    reward_next_state_norm_stop{in}=reward_next_state_norm_i;
    center_next_state_norm_stop{in}=center_next_state_norm_i;
    pksets_all{in}=pksets;
    inter_run_all{in}=inter_run;

    % Quality check plot
    subplot(4,4,in);
    % Plot average theta power for reward stops (channel 4, theta power)
    mu=squeeze(nanmean(reward_theta_i(:,1,:,4,1),1));
    plot(time_theta(1,:),mu,'b-'); hold on;
    mu=squeeze(nanmean(reward_theta_i(:,2,:,4,1),1));
    plot(time_theta(2,:),mu,'r-');
    xline(0,'k--');
    title(['Session ',num2str(in)]);
    xlabel('Time (s)'); ylabel('Theta power (z)');
    if in==1
        legend({'After stop','Before move'},'Location','best');
    end
    in
end
sgtitle('Quality Check: Reward Theta Power (Ch4)');
set(gcf,'Color','w');

% Save per-session results
cd(datadir);
save('Reviewer2_point8_v4_data',...
    'reward_theta_stop','center_theta_stop',...
    'reward_velocity_stop','center_velocity_stop',...
    'reward_remote_state_stop','center_remote_state_stop',...
    'reward_nearby_state_stop','center_nearby_state_stop',...
    'reward_remote_state_norm_stop','center_remote_state_norm_stop',...
    'reward_nearby_state_norm_stop','center_nearby_state_norm_stop',...
    'reward_next_state_stop','center_next_state_stop',...
    'reward_next_state_norm_stop','center_next_state_norm_stop',...
    'pksets_all','inter_run_all','pksetsall3',...
    'time_theta','binum_theta','binum_theta0','binum_theta1',...
    'time_mt','binum_mt','binum_mt0','binum_mt1','-v7.3');

disp('Theta power, velocity, and remote state coding extraction complete.');

else
cd(datadir);load('Reviewer2_point8_v4_data');
end
%% Aggregate: pool i=1 (forced) and i=3 (correct free) together
reward_theta_combined_session=nan(2,binum_theta,7,2,16);
center_theta_combined_session=nan(2,binum_theta,7,2,16);
reward_velocity_combined_session=nan(2,binum_mt,2,16);
center_velocity_combined_session=nan(2,binum_mt,2,16);
reward_remote_state_norm_combined_session=nan(2,binum_mt,3,16);
center_remote_state_norm_combined_session=nan(2,binum_mt,3,16);
reward_next_state_norm_combined_session=nan(2,binum_mt,3,16);
center_next_state_norm_combined_session=nan(2,binum_mt,3,16);

for in=1:16
    pksets=pksets_all{in};
    inter_run=inter_run_all{in};

    % Pool forced + correct free for reward
    indi_reward = (pksets(:,7)>0 & pksets(:,7)<=3)  | ...
                  (pksets(:,7)>=4 & pksets(:,7)<=7);
    reward_theta_combined_session(:,:,:,:,in)=nanmean(reward_theta_stop{in}(indi_reward,:,:,:,:),1);
    reward_velocity_combined_session(:,:,:,in)=nanmean(reward_velocity_stop{in}(indi_reward,:,:,:),1);
    reward_remote_state_norm_combined_session(:,:,:,in)=nanmean(reward_remote_state_norm_stop{in}(indi_reward,:,:,:),1);
    reward_next_state_norm_combined_session(:,:,:,in)=nanmean(reward_next_state_norm_stop{in}(indi_reward,:,:,:),1);

    % Pool forced + correct free for center
    indi_center = (inter_run(:,4)>0 & inter_run(:,4)<=3) | ...
                  (inter_run(:,4)>=4 & inter_run(:,4)<=7);
    center_theta_combined_session(:,:,:,:,in)=nanmean(center_theta_stop{in}(indi_center,:,:,:,:),1);
    center_velocity_combined_session(:,:,:,in)=nanmean(center_velocity_stop{in}(indi_center,:,:,:),1);
    center_remote_state_norm_combined_session(:,:,:,in)=nanmean(center_remote_state_norm_stop{in}(indi_center,:,:,:),1);
    center_next_state_norm_combined_session(:,:,:,in)=nanmean(center_next_state_norm_stop{in}(indi_center,:,:,:),1);
end

%% Plot results
ch=4; % Channel 4 = DG oml, the layer the caption names
xlim_col={[-5 5],[-5 5]};

% Two columns (aligned to the stop, aligned to movement onset), four rows:
% {ylabel, source, which slice, which time base}
s3_rows={
    'Distance to center (cm)', 'velocity', 2, 'mt';
    'Velocity (cm/s)',         'velocity', 1, 'mt';
    'Theta power (z score)',   'theta',    1, 'theta';
    'Remote coding prob.',     'remote',   1, 'mt';
};
col_titles={'Stop','Start'};

figure('Name','ExtendedDataFig_3_after_stop_before_move_reward');
for k=1:2
    for row=1:size(s3_rows,1)
        subplot(size(s3_rows,1),2,(row-1)*2+k); hold on;
        switch s3_rows{row,2}
            case 'velocity'
                d=reward_velocity_combined_session(k,:,s3_rows{row,3},:); sdim=4;
            case 'theta'
                d=reward_theta_combined_session(k,:,ch,s3_rows{row,3},:); sdim=5;
            case 'remote'
                d=reward_remote_state_norm_combined_session(k,:,s3_rows{row,3},:); sdim=4;
        end
        % SEM over the sessions with a value at each time bin
        mu=squeeze(nanmean(d,sdim)); er=squeeze(nanstd(d,0,sdim)./sqrt(sum(~isnan(d),sdim)));
        if strcmp(s3_rows{row,4},'theta'), x=time_theta(k,:); else, x=time_mt(k,:); end
        patch([x fliplr(x)], [mu+er fliplr(mu-er)], [0.4 0.4 0.4], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
        plot(x, mu, '-', 'Color', [0 0 0], 'LineWidth', 1.5);
        xline(0,'k--','LineWidth',1.5);
        ylabel(s3_rows{row,1},'FontSize',12);
        xlim(xlim_col{k});
        if row==1, title(col_titles{k},'FontSize',13); end
        if row==size(s3_rows,1)
            xlabel('Time (s)','FontSize',12);   % only the bottom axis is labeled
        else
            xticklabels([]);
        end
        set(gca,'FontSize',12,'TickDir','out'); box off;
    end
end
set(gcf,'Color','w');
save_figure('ExtendedDataFig_3_after_stop_before_move_reward');

%% ---- Source Data ED3 ----
% Two files: distance, velocity and remote coding (0.1 s bins), and theta power
% (16 ms bins). Rows: session x alignment x time bin.
layer_tags=hpc_layer_labels('tags');
T3p=table(); T3t=table();
for in=1:16
    for k=1:2
        xl=xlim_col{k};
        tm=time_mt(k,:)';    jm=tm>=xl(1)-1e-9 & tm<=xl(2)+1e-9;
        tt=time_theta(k,:)'; jt=tt>=xl(1)-1e-9 & tt<=xl(2)+1e-9;
        T3p=[T3p; table(repmat(in,sum(jm),1), repmat(col_titles(k),sum(jm),1), tm(jm), ...
            squeeze(reward_velocity_combined_session(k,jm,2,in))', ...
            squeeze(reward_velocity_combined_session(k,jm,1,in))', ...
            squeeze(reward_remote_state_norm_combined_session(k,jm,1,in))', ...
            'VariableNames',{'session','alignment','time_s','distance_to_center_cm', ...
                             'velocity_cm_s','remote_coding_probability'})]; %#ok<AGROW>
        T3t=[T3t; table(repmat(in,sum(jt),1), repmat(col_titles(k),sum(jt),1), tt(jt), ...
            squeeze(reward_theta_combined_session(k,jt,ch,1,in))', ...
            'VariableNames',{'session','alignment','time_s',[layer_tags{ch} '_theta_power_z']})]; %#ok<AGROW>
    end
end
source_data_write('ED3',T3p,'position_decode');
source_data_write('ED3',T3t,'theta_power');
