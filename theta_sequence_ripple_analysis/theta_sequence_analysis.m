% theta_sequence_analysis.m
% -----------------------------------------------------------------------------
% Theta-sequence data for Figures 2 and 3 and Supplementary Fig. 7. First runs the
% per-session steps in this folder for all 16 sessions (analyze_thetacycle,
% generate_ThetaCycle_Decode_Info_dHPC2 and its _noPositionTransition version), then,
% for each decoder (history_dependent = 0 memoryless, 1 history-dependent):
%   Part 1 - cuts each theta cycle trough to trough, builds the decoded-position
%            sequence, saves theta_trough_trough_2_v4 (or
%            theta_trough_trough_2_noPositionTransition_v4) per session and the
%            across-session Figure_3_2026_review_data_hd_<hd>_v2.
%   Part 2 - quantifies the sequences (weighted-mean trajectory, slope, sequence
%            score) into Figure_3_2026_review_data_ThetaSeq_Quant_hd<hd>_*.
%
% Inputs (per session): Position_Data_Maze, Ripple_Events_PAPER5,
%   new_reward_center_in_out, SessionSummary_behavior_states_efficient, SessionSet16,
%   and the datasets built by the per-session steps.
% Requires: Statistics, Image Processing and Signal Processing toolboxes.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
datadir=paths.processed_data_dir;
cd(datadir);load('SessionSummary_behavior_states_efficient.mat','Position_Video_Set');
timewin=0.01;reward_dis_cut=70;min_dewinN=14;phasebin=10;
normalize_fr = 0; % Set to 1 to normalize firing rates (min-max), 0 for raw

% general analysis of decoding windows in theta cycles 
for in=1:16
    analyze_thetacycle(in)
    generate_ThetaCycle_Decode_Info_dHPC2_noPositionTransition(in);
    generate_ThetaCycle_Decode_Info_dHPC2(in);
end
for history_dependent=0:1
% theta seq representation 
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    if history_dependent==1
        load('ThetaCycle_Decode_Info_dHPC2.mat','linear_maze','linear_pos','deseqall','thetacycle','thetacycle_depos_dist');
    else
        load('ThetaCycle_Decode_Info_dHPC2_noPositionTransition.mat','linear_maze','linear_pos','deseqall','thetacycle','thetacycle_depos_dist');
    end
    load('Analyze_Theta_Cycle_Broad','reftheta','lfptime_trial','lfpz_trial');
    load('Ripple_Events_PAPER5.mat','ripples');
    load('Position_Data_Maze.mat');
    load('new_reward_center_in_out','pos_behave_marker','pksets');
   
    % below use new version of behavior epochs 
    ruler=Position_Data(:,1);template=thetacycle(:,6);[outputindex,error]=match(template,ruler,0);
    thetacycle(:,[62,68])=pos_behave_marker(outputindex,3:4);
    % Max across both spatial dimensions (2 and 3)
    max_prob = max(max(linear_maze, [], 2), [], 3);
    deseqall(:, 49) = max_prob; 
    deseqall(:, 50) = squeeze(sum(sum(linear_maze,2),3));

    ind=thetacycle(:,27)<=30;thetacycle(ind,26)=0;
    ind=ripples(:,10)<=10 & ripples(:,2)-ripples(:,1)>0.035 & ripples(:,6)==1;
    ripples=ripples(ind,:);
    thetacycle(:,79)=0; deseqall(:,43:44)=0;% associated ripple id
    for i=1:size(ripples,1)
        ind= deseqall(:,1)>=ripples(i,1)-timewin & deseqall(:,1)<=ripples(i,2)+timewin ;
        deseqall(ind,42+ripples(i,6))=i;
        ind= thetacycle(:,6)>=ripples(i,1)-0.05 & thetacycle(:,6)<=ripples(i,2)+0.05 ;
        thetacycle(ind,79)=i;
    end
    ruler=reftheta(:,1);template=deseqall(:,1);[outputindex,error]=match(template,ruler,0);
    deseqall(:,45:46)=reftheta(outputindex,3:4);
    %deseqall(:,47)=linear_pos(:,3); % decoded arm no center
    %deseqall(:,48)=linear_pos(:,5)==linear_pos(:,6); % if local
    thetacycle_depos_dist(:,1,:)=squeeze(thetacycle_depos_dist(:,1,:))./thetacycle(:,24);
    [M,I]=max(squeeze(thetacycle_depos_dist(:,1,:)),[],2); 
    thetacycle(:,59:60)=[I-1,M];
    [M,I]=max(squeeze(thetacycle_depos_dist(:,1,2:9)),[],2); 
    thetacycle(:,63)=I;
    thetacycle(:,64)=M+squeeze(thetacycle_depos_dist(:,1,1));
    thetacycle(:,61)=thetacycle(:,26)==thetacycle(:,59) ;%| thetacycle(:,26)==thetacycle(:,63); % if local
    for i=1:size(thetacycle,1)     
        thetacycle(i,67)=squeeze(thetacycle_depos_dist(i,1,thetacycle(i,26)+1));
    end
    deseqall(:,27)=ceil(deseqall(:,27)/phasebin);
    despikez=zscore(deseqall(:,[6:7,19:20,23:24]),0,1);
    despike=deseqall(:,[6:7,19:20,23:24]);
    thetacycle2=thetacycle(thetacycle(:,79)==0 & thetacycle(:,24)>=min_dewinN & thetacycle(:,64)>=0.5 & thetacycle(:,62)>0,:);
    thetaid=thetacycle2(:,21);
    thetaseq=zeros(size(thetaid,1),50,36,3);
    thetaseq2=zeros(size(thetaid,1),101,36,3);
    thetaseq3=zeros(size(thetaid,1),201,36);
    thetafire=zeros(size(thetaid,1),6,36,2);
    lia=ismember(deseqall(:,40),thetaid(:,1));
    deseqall0=deseqall(lia,:);
    despikez0=despikez(lia,:);
    despike0=despike(lia,:);
    linear_maze0=linear_maze(lia,:,:);
    linear_pos0=linear_pos(lia,:);
    linear_pos0(:,2)=ceil(linear_pos0(:,2)/2);
    %ind=linear_pos0(:,2)>50;
    %linear_pos0(ind,2)=50;
    seqn=zeros(size(thetaid,1),36);

    % below specifically determine the coming arm for thetacycles on center
    thetacycle2(:,80)=nan;
    for i=1:size(pksets,1)-1
        if pksets(i,1)==pksets(i+1,1)
            ind= thetacycle2(:,6)>=pksets(i,4) & thetacycle2(:,6)<=pksets(i+1,4) & thetacycle2(:,26)==0 ;
            thetacycle2(ind,80)=pksets(i,2);
        end
    end

    for j=1:size(deseqall0,1)
        ratbin=linear_pos0(j,2); % shift from the rat's current position 
        if ratbin<=50
        id=deseqall0(j,40);
        i=find(thetaid(:,1)==id);
        phase=deseqall0(j,27);  
        seqn(i,phase)=seqn(i,phase)+1;
        thetafire(i,:,phase,1)=thetafire(i,:,phase,1)+despike0(j,:);
        thetafire(i,:,phase,2)=thetafire(i,:,phase,2)+despikez0(j,:);  
        startind=52-ratbin;
        endind=101-ratbin; 
        for h=1:3
            if h==1
                a=squeeze(linear_maze0(j,:,thetacycle2(i,63)));
            elseif h==2
                a=squeeze(linear_maze0(j,:,thetacycle2(i,63)));
                a(1:15)=squeeze(nanmean(linear_maze0(j,1:15,:),3));
            else
                a=squeeze(nanmean(linear_maze0(j,:,:),3));
            end
            thetaseq(i,:,phase,h)=thetaseq(i,:,phase,h)+a;
            thetaseq2(i,startind:endind,phase,h)=thetaseq2(i,startind:endind,phase,h)+a;
        end

        if thetacycle2(i,26)>0 % not center
            startind=51+ratbin;
            endind=150+ratbin;    
            lia3=ismember(1:8,thetacycle2(i,26));
            a=[squeeze(linear_maze0(j,50:-1:1,thetacycle2(i,26))),squeeze(nanmean(linear_maze0(j,:,lia3==0),3))];
            thetaseq3(i,startind:endind,phase)=thetaseq3(i,startind:endind,phase)+a;
        elseif thetacycle2(i,26)==0 % center
             startind=51+ratbin;
             endind=150+ratbin;   
             if thetacycle2(i,80)>0
                lia3=ismember(1:8,thetacycle2(i,80));
                a=[squeeze(linear_maze0(j,50:-1:1,thetacycle2(i,80))),squeeze(nanmean(linear_maze0(j,:,lia3==0),3))];
                thetaseq3(i,startind:endind,phase)=thetaseq3(i,startind:endind,phase)+a;
             else
                 thetaseq3(i,:,phase)=nan;
             end
        end
        end
    end
    for i=1:size(thetaid,1)
        for phase=1:36
            thetafire(i,:,phase,1)=thetafire(i,:,phase,1)/seqn(i,phase);
            thetafire(i,:,phase,2)=thetafire(i,:,phase,2)/seqn(i,phase);
            thetaseq3(i,:,phase)=thetaseq3(i,:,phase)/seqn(i,phase);
            for h=1:3
                thetaseq(i,:,phase,h)=thetaseq(i,:,phase,h)/seqn(i,phase);
                thetaseq2(i,:,phase,h)=thetaseq2(i,:,phase,h)/seqn(i,phase);
            end
        end
    end
    lia=ismember(lfptime_trial(:,5),thetacycle2(:,13));
    lfp=[lfptime_trial(lia,5),ceil(reftheta(lia,4)/10),lfpz_trial(lia,1:7)];
    thetacycle_lfp=zeros(size(thetacycle2,1),7,36);nn=zeros(size(thetacycle2,1),36);
    for i=1:size(lfp,1)
        ind=find(thetacycle2(:,13)==lfp(i,1));
        thetacycle_lfp(ind,:,lfp(i,2))=squeeze(thetacycle_lfp(ind,:,lfp(i,2)))+lfp(i,3:9);
        nn(ind,lfp(i,2))=nn(ind,lfp(i,2))+1;
    end
    for h=1:7
        thetacycle_lfp(:,h,:)=squeeze(thetacycle_lfp(:,h,:))./nn;
    end
    cd(savedir);
    if history_dependent==1
        save('theta_trough_trough_2_v4','thetaseq3','thetacycle_lfp','thetafire','thetaseq','thetaseq2','thetacycle2','thetacycle','deseqall','seqn','-v7.3');%'thetaseqslope',
    else
        save('theta_trough_trough_2_noPositionTransition_v4','thetaseq3','thetacycle_lfp','thetafire','thetaseq','thetaseq2','thetacycle2','thetacycle','deseqall','seqn','-v7.3');
    end
    in
end

% below generate figures 
deposphase_dist=nan*ones(16,4,7,201,36);deposphase_dist_n=nan*ones(16,4,7,201,36);
deposphase_dist2=nan*ones(16,4,7,3,101,36);deposphase_dist2_n=nan*ones(16,4,7,3,101,36); 
nn_session=[];seqmean_session=[];seqmean_session2=[];firemean_session=[];lfpmean_session=[];
thetacycle_distance=nan(16,4,7,51);              % [n_cycles, h1(25), h2(25)]: histogram of per-cycle mean straight/maze
thetacycle_distance_deseq=nan(16,4,7,51);        % [n_deseq, h1(25), h2(25)]: histogram of per-deseqall straight/maze (one count per event)
thetacycle_distance_center = nan(16,6,30);       % Signed center distance from per-cycle means
thetacycle_distance_center_deseq = nan(16,6,30); % Signed center distance from per-deseqall events
prop_localremote_deseq = nan(16, 4);  % cols: [b1_local, b1_remote, b2_center, b2_reward] (v=1, deseqall-based)
nn_localremote_deseq   = nan(16, 2);  % cols: [n_deseq_b1v1, n_deseq_b2v1]
center_thr = 30;  % cm, decoded radial distance threshold for "center"
reward_thr = 70;  % cm, decoded radial distance threshold for "reward arm"
thetacycle_majority_cut=0.5;thetacycleN=nan(16,4); 
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    if history_dependent==1
        load('theta_trough_trough_2_v4','thetaseq3','thetaseq2','thetacycle2','thetafire','thetacycle_lfp','thetacycle', 'deseqall');
        load('ThetaCycle_Decode_Info_dHPC2.mat', 'linear_pos');
    else
        load('theta_trough_trough_2_noPositionTransition_v4','thetaseq3','thetaseq2','thetacycle2','thetafire','thetacycle_lfp','thetacycle', 'deseqall');
        load('ThetaCycle_Decode_Info_dHPC2_noPositionTransition.mat', 'linear_pos');
    end
    indt=thetacycle2(:,64)>=thetacycle_majority_cut;
    thetacycleN(in,:)=[size(thetacycle,1),size(thetacycle2,1),mean(indt),size(thetacycle2,1)/sum(thetacycle(:,79)==0 & thetacycle(:,62)>0)];
    overlap(:,:,in)=histcounts2(thetacycle2(:,26),thetacycle2(:,62),[-.5:8.5],[.5:4.5]);
    
    behavior_position=Position_Video_Set{in};
    ruler=behavior_position(:,1);template=thetacycle2(:,6);[outputindex,error]=match(template,ruler,0);
    thetacycle2(:,86)=behavior_position(outputindex,4);

    thetaseq3_pos=nan*ones(size(thetaseq3,1),36);
    for phase=1:36
        [M,I]=max(thetaseq3(:,:,phase),[],2);
        ind=M>0;
        thetaseq3_pos(ind,phase)=I(ind)-101;
    end
    
    % Calculate position of maximum for thetaseq2 (for each h=1:3)
    thetaseq2_pos=nan*ones(size(thetaseq2,1),36,3);
    for h=1:3
        for phase=1:36
            [M,I]=max(thetaseq2(:,:,phase,h),[],2);
            ind=M>0;
            thetaseq2_pos(ind,phase,h)=I(ind)-51; % thetaseq2 is 101 bins, center is bin 51
        end
    end
    
    % Distance 
    % Filter linear_pos/deseqall to current thetacycle2
    lia = ismember(deseqall(:,40), thetacycle2(:,21));
    deseqall_sub = deseqall(lia, :);
    linear_pos_sub = linear_pos(lia, :);

    % Ensure linear_pos has columns for distances
    if size(linear_pos_sub,1) == size(deseqall_sub,1)
        linear_pos_sub(:,8) = deseqall_sub(:,8); 
    end
    linear_pos_sub(:,9) = sum(linear_pos_sub(:,[2,4]),2); 
    indp = linear_pos_sub(:,5)==linear_pos_sub(:,6) | linear_pos_sub(:,5)==0 | linear_pos_sub(:,6)==0; 
    linear_pos_sub(indp,9) = linear_pos_sub(indp,8);
    
    % Calculate cycle metrics (deseqall-based: mean across deseqall events per cycle)
    % 90: Mean Straight Euclidean, 95: Mean Maze (via-center if different arms)
    [G, cycleID] = findgroups(deseqall_sub(:,40));
    mean_straight = splitapply(@nanmean, deseqall_sub(:,8), G);
    mean_maze     = splitapply(@nanmean, linear_pos_sub(:,9), G);

    [~, loc] = ismember(thetacycle2(:,21), cycleID);
    thetacycle2(:, [90, 95]) = nan;
    valid = loc > 0;
    thetacycle2(valid, 90) = mean_straight(loc(valid));
    thetacycle2(valid, 95) = mean_maze(loc(valid));

    % Refine Run In/Run Out by direction change
    % Load Position Data to get movement dynamics
    load('Position_Data_Maze.mat', 'Position_Data');
    [~,~,~,~,locdis_change] = calculate_location_movement(Position_Data);
        
    % Map timestamp to find direction change for each cycle
    ruler = Position_Data(:,1); template = thetacycle2(:,6); 
    [outputindex, ~] = match(template, ruler, 0);
    dir_change = locdis_change(outputindex); 
    refined_behav = thetacycle2(:,62);
        
    % In (3): Expect change < 0 (Approaching Center/0)
    % If change > 0, set to 0 (unlabeled)
    refined_behav(refined_behav == 3 & dir_change > 0) = 0;
        
    % Out (4): Expect change > 0 (Leaving Center/0)
    % If change < 0, set to 0 (unlabeled)
    refined_behav(refined_behav == 4 & dir_change < 0) = 0;
    thetacycle2(:, 97) = refined_behav;

    % Show percentage of thetacycle2 with valid coming_from_arm (col 80 > 0)
    n_valid_from = sum(thetacycle2(:,80) > 0);
    n_total = sum(thetacycle2(:,26)==0 & thetacycle2(:,97)==2 & indt);
    fprintf('Session %d: %.1f%% (%d/%d) have valid coming_from_arm (col 80)\n', in, 100*n_valid_from/n_total, n_valid_from, n_total);

    for b=1:4
        if b==2
            indb= thetacycle2(:,26)==0 & thetacycle2(:,97)==b;
        else
            indb= thetacycle2(:,26)>0 & thetacycle2(:,97)==b;
        end
        for v=1:7
            if v<=5
                indv=thetacycle2(:,86)==v;
            elseif v==6 
                if b==2
                    indv=thetacycle2(:,86)==6; % Center: running (no direction split)
                else
                    indv=thetacycle2(:,86)==6 & dir_change<0; % Reward Run inbound
                end
            elseif v==7 
                if b==2
                    indv=false(size(thetacycle2,1),1); % Center: nothing
                else
                    indv=thetacycle2(:,86)==6 & dir_change>0; % Reward Run outbound
                end
            end
            ind0= indv & indb & indt;
            nn_session(in,b,v)=sum(ind0);
            seqmean_session(in,b,v,:,:)=squeeze(nanmean(thetaseq3(ind0,:,:),1));
            for h=1:3
                seqmean_session2(in,b,v,h,:,:)=squeeze(nanmean(thetaseq2(ind0,:,:,h),1));
            end
            firemean_session(in,b,v,:,:,:)=squeeze(nanmean(thetafire(ind0,:,:,:),1));
            lfpmean_session(in,b,v,:,:)=squeeze(nanmean(thetacycle_lfp(ind0,:,:),1));
            for phase=1:36
                if sum(ind0)>0
                    a=histcounts(thetaseq3_pos(ind0,phase),[-100.5:1:100.5]);
                    deposphase_dist_n(in,b,v,:,phase)=a;
                    a=a/sum(a);
                    deposphase_dist(in,b,v,:,phase)=a;
                    deposphase(in,b,v,phase,1:2)=[mean(~isnan(thetaseq3_pos(ind0,phase))),nanstd(thetaseq3_pos(ind0,phase))];
                    
                    % Calculate deposphase_dist2 for thetaseq2 (for each h=1:3)
                    for h=1:3
                        a2=histcounts(thetaseq2_pos(ind0,phase,h),[-50.5:1:50.5]);
                        deposphase_dist2_n(in,b,v,h,:,phase)=a2;
                        a2=a2/sum(a2);
                        deposphase_dist2(in,b,v,h,:,phase)=a2;
                    end
                else
                    deposphase_dist_n(in,b,v,:,phase)=nan;
                    deposphase_dist(in,b,v,:,phase)=nan;
                    deposphase(in,b,v,phase,1:2)=nan;
                    deposphase_dist2_n(in,b,v,:,:,phase)=nan;
                    deposphase_dist2(in,b,v,:,:,phase)=nan;
                end
            end
             
            % Distance Metrics (per-cycle averaged: histogram of cycle-mean values)
            if sum(ind0) > 0
                h1 = histcounts(thetacycle2(ind0, 90), 0:10:250); % cycle-mean straight (col 90)
                h2 = histcounts(thetacycle2(ind0, 95), 0:10:250); % cycle-mean maze     (col 95)
                thetacycle_distance(in, b, v, :) = [sum(ind0), h1/sum(ind0), h2/sum(ind0)];

                % Signed center distance (Center b=2 only): sign by per-cycle decoded arm (col 63) vs coming-from arm
                if b == 2 && v <= 6
                    decoded_arm_calc = thetacycle2(ind0, 63);
                    coming_from_arm  = thetacycle2(ind0, 80);
                    d_val            = thetacycle2(ind0, 95);

                    is_from = (decoded_arm_calc == coming_from_arm) & (coming_from_arm > 0);
                    d_signed = d_val;
                    d_signed(is_from) = -d_signed(is_from);
                    d_signed = d_signed(coming_from_arm > 0);

                    h_center = histcounts(d_signed, -150:10:150);
                    if sum(h_center) > 0
                        thetacycle_distance_center(in, v, :) = h_center / sum(h_center);
                    end
                end
            end

            % Distance Metrics (deseqall-based: direct per-event histograms, one count per deseqall)
            selected_cyc_ids = thetacycle2(ind0, 21);
            lia_d = ismember(deseqall_sub(:, 40), selected_cyc_ids);
            n_d = sum(lia_d);
            if n_d > 0
                h1_d = histcounts(deseqall_sub(lia_d, 8),     0:10:250); % per-deseqall straight (deseqall col 8)
                h2_d = histcounts(linear_pos_sub(lia_d, 9),   0:10:250); % per-deseqall maze     (linear_pos col 9)
                thetacycle_distance_deseq(in, b, v, :) = [n_d, h1_d/n_d, h2_d/n_d];

                % Signed center distance (Center b=2 only): per-deseqall decoded arm (linear_pos col 6) vs cycle's coming-from arm
                if b == 2 && v <= 6
                    d_val_d       = linear_pos_sub(lia_d, 9);
                    decoded_arm_d = linear_pos_sub(lia_d, 6);  % 0 = center, 1-8 = arms
                    [~, cyc_loc]  = ismember(deseqall_sub(lia_d, 40), thetacycle2(:, 21));
                    coming_from_d = nan(size(d_val_d));
                    valid_cyc     = cyc_loc > 0;
                    coming_from_d(valid_cyc) = thetacycle2(cyc_loc(valid_cyc), 80);

                    is_from = (decoded_arm_d == coming_from_d) & (coming_from_d > 0);
                    d_signed = d_val_d;
                    d_signed(is_from) = -d_signed(is_from);
                    d_signed = d_signed(coming_from_d > 0);

                    h_center_d = histcounts(d_signed, -150:10:150);
                    if sum(h_center_d) > 0
                        thetacycle_distance_center_deseq(in, v, :) = h_center_d / sum(h_center_d);
                    end
                end

                % Local/remote proportions for immobility (deseqall-based, per-event counts)
                if v == 1
                    r_d           = linear_pos_sub(lia_d, 4);
                    decoded_arm_d_v1 = linear_pos_sub(lia_d, 6);

                    if b == 1
                        % Map each event to its cycle's current arm (col 26)
                        [~, cyc_loc_v1] = ismember(deseqall_sub(lia_d, 40), thetacycle2(:, 21));
                        cur_arm_d = nan(size(decoded_arm_d_v1));
                        valid_cyc_v1 = cyc_loc_v1 > 0;
                        cur_arm_d(valid_cyc_v1) = thetacycle2(cyc_loc_v1(valid_cyc_v1), 26);

                        is_local  = (decoded_arm_d_v1 == cur_arm_d) & (r_d >= reward_thr);
                        is_remote = (decoded_arm_d_v1 ~= cur_arm_d) & (decoded_arm_d_v1 > 0) & (r_d >= reward_thr);

                        prop_localremote_deseq(in, 1) = sum(is_local)  / n_d;
                        prop_localremote_deseq(in, 2) = sum(is_remote) / n_d;
                        nn_localremote_deseq(in, 1)   = n_d;

                    elseif b == 2
                        is_center_dec = r_d <= center_thr;
                        is_reward_dec = r_d >= reward_thr;

                        prop_localremote_deseq(in, 3) = sum(is_center_dec) / n_d;
                        prop_localremote_deseq(in, 4) = sum(is_reward_dec) / n_d;
                        nn_localremote_deseq(in, 2)   = n_d;
                    end
                end
            end
        end
    end
    in
end

bname={'reward ','center ','in ','out '};mname={'local ','remote '};
mean_seq_rep=[];mean_seq_rep2=[];original_smooth_sigma=2;
for in=1:16
    for b=1:4
        for v=1:7
            a1=imgaussfilt([squeeze(deposphase_dist(in,b,v,:,:)),squeeze(deposphase_dist(in,b,v,:,:)),squeeze(deposphase_dist(in,b,v,:,:))],original_smooth_sigma);
            a1=[a1(:,37:72),a1(:,37:72)];
            mean_seq_rep(in,b,v,1,:,:)=a1(:,1:36);
            a2=squeeze(seqmean_session(in,b,v,:,:));
            mean_seq_rep(in,b,v,2,:,:)=a2;
            mean_seq_rep(in,b,v,3,:,:)=a2./nansum(a2,1);
            a1n=imgaussfilt([squeeze(deposphase_dist_n(in,b,v,:,:)),squeeze(deposphase_dist_n(in,b,v,:,:)),squeeze(deposphase_dist_n(in,b,v,:,:))],original_smooth_sigma);            
            mean_seq_rep(in,b,v,4,:,:)=a1n(:,37:72)/sum(sum(a1n(:,37:72),1),2);
            for h=1:3
                % Generate mean_seq_rep2 from deposphase_dist2, mirroring mean_seq_rep approach
                a3=imgaussfilt([squeeze(deposphase_dist2(in,b,v,h,:,:)),squeeze(deposphase_dist2(in,b,v,h,:,:)),squeeze(deposphase_dist2(in,b,v,h,:,:))],original_smooth_sigma);
                mean_seq_rep2(in,b,v,h,:,:)=a3(:,37:72);
            end
        end
    end
end
cd(datadir);save(['Figure_3_2026_review_data_hd_',num2str(history_dependent),'_v2'],'nn_session','firemean_session','lfpmean_session','seqmean_session','seqmean_session2',...
        'deposphase','deposphase_dist','deposphase_dist_n','deposphase_dist2','deposphase_dist2_n','thetacycle_distance','thetacycle_distance_deseq','thetacycle_majority_cut','mean_seq_rep',...
        'mean_seq_rep2','thetacycle_distance_center','thetacycle_distance_center_deseq','prop_localremote_deseq','nn_localremote_deseq','center_thr','reward_thr','thetacycleN','original_smooth_sigma','-v7.3');
end
%-------------------------------------------------------------------------------------------------------------------------------
%-------------------------------------------------------------------------------------------------------------------------------
%% below for theta sequence quantification
clear all; close all;
paths = setup_paths();

%% Section 1: Setup
homedir = paths.session_index_dir;
cd(homedir); load('SessionSet16');
datadir = paths.processed_data_dir;
cd(datadir);

for history_dependent = 0:1
smooth_sigma = 0;
mean_seq_type = 1; % 1=smoothed depo, 2=raw seq, 3=col-normalized seq, 4=smoothed rep N (norm)
col_indices = 1:36;
align_mode ='min';%'weighted_mean';  %  'weighted_mean' or 
use_group_alignment = 1;% 0 = individual, 1 = group (grand average)

% Unit conversion
cm_per_pos_bin  = 2;    % each position bin = 2 cm
deg_per_phase_bin = 10;  % = 10 degrees per phase bin

% Window definitions
windows_all = cell(4,1);
windows_all{1} = {[170:200], [125:155], [80:120]};  % Reward
windows_all{2} = {[138:168], [52:82],   [90:130]};  % Center
windows_all{3} = {[150:180], [115:145], [80:110]};  % Run In
windows_all{4} = {[150:180], [115:145], [80:110]};  % Run Out

bname = {'Reward', 'Center', 'Run In', 'Run Out'};

%% Section 2: Load Data
cd(datadir);
load(['Figure_3_2026_review_data_hd_',num2str(history_dependent),'_v2'], 'mean_seq_rep');
fprintf('Data loaded.\n');

% Pre-allocate result arrays
SESSION_QUAD_IDX           = nan(16, 4, 7, 3);
SESSION_QUAD_IDX_P         = nan(16, 4, 7, 3);
SESSION_SPEARMAN           = nan(16, 4, 7, 3);
SESSION_SPEARMAN_P         = nan(16, 4, 7, 3);
SESSION_LINESWEEP_SLOPE    = nan(16, 4, 7, 3);
SESSION_LINESWEEP_INTERCEPT= nan(16, 4, 7, 3);
SESSION_LINESWEEP_SEQSCORE = nan(16, 4, 7, 3);
SESSION_LINESWEEP_P        = nan(16, 4, 7, 3);
SESSION_WMEAN_POS_TRAJ     = nan(16, 4, 7, 3, 36);
SESSION_SEQLEN_MAXMIN_CM   = nan(16, 4, 7, 3);

% Initialize phase reference variables (computed in Section 3 if enabled)
indiv_wmean_all = nan(16, 4, 7, 3);
indiv_mins_all  = nan(16, 4, 7, 3);
group_wmean_all = cell(4, 1);
group_mins_all  = cell(4, 1);
for b = 1:4
    group_wmean_all{b} = nan(7, 3);
    group_mins_all{b} = nan(7, 3);
end

%% Section 3: Compute Phase References (Individual + Group)
indiv_wmean_all = nan(16, 4, 7, 3);
indiv_mins_all  = nan(16, 4, 7, 3);
group_wmean_all = cell(4, 1);
group_mins_all  = cell(4, 1);

% --- Individual session references ---
for in = 1:16
    for b = 1:4
        windows = windows_all{b};
        if b == 1, target_vs = 1:7;
        elseif b == 2, target_vs = 1:6;
        elseif b == 3, target_vs = 6;
        elseif b == 4, target_vs = 7;
        end

        for v = target_vs
            map_raw = squeeze(mean_seq_rep(in, b, v, mean_seq_type, :, :));
            map_raw(isnan(map_raw)) = 0;

            if smooth_sigma > 0
                map_padded = [map_raw, map_raw, map_raw];
                map_smooth = imgaussfilt(map_padded, smooth_sigma);
                map_raw = map_smooth(:, 37:72);
            end

            for w = 1:3
                win_idx = windows{w};
                submap = map_raw(win_idx, :);
                if max(nanmean(submap, 1)) <= 0, continue; end
                avg_prof = nanmean(submap, 1);
                indiv_wmean_all(in, b, v, w) = get_center_index(avg_prof, true, 1);

                % Individual min
                max_prof = max(submap, [], 1);
                tmp_prof = [max_prof, max_prof, max_prof];
                tmp_smooth = smoothdata(tmp_prof, 'gaussian', 2);
                max_prof_smooth = tmp_smooth(numel(max_prof)+1 : 2*numel(max_prof));
                [~, indiv_min_idx] = min(max_prof_smooth);
                indiv_mins_all(in, b, v, w) = indiv_min_idx;
            end
        end
    end
end

% --- Group references (grand average across all sessions) ---
for b = 1:4
    group_wmean = nan(7, 3);
    group_mins  = nan(7, 3);
    windows = windows_all{b};
    if b == 1, target_vs = 1:7;
    elseif b == 2, target_vs = 1:6;
    elseif b == 3, target_vs = 6;
    elseif b == 4, target_vs = 7;
    end
    for v = target_vs
        grand_map = squeeze(nanmean(mean_seq_rep(:, b, v, mean_seq_type, :, :), 1));
        for w = 1:3
            win_idx = windows{w};
            submap_g = grand_map(win_idx, :);
            avg_prof_g = nanmean(submap_g, 1);
            group_wmean(v, w) = get_center_index(avg_prof_g, true, 1);

            max_prof_g = max(submap_g, [], 1);
            tmp_prof = [max_prof_g, max_prof_g, max_prof_g];
            tmp_smooth = smoothdata(tmp_prof, 'gaussian', 2);
            max_prof_smooth = tmp_smooth(numel(max_prof_g)+1 : 2*numel(max_prof_g));
            [~, min_idx] = min(max_prof_smooth);
            group_mins(v, w) = min_idx;
        end
    end
    group_wmean_all{b} = group_wmean;
    group_mins_all{b}  = group_mins;
end
fprintf('All phase references computed (individual + group, wmean + min).\n');

%% Section 4: Aligned Quantification
% CircShift based on align_mode and use_group_alignment, whole sequence only.

shuffleN = 100;
tic;
for in = 1:16
    for b = 1:4
        windows = windows_all{b};
        if b == 1, target_vs = 1:7;
        elseif b == 2, target_vs = 1:6;
        elseif b == 3, target_vs = 6;
        elseif b == 4, target_vs = 7;
        end

        for v = target_vs
            map_raw = squeeze(mean_seq_rep(in, b, v, mean_seq_type, :, :));
            map_raw(isnan(map_raw)) = 0;

            if smooth_sigma > 0
                map_padded = [map_raw, map_raw, map_raw];
                map_smooth = imgaussfilt(map_padded, smooth_sigma);
                map_raw = map_smooth(:, 37:72);
            end

            for w = 1:3
                win_idx = windows{w};
                submap = map_raw(win_idx, :);
                if max(nanmean(submap, 1)) <= 0, continue; end

                % Determine alignment phase and target column
                [align_idx, target_col] = get_align_phase(align_mode, use_group_alignment, ...
                    in, b, v, w, indiv_wmean_all, indiv_mins_all, group_wmean_all, group_mins_all);
                if isnan(align_idx), continue; end

                shift_amt = target_col - round(align_idx);
                shifted_map = circshift(submap, shift_amt, 2);

                % Weighted mean position per phase bin (on full 36-bin map)
                [n_rows_full, n_cols_full] = size(shifted_map);
                pos_axis = (1:n_rows_full)';  % position bin indices
                wmean_traj = nan(1, n_cols_full);
                for ph = 1:n_cols_full
                    col_vals = shifted_map(:, ph);
                    col_vals(col_vals < 0) = 0;
                    if sum(col_vals) > 0
                        wmean_traj(ph) = sum(pos_axis .* col_vals) / sum(col_vals);
                    end
                end
                SESSION_WMEAN_POS_TRAJ(in, b, v, w, :) = wmean_traj;
                valid_traj = wmean_traj(~isnan(wmean_traj));
                if ~isempty(valid_traj)
                    SESSION_SEQLEN_MAXMIN_CM(in, b, v, w) = (max(valid_traj) - min(valid_traj)) * cm_per_pos_bin;
                end

                % Select phase range
                shifted_map = shifted_map(:, col_indices);
                [n_rows_s, n_cols_s] = size(shifted_map);

                % --- 1. Spearman correlation ---
                [~, max_lat] = max(shifted_map, [], 1);
                x_bins = (1:n_cols_s)';
                max_lat = max_lat(:);
                if length(max_lat) > 2 && var(max_lat) > 0
                    [rho_sp, pval_sp] = corr(x_bins, max_lat, 'Type', 'Spearman', 'Rows', 'complete');
                    SESSION_SPEARMAN(in, b, v, w) = rho_sp;
                    SESSION_SPEARMAN_P(in, b, v, w) = pval_sp;
                end

                % --- 2. Quadrant index (fixed half-split, col-normalized) ---
                % Col-normalize a separate copy for QI only
                shifted_map_qi = shifted_map;
                col_sums_qi = sum(shifted_map_qi, 1);
                col_sums_qi(col_sums_qi == 0) = 1;
                shifted_map_qi = shifted_map_qi ./ col_sums_qi;

                % Fixed phase split:
                half_phase = floor(n_cols_s / 2);  % = 18 for 36 cols

                % Position center: max of col 18 on col-norm map
                pos_profile_qi = shifted_map_qi(:, half_phase);
                pos_profile_qi(pos_profile_qi < 0) = 0;
                [~, cnt_row_qi] = max(pos_profile_qi);
                cnt_row_qi = max(2, min(n_rows_s - 1, cnt_row_qi));

                % Compute observed QI
                qi_obs = compute_qi_halfsplit(shifted_map_qi, half_phase, cnt_row_qi);
                SESSION_QUAD_IDX(in, b, v, w) = qi_obs;

                % --- 3. Line-sweep ---
                [ls_slope_obs, ls_int_obs, ls_score_obs] = linesweep_thetaseq(shifted_map, 2);

                % --- Shuffle for quad index + line-sweep ---
                qi_shuffle = nan(shuffleN, 1);
                score_shuffle_ls = nan(shuffleN, 1);
                sh_locs = randi(n_rows_s, shuffleN, n_cols_s);
                for sh = 1:shuffleN
                    map_sh_2d = shifted_map;
                    for ph = 1:n_cols_s
                        sh_amt = sh_locs(sh, ph);
                        map_sh_2d(:, ph) = map_sh_2d([sh_amt:n_rows_s, 1:sh_amt-1], ph);
                    end
                    % Shuffled line-sweep (unnormalized)
                    [~, ~, ls_sh_score] = linesweep_thetaseq(map_sh_2d, 2);
                    score_shuffle_ls(sh) = ls_sh_score;
                    % Shuffled quad index (col-normalize, relocate center)
                    cs_qi = sum(map_sh_2d, 1);
                    cs_qi(cs_qi == 0) = 1;
                    map_sh_qi = map_sh_2d ./ cs_qi;
                    % Relocate position center on shuffled map (col 18 alone)
                    sh_pos_prof = map_sh_qi(:, half_phase);
                    sh_pos_prof(sh_pos_prof < 0) = 0;
                    [~, sh_cnt_row] = max(sh_pos_prof);
                    sh_cnt_row = max(2, min(n_rows_s - 1, sh_cnt_row));
                    qi_shuffle(sh) = compute_qi_halfsplit(map_sh_qi, half_phase, sh_cnt_row);
                end

                SESSION_LINESWEEP_SLOPE(in, b, v, w)     = ls_slope_obs;
                SESSION_LINESWEEP_INTERCEPT(in, b, v, w) = ls_int_obs;
                SESSION_LINESWEEP_SEQSCORE(in, b, v, w)  = ls_score_obs;
                SESSION_LINESWEEP_P(in, b, v, w)         = mean(score_shuffle_ls >= ls_score_obs);
                % Two-tailed: is |observed QI| more extreme than shuffle?
                if ~isnan(qi_obs)
                    SESSION_QUAD_IDX_P(in, b, v, w) = mean(abs(qi_shuffle) >= abs(qi_obs));
                end
            end
        end
    end
    fprintf('Quantification: Session %d/%d done (%.1f s elapsed).\n', in, 16, toc);
end

%% Section 4b: Unit conversion (slopes to cm/theta cycle, sequence length)
phase_bins_per_cycle = 36;  % one full theta cycle = 36 phase bins
conversion_factor = cm_per_pos_bin * phase_bins_per_cycle;  % pos_bin/phase_bin -> cm/cycle

% Line-sweep slope: convert to cm/theta_cycle
SESSION_LINESWEEP_SLOPE_CM_CYCLE = SESSION_LINESWEEP_SLOPE * conversion_factor;
SESSION_LINESWEEP_SEQLEN_CM      = abs(SESSION_LINESWEEP_SLOPE_CM_CYCLE);

fprintf('Unit conversion: %.0f cm/pos_bin × %d bins/cycle = factor %d\n', ...
    cm_per_pos_bin, phase_bins_per_cycle, conversion_factor);

%% Section 4c: Save Results
cd(datadir);
save(['Figure_3_2026_review_data_ThetaSeq_Quant_hd', num2str(history_dependent),'_meanseqtype',num2str(mean_seq_type), '_v2.mat'], ...
    'SESSION_QUAD_IDX', 'SESSION_QUAD_IDX_P', 'SESSION_SPEARMAN', 'SESSION_SPEARMAN_P', ...
    'SESSION_LINESWEEP_SLOPE', 'SESSION_LINESWEEP_INTERCEPT', 'SESSION_LINESWEEP_SEQSCORE', 'SESSION_LINESWEEP_P', ...
    'SESSION_LINESWEEP_SLOPE_CM_CYCLE', 'SESSION_LINESWEEP_SEQLEN_CM', ...
    'SESSION_WMEAN_POS_TRAJ', 'SESSION_SEQLEN_MAXMIN_CM', ...
    'indiv_wmean_all', 'indiv_mins_all', 'group_wmean_all', 'group_mins_all', ...
    'cm_per_pos_bin', 'deg_per_phase_bin', ...
    'windows_all', 'history_dependent', 'smooth_sigma',  'col_indices', '-v7.3');
fprintf('Quantification results saved. Total time: %.1f s\n', toc);
end
%-------------------------------------------------------------------------------------------------------------------------------
%% ===== LOCAL FUNCTIONS =====

function [align_idx, target_col] = get_align_phase(align_mode, use_group, ...
        in, b, v, w, indiv_wmean, indiv_mins, group_wmean, group_mins)
    % Returns the phase index to align and the target column.
    % weighted_mean -> target col 18; min -> target col 36
    if strcmp(align_mode, 'min')
        target_col = 36;
        if use_group
            align_idx = group_mins{b}(v, w);
        else
            align_idx = indiv_mins(in, b, v, w);
        end
    else  % weighted_mean
        target_col = 18;
        if use_group
            align_idx = group_wmean{b}(v, w);
        else
            align_idx = indiv_wmean(in, b, v, w);
        end
    end
end

function idx = get_center_index(profile, is_circular, use_weighted, bin_angles_rad)
    % bin_angles_rad (optional): actual radian angle of each bin.
    %   If omitted, assumes len bins span the full 2*pi circle evenly.
    [~, max_idx] = max(profile);
    if ~use_weighted, idx = max_idx; return; end
    weights = profile; weights(weights<0) = 0;
    if sum(weights) == 0, idx = max_idx; return; end
    len = length(profile);
    if is_circular
        if nargin >= 4 && ~isempty(bin_angles_rad)
            x_rad = bin_angles_rad(:);
        else
            x_rad = ((1:len)-0.5)' * (2*pi/len);
        end
        weights = weights(:);
        R = sum(weights .* exp(1i * x_rad));
        mean_ang = angle(R);
        if mean_ang < 0, mean_ang = mean_ang + 2*pi; end
        if nargin >= 4 && ~isempty(bin_angles_rad)
            % Find nearest bin by circular distance
            ang_dist = abs(angle(exp(1i * (x_rad - mean_ang))));
            [~, idx] = min(ang_dist);
        else
            idx = round(mean_ang / (2*pi) * len);
        end
    else
        pos = (1:len)';
        weights = weights(:);
        idx = round(sum(pos .* weights) / sum(weights));
    end
    if idx < 1, idx = 1; end
    if idx > len, idx = len; end
end

function [best_slope, best_intercept, best_seqscore] = linesweep_thetaseq(map, disspan)
    [n_rows, n_cols] = size(map);
    map(isnan(map)) = 0;
    cs = [zeros(1, n_cols); cumsum(map, 1)];
    best_seqscore = -Inf;
    best_r1 = 1; best_r2 = 1;
    phase_frac = ((1:n_cols) - 1) / max(1, n_cols - 1);
    for r1 = 1:n_rows
        for r2 = 1:n_rows
            pos_line = round(r1 + (r2 - r1) * phase_frac);
            lo = max(1, pos_line - disspan);
            hi = min(n_rows, pos_line + disspan);
            hi_idx = (hi + 1) + (0:n_cols-1) * (n_rows + 1);
            lo_idx = lo       + (0:n_cols-1) * (n_rows + 1);
            range_sum = cs(hi_idx) - cs(lo_idx);
            range_len = hi - lo + 1;
            line_mean = mean(range_sum ./ range_len);
            if line_mean > best_seqscore
                best_seqscore = line_mean;
                best_r1 = r1;
                best_r2 = r2;
            end
        end
    end
    best_slope = (best_r2 - best_r1) / max(1, n_cols - 1);
    best_intercept = best_r1 - best_slope;
end

function qi = compute_qi_halfsplit(map, half_phase, cnt_row)
    % Quad index with fixed half-split: left = 1:(half_phase-1),
    % right = (half_phase+1):end. Center column (half_phase) excluded.
    % Symmetric position rows (excl center row), sum pooling.
    [n_rows, n_cols] = size(map);

    % Phase: exclude center column (half_phase)
    left_cols  = 1:(half_phase - 1);
    right_cols = (half_phase + 1):n_cols;

    % Position: symmetric +/-half_pos excluding center row
    half_pos = min(cnt_row - 1, n_rows - cnt_row);
    if half_pos < 1
        qi = NaN; return;
    end
    bottom_rows    = (cnt_row - half_pos):(cnt_row - 1);
    top_rows = (cnt_row + 1):(cnt_row + half_pos);

    Q1 = map(bottom_rows, left_cols);
    Q2 = map(bottom_rows, right_cols);
    Q3 = map(top_rows, left_cols);
    Q4 = map(top_rows, right_cols);

    % Sum pooling (phase halves may differ in column count)
    m_pos = sum([Q1(:); Q4(:)]);
    m_neg = sum([Q2(:); Q3(:)]);
    if (m_pos + m_neg) > 0
        qi = (m_pos - m_neg) / (m_pos + m_neg);
    else
        qi = NaN;
    end
end
