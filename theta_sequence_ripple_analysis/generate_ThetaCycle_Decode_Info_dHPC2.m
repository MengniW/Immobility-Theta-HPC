function generate_ThetaCycle_Decode_Info_dHPC2(in)
% generate_ThetaCycle_Decode_Info_dHPC2(in)
% -----------------------------------------------------------------------------
% Theta-sequence data for session `in` (index in SessionSet16), history-dependent
% decoder. Cuts theta cycles, links each decoding window to maze position, arm visit
% and ripple state, and builds the decoded-position representation per theta cycle
% used by theta_sequence_analysis (Figures 2 and 3, Supplementary Fig. 7). The
% memoryless version is generate_ThetaCycle_Decode_Info_dHPC2_noPositionTransition.
%
% Inputs (per session): Analyze_Theta_Cycle_Broad (from analyze_thetacycle),
%   Position_Data_Maze, Arm_Visit_Confirmed, sorted_spike_decoding_8arm_dHPC (from
%   spike_decoding_two_methods), InOutBound_Behavior_Analysis, Ripple_Events_PAPER5,
%   SessionSet16.
% Output: ThetaCycle_Decode_Info_dHPC2.mat in the session folder (deseqall,
%   linear_maze, linear_pos, pksets, pksets_m, inter_run, trialset, thetacycle,
%   thetacycle_depos_dist, thetacycle_depos_mean, maze1d).
% Requires: Statistics, Image Processing and Signal Processing toolboxes.
% -----------------------------------------------------------------------------
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
savedir=SessionSet16{in};min_dewinN=14;
cd(savedir);
load('Analyze_Theta_Cycle_Broad','thetacycle','reftheta','lfptime_trial');
load('Position_Data_Maze.mat');
load('Arm_Visit_Confirmed.mat', 'includetrials');
load('sorted_spike_decoding_8arm_dHPC.mat','deseqall','dedataall','maze1d');
load('InOutBound_Behavior_Analysis.mat','pksets','inter_run','pos_behave_marker');
load('Ripple_Events_PAPER5.mat','ripples');
ind=ripples(:,10)<=10 & ripples(:,2)-ripples(:,1)>0.035 ;
ripples=ripples(ind,:);

%  below combine pksets with conjunctions
for i=1:size(pksets,1)-1
    if pksets(i,1)==pksets(i+1,1) & pksets(i,9)>30 & pksets(i,2)==pksets(i+1,2)
        if pksets(i,7)>=0
            if pksets(i,7)==round(pksets(i,7))
                pksets(i,7)=pksets(i,7)+0.1;
                pksets(i+1,7)=pksets(i,7)+0.1;
            else
                pksets(i+1,7)=pksets(i,7)+0.1;
            end
        else
            if pksets(i,7)==round(pksets(i,7))
                pksets(i,7)=pksets(i,7)-0.1;
                pksets(i+1,7)=pksets(i,7)-0.1;
            else
                pksets(i+1,7)=pksets(i,7)-0.1;
            end
        end
    end
end
trialset=unique(pksets(:,1));trialset=trialset(:);
for trial=1:size(trialset,1)
    trialid=trialset(trial,1);
    id=find(includetrials(:,1)==trialid);
    if ~isempty(id)
        trialset(trial,2:3)=includetrials(id,[3,5]);
    end
    pk=pksets(pksets(:,1)==trialid,:);
    trialset(trial,4:5)=[round(max(pk(:,7))),sum(pk(:,7)<=-4)];
end
trialset(:,6)=0;
ind=trialset(:,4)==8 & trialset(:,5)==0;
trialset(ind,6)=1;

% 1. prepare data
ruler=lfptime_trial(:,1);template=deseqall(:,1);[outputindex,error]=match(template,ruler,0);
deseqall(:,27)=reftheta(outputindex,4);figure;histogram(error);
deseqall(:,42)=outputindex;
ruler=Position_Data(:,1);template=deseqall(:,1);[outputindex,error]=match(template,ruler,0);
deseqall(:,28:30)=[pos_behave_marker(outputindex,:),outputindex];
deseqall0=deseqall;
trialfull=unique(deseqall(:,14));
if length(trialfull)~=length(dedataall)
    disp(['Error dedata size : ',num2str(in)]);
end
linear_maze=[];linear_pos=[];deseqall=[];
for i=1:length(dedataall)
    dedata=dedataall{i};
    deseq=deseqall0(deseqall0(:,14)==trialfull(i),:);
    ind= deseq(:,28)~=-100 & deseq(:,29)~=-100 ;
    if sum(ind)>0
        deseq=deseq(ind,:);
        dedata=dedata(:,ind);
        [linear_maze1,linear_pos1]=linearize_8arm(dedata',maze1d,deseq(:,[1,4,5]));
        linear_maze=cat(1,linear_maze,linear_maze1);
        linear_pos=[linear_pos;linear_pos1];
        deseqall=[deseqall;deseq];
    end
end
clear dedataall
linear_pos(:,[2,4])=linear_pos(:,[2,4])*2; % in cm
linear_pos(:,7)=1; % local encoding
indremote=linear_pos(:,5)~=linear_pos(:,6);
linear_pos(indremote,7)=2; % remote encoding
deseqall(:,31)=linear_pos(:,2);% rat distance to center
deseqall(:,32:36)=0;
for k=1:2
    indk=ripples(:,6)==k;
    ruler=ripples(indk,3);template=deseqall(:,1);[outputindex,error]=match(template,ruler,0);
    deseqall(:,31+k)=error;
end
if 0   % dentate-spike timing, cols 34:36 (not used)
for k=1:3
    indk=dspeaks_d_trial(:,6)==k;
    ruler=dspeaks_d_trial(indk,3);template=deseqall(:,1);[outputindex,error]=match(template,ruler,0);
    deseqall(:,33+k)=error;
end
end
deseqall(:,37)=pksets(deseqall(:,29),7);% current visit ID
ind=abs(deseqall(:,28))==0.5;
deseqall(ind,37)=inter_run(deseqall(ind,29),4);

% below merge pksets
pksets_m=pksets;
pksets_m(:,42:43)=0;
indmerge=find(pksets(:,7)-round(pksets(:,7))~=0); % pk id
indmerge(:,2)=pksets(indmerge(:,1),1); % trial id
indmerge(:,3)=pksets(indmerge(:,1),7); % visit id
indmerge(:,4)=0;
for i=1:size(indmerge,1)
    if indmerge(i,4)==0
        ind=(indmerge(:,2)==indmerge(i,2) & round(indmerge(:,3))==round(indmerge(i,3)));
        indmerge(ind,4)=1;
        pkids=indmerge(ind,1);
        pksets_m(pkids(2:end),:)=0;
        pksets_m(pkids(1),42)=length(pkids);
    end
end
indinclu=pksets_m(:,1)>0 & (~( pksets_m(:,7)>-4 & pksets_m(:,7)<=0 ));
pksets_m=pksets_m(indinclu,:);
pksets_m(1:end-1,43)=pksets_m(2:end,7); % next visit id
label=pksets_m(1:end-1,1)-pksets_m(2:end,1);label(end+1)=1;
ind=label~=0;
pksets_m(ind,43)=0; % no next arm
pksets_m(:,7)=round(pksets_m(:,7));
deseqall(:,38:39)=0;% decoded visit id | trial correct/error
deseqposindex=deseqall(:,30);
for trial=1:size(trialset,1)
    trialid=trialset(trial,1);
    indtrial=Position_Data(deseqposindex,4)==trialid;
    pk=round(pksets_m(pksets_m(:,1)==trialid,[2,7]));
    deseqall(indtrial,39)=trialset(trial,6);
    if trialset(trial,6)==1 % correct trials
        [~,I]=sort(pk(:,1));pk=pk(I,:);
        pkind=[1;diff(pk(:,1))]==1;pk=pk(pkind,:);
        if size(pk,1)~=8
            disp(['Error in pk size!']);
        else
            deseqall(indtrial,38)=pk(linear_pos(indtrial,3),2);% decoded visit id
        end
    else % error trials
        for i=1:8
            ind=linear_pos(:,3)==i & indtrial;
            visit=unique(pk(pk(:,1)==i,2));
            if isempty(visit) % skipped visit
                deseqall(ind,38)=nan;
            elseif length(visit)==1 % correct visit
                deseqall(ind,38)=visit;
            elseif length(visit)>1 % error visit
                deseqall(ind,38)=0;
            end
        end
    end 
end
ind=linear_pos(:,6)==0;
deseqall(ind,38)=0;

despikez=zscore(deseqall(:,[6:7,19:26]),0,1);
lfpdt=1/625;
% below analyze theta seq associated with theta cycles
ind=thetacycle(:,4)>0 & thetacycle(:,3)<=0.2;
thetacycle=thetacycle(ind,:);
thetacycle(:,21:57)=0;
thetacycle(:,21)=[1:size(thetacycle,1)]; % thetacycle id
thetacycle(:,22)=reftheta(thetacycle(:,1),1)-0.5*lfpdt; % start time
thetacycle(:,23)=reftheta(thetacycle(:,2),1)+0.5*lfpdt; % end time
ruler=deseqall(:,1);template=thetacycle(:,6);[outputindex,error]=match(template,ruler,0);
thetacycle(:,26:28)=[linear_pos(outputindex,[5,2]),deseqall(outputindex,37)]; % current arm | distance to center | current visit id
thetacycle_depos_dist=nan*ones(size(thetacycle,1),3,9);thetacycle_depos_mean=nan*ones(size(thetacycle,1),17);
deseqall(:,40:41)=0;
for i=1:size(thetacycle,1)
    ind= deseqall(:,42)>=thetacycle(i,1) & deseqall(:,42)<=thetacycle(i,2) ; 
    %ind= deseqall(:,1)>=thetacycle(i,22) & deseqall(:,1)<thetacycle(i,23) ; % [ )
    thetacycle(i,24)=sum(ind); % N decode win
    if sum(ind)>0
        deseqall(ind,40)=i; % belong to thetacycle id
        deseqall(ind,41)=deseqall(ind,41)+1; % belong to num of thetacycles
        thetacycle_depos_dist(i,1,:)=histcounts(linear_pos(ind,6),[-0.5:8.5]); % decoded arm
        thetacycle_depos_dist(i,2,:)=histcounts(deseqall(ind,38),[-0.5:8.5]); % decoded visit id
        thetacycle_depos_dist(i,3,:)=histcounts(linear_pos(ind,4),[0:10:80,100]); % decoded distance to center
        thetacycle_depos_mean(i,17)=squeeze(nanmean(nanmean(nanmean(linear_maze(ind,1:15,:),1),2),3));
        thetacycle_depos_mean(i,1:8)=squeeze(nanmean(nanmean(linear_maze(ind,16:30,:),1),2));
        thetacycle_depos_mean(i,9:16)=squeeze(nanmean(nanmean(linear_maze(ind,31:50,:),1),2));
        thetacycle(i,25)=mean(linear_pos(ind,7)==2); % remote encoding percent
        thetacycle(i,29:38)=mean(deseqall(ind,[6:7,19:26]),1);
        thetacycle(i,43:52)=mean(despikez(ind,:),1);
    end
    thetacycle(:,55:56)=0;
    thetacycle(:,55)=Position_Data(thetacycle(:,9),4);
    lia=ismember(thetacycle(:,55),trialset(trialset(:,6)==1,1));
    thetacycle(lia,56)=1;

    thetacycle(:,39)=0; % group
    ind=thetacycle(:,24)>=min_dewinN & thetacycle(:,10)<10 & thetacycle(:,27)>60;
    thetacycle(ind,39)=1; % reward pause
    ind=thetacycle(:,24)>=min_dewinN & thetacycle(:,10)>=10 & thetacycle(:,27)>60;
    thetacycle(ind,39)=2; % reward run
    
    ind=thetacycle(:,24)>=min_dewinN & thetacycle(:,10)<10 & thetacycle(:,27)<30;
    thetacycle(ind,39)=3; % inter pause
    ind=thetacycle(:,24)>=min_dewinN & thetacycle(:,10)>=10 & thetacycle(:,27)<30;
    thetacycle(ind,39)=4; % inter run
    
    ind=thetacycle(:,24)>=min_dewinN & thetacycle(:,10)<10 & thetacycle(:,27)>=30 & thetacycle(:,27)<=60 & thetacycle(:,11)<0;
    thetacycle(ind,39)=5; % in pause
    ind=thetacycle(:,24)>=min_dewinN & thetacycle(:,10)>=10 & thetacycle(:,27)>=30 & thetacycle(:,27)<=60 & thetacycle(:,11)<0;
    thetacycle(ind,39)=6; % in run

    ind=thetacycle(:,24)>=min_dewinN & thetacycle(:,10)<10 & thetacycle(:,27)>=30 & thetacycle(:,27)<=60 & thetacycle(:,11)>0;
    thetacycle(ind,39)=7; % out pause
    ind=thetacycle(:,24)>=min_dewinN & thetacycle(:,10)>=10 & thetacycle(:,27)>=30 & thetacycle(:,27)<=60 & thetacycle(:,11)>0;
    thetacycle(ind,39)=8; % out run
    
    thetacycle(:,40)=sum(thetacycle_depos_dist(:,1,:)>0,3); % encoded arm N
    a=squeeze(thetacycle_depos_dist(:,1,:));a=a./(sum(a,2)*ones(1,9));
    thetacycle(:,41)=sum(abs(a-1/9),2)*9/16;% concentration index [0 1]
    thetacycle(:,42)=in;
    thetacycle(:,57)=sum(squeeze(thetacycle_depos_dist(:,1,2:9))>0,2);
    thetacycle(:,58)=max(squeeze(thetacycle_depos_dist(:,1,:)),[],2)./thetacycle(:,24); % dominance index
end
cd(savedir);save('ThetaCycle_Decode_Info_dHPC2','deseqall','linear_maze','linear_pos','pksets','pksets_m','inter_run','trialset',...
    'thetacycle','thetacycle_depos_dist','maze1d','thetacycle_depos_mean','-v7.3');
disp(['Finish Session : ',num2str(in)]);