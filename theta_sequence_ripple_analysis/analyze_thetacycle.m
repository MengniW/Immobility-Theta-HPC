function analyze_thetacycle(in)
% -----------------------------------------------------------------------------
% analyze_thetacycle(in): theta cycles of session `in` (1-16). Identifies individual
% theta cycles from the DG oml LFP, tags each with position, velocity and run state,
% and computes cycle shape (asymmetry) and CSD sink and source at the DG oml and mml.
%
% Inputs (per session): Position_Data_Maze, HPC_Layer_Channel_LFP,
%   CSD_LFP_Visualization, InOutBound_Behavior_Analysis, theta_delta_LFP_HPC (from
%   figure_1_spectrum_HPC_layer_trial_sleep), SessionSet16.
% Output: Analyze_Theta_Cycle_Broad per session (thetacycle, propname, propset,
%   dHPC_layer7channel3, CSDall_trial, lfpz_trial, HPC_layer_name, reftheta,
%   lfptime_trial), used by the Figure 2-4 scripts and others.
% Requires: Signal Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
close all;set(0,'DefaultFigureColormap',feval('turbo'));%clear all;in=1
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
savedir=SessionSet16{in};
cd(savedir);
load('Position_Data_Maze.mat');
load('InOutBound_Behavior_Analysis.mat','pos_behave_marker');
load('theta_delta_LFP_HPC.mat', 'thetaphase', 'lfptime', 'thetapower');
load('HPC_Layer_Channel_LFP.mat', 'LFP_HPC','LFP_Frequency','dHPC_layer7channel3');
load('CSD_LFP_Visualization.mat', 'CSDall', 'channels');
dHPC_layer7channel3(:,4)=0;
for i=1:7
    dHPC_layer7channel3(i,4)=find(channels(:,3)==dHPC_layer7channel3(i,2));
end

% 0. define reftheta as from OML DG & identify individual theta cycles
filted=zscore(LFPfilt(LFP_HPC(:,4),LFP_Frequency));
phase=thetaphase(:,4)-180;phase=phase+(phase<0)*360; % make thetapeak as 180; trough as 0
reftheta=[lfptime(:,1),filted,zscore(thetapower(:,4)),phase];
indtrial=lfptime(:,2)>0;
reftheta=reftheta(indtrial,:);
lfpz_trial=zscore(LFP_HPC(indtrial,:),0,1);
lfptime_trial=lfptime(indtrial,:);
CSDall_trial=CSDall(:,indtrial);
reftheta(:,5)=CSDall_trial(dHPC_layer7channel3(5,4),:)';
reftheta(:,6)=CSDall_trial(dHPC_layer7channel3(5,4)+1,:)';
thetacycle=identify_thetacycles(reftheta);
thetacycle(:,17:20)=thetacycle(:,10:13);
ruler=Position_Data(:,1);template=thetacycle(:,6);[outputindex,error]=match(template,ruler,0);
thetacycle(:,9:12)=[outputindex,Position_Data(outputindex,5),pos_behave_marker(outputindex,:)];
ind=min(thetacycle(:,11:12),[],2)~=-100;
thetacycle=thetacycle(ind,:);
thetacycle(:,13)=[1:size(thetacycle,1)];
clear LFP_HPC thetapower thetaphase 
lfptime_trial(:,5)=0;
for i=1:size(thetacycle,1)
    ind=thetacycle(i,1):thetacycle(i,2);
    lfptime_trial(ind,5)=i;
end
thetacycle(:,14)=(thetacycle(:,5)-thetacycle(:,7)).*thetacycle(:,3); % descending half dur
ind=thetacycle(:,7)>thetacycle(:,5);
thetacycle(ind,14)=(1-thetacycle(ind,7)+thetacycle(ind,5)).*thetacycle(ind,3); % descending half dur;
thetacycle(:,15)=thetacycle(:,3)-thetacycle(:,14);% ascending half dur;
thetacycle(:,16)=thetacycle(:,14)./thetacycle(:,15); % descending/ascending

propset=[3,4,7,5,8,15,14,16:20,10];
propname={'Duration','Theta Power','Peak Percentile','Trough Percentile','Theta Prom','Ascending Half Dur',...
    'Descending Half Dur','Descend/Ascend','MML Sink','MML Sink Percentile','MML Source','MML Source Percentile','Velocity'};
HPC_layer_name=hpc_layer_labels('probe11');

cd(savedir);save('Analyze_Theta_Cycle_Broad','thetacycle',"propname",'propset',"dHPC_layer7channel3",'CSDall_trial',...
    'lfpz_trial','HPC_layer_name','reftheta','lfptime_trial','-v7.3');
disp(['Finish Session : ',num2str(in)]);
