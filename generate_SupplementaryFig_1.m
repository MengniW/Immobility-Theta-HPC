function generate_SupplementaryFig_1(in2)
% -----------------------------------------------------------------------------
% Supplementary Fig. 1: slow-wave-sleep example for each session, with dorsal-layer
% LFP, CSD and running velocity.
%
% in2 (optional): session index to plot; default, all sessions with an example.
%
% Inputs (per session): HPC_Layer_Channel_LFP, CSD_LFP_Visualization,
%   Position_Data_Raw, SlowWaveSleep_Example (from figure_1_sleep_analysis), SessionSet16.
% Output: one figure per session; no Source Data.
% Requires: Image Processing, Signal Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
if nargin<1
    in2=[];
end
close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);
load('SessionSet16');
load('SlowWaveSleep_Example',"timeset");
puor=slanCM('PuOr');puor=puor(256:-1:1,:);
for in=1:16
    if timeset(in,1)>0 && ( isempty(in2) || in==in2 )
    savedir=SessionSet16{in};
    cd(savedir);
    %load('theta_delta_LFP_HPC.mat', 'lfptime');
    load('CSD_LFP_Visualization.mat', 'CSDall', 'channels');
    load('HPC_Layer_Channel_LFP.mat','LFP_HPC','lfptime','dHPC_layer7channel3');   % base dorsal channels
    load('Position_Data_Raw.mat');
    Position_Data_Raw(:,5)=vecnorm(Position_Data_Raw(:,2:3),2,2);
    Position_Data_Raw(1:end-1,6)=diff(Position_Data_Raw(:,5))/0.0335;

    dHPC_layer7channel3(:,4)=0;
    for i=1:7
        dHPC_layer7channel3(i,4)=find(channels(:,3)==dHPC_layer7channel3(i,2));
    end
    LFP_HPC=zscore(LFP_HPC,0,1);
    indsleep=lfptime(:,2)<0;
    lfptime_sleep=lfptime(indsleep,:);
    CSDall_sleep=CSDall(:,indsleep);
    lfp7=LFP_HPC(indsleep,1:7);

    factor=30;
    if in==10
        timeset(in,:)=[949.7 956.2];
    end
    indlfp= lfptime_sleep(:,1)>=timeset(in,1) & lfptime_sleep(:,1)<=timeset(in,2);
    indpos= Position_Data_Raw(:,1)>=timeset(in,1) & Position_Data_Raw(:,1)<=timeset(in,2);
    figure(in);subplot(5,1,[1,2]);        
    for j=1:7
        if j==1
            hold on;plot(lfptime_sleep(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'k');
        elseif j==4
            hold on;plot(lfptime_sleep(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'r');
        else
            hold on;plot(lfptime_sleep(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'k');
        end
    end
    hold on;plot(min(lfptime_sleep(indlfp,1))*[1 1],factor*[0 5]+dHPC_layer7channel3(3,2),'r');
    xlim([min(lfptime_sleep(indlfp,1)),max(lfptime_sleep(indlfp,1))]);title(num2str(in));
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));

    figure(in);subplot(5,1,[3,4]);
    a=imgaussfilt(CSDall_sleep(:,indlfp),1);
    imagesc(lfptime_sleep(indlfp,1),[channels(1,3) channels(end,3)],a);set(gca,'YDir','normal');
    caxis(0.15*[-1 1]);co=colorbar;caxis(0.7*max(abs(a(:)))*[-1 1]);co.Label.String = 'CSD value';
    xlabel('Time in Slow Wave Sleep (s)');xlim([min(lfptime_sleep(indlfp,1)),max(lfptime_sleep(indlfp,1))]);colormap(puor);
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
   
    figure(in);subplot(5,1,5);
    hold on;plot(Position_Data_Raw(indpos,1),Position_Data_Raw(indpos,6),'m-');ylabel('Velocity (cm/s)');
    %hold on;plot(posexample(:,1),vecnorm(posexample(:,2:3),2,2),'k-');ylim([0 100]);%yline(4,'r--');
    xlim([min(Position_Data_Raw(indpos,1)),max(Position_Data_Raw(indpos,1))]);yticks([]);
    xlabel('Time (s)');%legend('Velocity','Distance to Center');
    figure_title=['SupplementaryFig_1_sws_example',num2str(in),'_sync_layer'];save_figure(figure_title,12);
        
    end
end
