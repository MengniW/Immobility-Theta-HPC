% generate_Figure_1d.m
% -----------------------------------------------------------------------------
% Figure 1d: immobile-theta example on the maze (session in = 10): dorsal-layer LFP,
% CSD, and velocity and distance to the center. timeset holds two candidate windows;
% the first is the published one.
%
% Inputs: HPC_Layer_Channel_LFP, CSD_LFP_Visualization, Position_Data_Maze, SessionSet16.
% Output: cache immobile_theta_lfp_example_<in>_sync_layer (built on first run), one
%   figure, and Source Data (Figure_1d_lfp_csd, Figure_1d_position).
% Requires: Image Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
in=10;timeset=[3663.8 3670.3;3656 3661];
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
if exist(fullfile(homedir,['immobile_theta_lfp_example_',num2str(in),'_sync_layer.mat']),'file')
    load(['immobile_theta_lfp_example_',num2str(in),'_sync_layer']);
else
    savedir=SessionSet16{in};
    cd(savedir);
    load('HPC_Layer_Channel_LFP.mat','LFP_HPC','lfptime','dHPC_layer7channel3');   % base dorsal channels
    load('CSD_LFP_Visualization.mat', 'CSDall', 'channels');
    load('Position_Data_Maze.mat');
    Position_Data(:,7)=vecnorm(Position_Data(:,2:3),2,2);
    dHPC_layer7channel3(:,4)=0;
    for i=1:7
        dHPC_layer7channel3(i,4)=find(channels(:,3)==dHPC_layer7channel3(i,2));
    end
    lfp7=zscore(LFP_HPC(:,1:7),0,1);
    for i=1:size(timeset,1)
        indlfp= lfptime(:,1)>=timeset(i,1) & lfptime(:,1)<=timeset(i,2);
        lfpexample=[lfptime(indlfp,1),lfp7(indlfp,:)];
        csdexample=CSDall(:,indlfp);
        indpos= Position_Data(:,1)>=timeset(i,1) & Position_Data(:,1)<=timeset(i,2) ;
        posexample=Position_Data(indpos,:);
        lfpexampleset{i}=lfpexample;
        csdexampleset{i}=csdexample;
        posexampleset{i}=posexample;
    end
    cd(homedir);save(['immobile_theta_lfp_example_',num2str(in),'_sync_layer'],'timeset',"lfpexampleset","csdexampleset",'posexampleset','channels','dHPC_layer7channel3','-v7.3');
end
puor=slanCM('PuOr');puor=puor(256:-1:1,:);factor=40;
for i=1%:size(timeset,1)
    lfpexample=lfpexampleset{i};
    csdexample=csdexampleset{i};
    posexample=posexampleset{i};
    % remove one point of outlier in dCA1
    indout=find(zscore(lfpexample(:,2))>5);
    lfpexample(indout,2)=nanmean(lfpexample([indout-1,indout+1],2),1);
    figure(i);subplot(5,1,[1,2]);
    for j=1:7
        if j==4
            hold on;plot(lfpexample(:,1),lfpexample(:,1+j)*factor+dHPC_layer7channel3(j,2),'r');
        elseif j==1
            hold on;plot(lfpexample(:,1),lfpexample(:,1+j)*factor+dHPC_layer7channel3(j,2),'k');
        else
            hold on;plot(lfpexample(:,1),lfpexample(:,1+j)*factor+dHPC_layer7channel3(j,2),'k');
        end
    end
    hold on;plot(lfpexample(1,1)*[1 1],factor*[0 3]+dHPC_layer7channel3(3,2),'r');
    xlim([min(lfpexample(:,1)),max(lfpexample(:,1))]);title(num2str(in));
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));

    figure(i);subplot(5,1,[3 4]);
    a=imgaussfilt(csdexample,1);
    imagesc(lfpexample(:,1),[channels(1,3) channels(end,3)],a);set(gca,'YDir','normal');
    caxis(0.10*[-1 1]);colorbar;caxis(0.7*max(abs(a(:)))*[-1 1]);
    xlim([min(lfpexample(:,1)),max(lfpexample(:,1))]);colormap(puor);
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));

    figure(i);subplot(5,1,5);
    hold on;plot(posexample(:,1),posexample(:,5),'m-');ylabel('Velocity (cm/s)');
    hold on;plot(posexample(:,1),vecnorm(posexample(:,2:3),2,2),'k-');ylim([0 100]);%yline(4,'r--');
    xlim([min(lfpexample(:,1)),max(lfpexample(:,1))]);xlabel('Time (s)');legend('Velocity','Distance to Center');

    figure_title='Figure_1d_immobile_theta_example';save_figure(figure_title,12);

    % ---- Source Data 1d ----------------------------------------------------
    % Two files, one per clock: LFP and CSD at 625 Hz, velocity and distance at the
    % video rate. LFP is z-scored per layer; CSD is the smoothed array that is plotted.
    csd_names = arrayfun(@(c) sprintf('CSD_ch%d', c), channels(:,3), 'UniformOutput', false)';
    T1d = array2table([lfpexample(:,1), lfpexample(:,2:8), a'], ...
        'VariableNames', [{'time_s'}, strcat(hpc_layer_labels('tags'),'_LFPz'), csd_names]);
    source_data_write('1d', T1d, 'lfp_csd');

    T1d_pos = table(posexample(:,1), posexample(:,5), vecnorm(posexample(:,2:3),2,2), ...
        'VariableNames', {'time_s','velocity_cm_s','distance_to_center_cm'});
    source_data_write('1d', T1d_pos, 'position');
end
