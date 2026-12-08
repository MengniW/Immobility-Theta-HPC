% generate_Figure_1f.m
% -----------------------------------------------------------------------------
% Figure 1f: slow-wave-sleep example in the sleep box (session in = 10): dorsal-layer
% LFP, CSD and velocity over a 6.5 s window (figure 1), and two sharp-wave ripples
% from that window (figure 2). The window is fixed here.
%
% Inputs: HPC_Layer_Channel_LFP, CSD_LFP_Visualization, Position_Data_Raw, SessionSet16.
% Output: two figures and Source Data (Figure_1f_lfp_csd, Figure_1f_position).
% Requires: Image Processing, Signal Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
in=10;
win=[949.7 956.2];              % published 6.5 s SWS window, session 10
swrtime=[951.44 953.1];         % SWR centers, absolute session time
timehalf=[0.1 0.2];             % half-width of each zoom
factor=30;

homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
savedir=SessionSet16{in};
cd(savedir);
load('CSD_LFP_Visualization.mat', 'CSDall', 'channels');
load('HPC_Layer_Channel_LFP.mat','LFP_HPC','lfptime','dHPC_layer7channel3');   % base dorsal channels
load('Position_Data_Raw.mat');
Position_Data_Raw(:,5)=vecnorm(Position_Data_Raw(:,2:3),2,2);
Position_Data_Raw(1:end-1,6)=diff(Position_Data_Raw(:,5))/0.0335;   % 29.85 Hz video frames

dHPC_layer7channel3(:,4)=0;
for i=1:7
    dHPC_layer7channel3(i,4)=find(channels(:,3)==dHPC_layer7channel3(i,2));
end
LFP_HPC=zscore(LFP_HPC,0,1);         % z-scored over the whole session, then sleep is selected
indsleep=lfptime(:,2)<0;             % sleep box
lfptime_sleep=lfptime(indsleep,:);
CSDall_sleep=CSDall(:,indsleep);
lfp7=LFP_HPC(indsleep,1:7);
puor=slanCM('PuOr');puor=puor(256:-1:1,:);

indlfp= lfptime_sleep(:,1)>=win(1) & lfptime_sleep(:,1)<=win(2);
indpos= Position_Data_Raw(:,1)>=win(1) & Position_Data_Raw(:,1)<=win(2);

%% ---- figure 1: the 6.5 s overview ----
% Dashed lines mark the two SWR windows shown in figure 2.
zoomcolor={[0 0.45 0.74],[0.20 0.62 0.17]};   % zoom 1 blue, zoom 2 green
figure(1);subplot(5,1,[1,2]);
for j=1:7
    if j==4
        hold on;plot(lfptime_sleep(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'r');
    else
        hold on;plot(lfptime_sleep(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'k');
    end
end
hold on;plot(min(lfptime_sleep(indlfp,1))*[1 1],factor*[0 5]+dHPC_layer7channel3(3,2),'r');
for k=1:2
    hold on;xline(swrtime(k)+timehalf(k)*[-1 1],'--','Color',zoomcolor{k},'LineWidth',1);
end
xlim([min(lfptime_sleep(indlfp,1)),max(lfptime_sleep(indlfp,1))]);title(num2str(in));
yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));

figure(1);subplot(5,1,[3,4]);
a=imgaussfilt(CSDall_sleep(:,indlfp),1);
imagesc(lfptime_sleep(indlfp,1),[channels(1,3) channels(end,3)],a);set(gca,'YDir','normal');
caxis(0.15*[-1 1]);co=colorbar;caxis(0.7*max(abs(a(:)))*[-1 1]);co.Label.String = 'CSD value';
xlabel('Time in Slow Wave Sleep (s)');xlim([min(lfptime_sleep(indlfp,1)),max(lfptime_sleep(indlfp,1))]);colormap(puor);
yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
for k=1:2
    hold on;xline(swrtime(k)+timehalf(k)*[-1 1],'--','Color',zoomcolor{k},'LineWidth',1);
end

figure(1);subplot(5,1,5);
hold on;plot(Position_Data_Raw(indpos,1),Position_Data_Raw(indpos,6),'m-');ylabel('Velocity (cm/s)');
xlim([min(Position_Data_Raw(indpos,1)),max(Position_Data_Raw(indpos,1))]);yticks([]);
xlabel('Time (s)');
save_figure('Figure_1f_sws_example',12);

%% ---- Source Data 1f ----------------------------------------------------
% One row per LFP sample in the 6.5 s window; in_swr_zoom1/2 flag the samples shown
% in the two SWR zooms. Velocity (video clock) is written to Figure_1f_position.
t_win = lfptime_sleep(indlfp,1);
csd_names = arrayfun(@(c) sprintf('CSD_ch%d', c), channels(:,3), 'UniformOutput', false)';
T1f = array2table([t_win, lfp7(indlfp,:), a'], ...
    'VariableNames', [{'time_s'}, strcat(hpc_layer_labels('tags'),'_LFPz'), csd_names]);
T1f.in_swr_zoom1 = double(abs(t_win-swrtime(1)) <= timehalf(1));
T1f.in_swr_zoom2 = double(abs(t_win-swrtime(2)) <= timehalf(2));
source_data_write('1f', T1f, 'lfp_csd');

% Velocity, on the video clock.
T1f_pos = table(Position_Data_Raw(indpos,1), Position_Data_Raw(indpos,6), ...
    'VariableNames', {'time_s','velocity_cm_s'});
source_data_write('1f', T1f_pos, 'position');

%% ---- figure 2: the two SWR zooms ----
% x-axis starts at 0 at the window start.
lfptime_sleep(:,1)=lfptime_sleep(:,1)-win(1);
swrtime_rel=swrtime-win(1);
for k=1:2
    indlfp=lfptime_sleep(:,1)>=swrtime_rel(k)-timehalf(k) & lfptime_sleep(:,1)<=swrtime_rel(k)+timehalf(k);
    figure(2);subplot(2,2,k);
    for j=1:7
        if j==4
            hold on;plot(lfptime_sleep(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'r');
        else
            hold on;plot(lfptime_sleep(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'k');
        end
    end
    hold on;plot(min(lfptime_sleep(indlfp,1))*[1 1],factor*[0 3]+dHPC_layer7channel3(3,2),'r');
    xlim([min(lfptime_sleep(indlfp,1)),max(lfptime_sleep(indlfp,1))]);
    % Title color matches the dashed lines in the overview.
    title(sprintf('SWR %d at %.2f s (session %d)', k, swrtime(k), in), 'Color', zoomcolor{k});
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));

    figure(2);subplot(2,2,k+2);
    a=imgaussfilt(CSDall_sleep(:,indlfp),1);
    imagesc(lfptime_sleep(indlfp,1),[channels(1,3) channels(end,3)],a);set(gca,'YDir','normal');
    caxis(0.17*[-1 1]);co=colorbar;co.Label.String = 'CSD value';
    xlabel('Time in Slow Wave Sleep (s)');xlim([min(lfptime_sleep(indlfp,1)),max(lfptime_sleep(indlfp,1))]);colormap(puor);
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
end
save_figure('Figure1_sws_swr_sync_layer',12);
