function generate_SupplementaryFig_6(in)
% generate_SupplementaryFig_6.m
% -----------------------------------------------------------------------------
% Supplementary Fig. 6: decoding example for session `in`: dorsal-layer LFP, CSD,
% decoded position on the linearized 8-arm maze with the rat's position, and the
% 2-D position trace. One fixed time window per session.
%
% Inputs (per session): CSD_LFP_Visualization, sorted_spike_decoding_8arm_dHPC,
%   Position_Data_Maze, InOutBound_Behavior_Analysis, ThetaCycle_Decode_Info_dHPC2.
% Output: cache decode_example_<in> (plus decode_example_local_10 for in = 10; both
%   are read by generate_Figure_3ac) and the figure.
% Requires: Image Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
timeset0=[];
if in==1
    timeset0=[4581.5 4585];%[10320 10328];[9579 9587];
elseif in==3
    timeset0=[11739.8 11745];%[6738 6743];%[6622 6625];%[9348 9354];
elseif in==4
    timeset0=[6622 6625];%[9348 9354];
elseif in==5
    timeset0=[11457.5 11462];
elseif in==8;
    timeset0=[9154.5 9159.5];
elseif in==10;
    timeset0=[6735.8 6738];
elseif in==12;
    timeset0=[8332.65 8335.65];
elseif in==13;
    timeset0=[10269.5 10274.5];
elseif in==15
    timeset0=[9978 9984];
elseif in==16;
    timeset0=[9631 9634];
end
% Published panels: in = 1, 3, 5, 8, 10, 12, 13, 16 (one session per rat).
if isempty(timeset0)
    error('generate_SupplementaryFig_6:noWindow', ...
        ['Session %d has no example window. Windows are defined for in = 1, 3, 4, 5, ' ...
         '8, 10, 12, 13, 15, 16; the published panels are 1, 3, 5, 8, 10, 12, 13, 16.'], in);
end

% For in = 12 the cache covers a wider window (used for the Figure 3c color scale).
timeset_cache=timeset0;
if in==12, timeset_cache=[8331 8336]; end

cachedir=setup_paths().processed_data_dir;   % cache folder
% For in = 10, decode_example_local_10 is also built (used for Figure 3a).
need_build = exist(fullfile(cachedir,['decode_example_',num2str(in),'.mat']),'file')~=2 || ...
    (in==10 && exist(fullfile(cachedir,'decode_example_local_10.mat'),'file')~=2);
if need_build

close all;
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
%for in=1:16
savedir=SessionSet16{in};
cd(savedir);
load('CSD_LFP_Visualization.mat');
load('sorted_spike_decoding_8arm_dHPC.mat','deseqall','dedataall','maze1d','WinAdvance');
load('Position_Data_Maze.mat');
load('InOutBound_Behavior_Analysis.mat','pksets','inter_run','pos_behave_marker');
load('ThetaCycle_Decode_Info_dHPC2.mat', 'thetacycle');
nn=6;factor=60;
lfp7=zscore(lfpcsd_ref_dHPC3,0,1);clear lfpcsd_ref_dHPC3
puor=slanCM('PuOr');puor=puor(256:-1:1,:);
 
trialset=unique(deseqall(:,14));
timeset=timeset_cache;
figure(in);
for t=1:size(timeset,1)
    start_time=timeset(t,1);
    end_time=timeset(t,2);
    indpos= Position_Data(:,1)>=start_time & Position_Data(:,1)<=end_time ;
    indlfp= lfptime(:,1)>=start_time & lfptime(:,1)<=end_time ;
    indtheta= thetacycle(:,22)>=start_time & thetacycle(:,23)<=end_time ;
    trialid=unique(Position_Data(indpos,4));
    ind=deseqall(:,14)==trialid;
    deseq=deseqall(ind,:);
    trial=find(trialset==trialid);
    dedata=dedataall{trial};
    inddecode= deseq(:,1)>=start_time & deseq(:,1)<=end_time ;
    pk=pksets(pksets(:,1)==trialid,:);
    armseq=pk(:,2);
    pkid=find(pksets(:,5)<=end_time,1,'last');

    % below for lfp data
    figure(in);subplot(8,11,[1:10,12:21]);
    for j=1:7
        if j==4
            hold on;plot(lfptime(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'r');
        else
            hold on;plot(lfptime(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'Color',[1 1 1]*0);
        end
    end
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
    ylabel('Depth on Probe');xlim([start_time end_time]);title(num2str(in));
    %xline(thetacycle(indtheta,22),'c--');xline(thetacycle(indtheta,23),'c--');

    % below for lfp csd data
    figure(in);a1=subplot(8,11,[1:10,12:21]+22);
    a=imgaussfilt(CSDall(:,indlfp),1);
    imagesc(lfptime(indlfp,1),[channels(1,3) channels(end,3)],a);set(gca,'YDir','normal');colormap(a1,puor);
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
    ylabel('Depth on Probe');xlim([start_time end_time]);xticks([]);colorbar;caxis(0.8*max(abs(a(:)))*[-1 1]);
    %xline(thetacycle(indtheta,22),'c--');xline(thetacycle(indtheta,23),'c--');

    % below for decode data
    deseq1=deseq(inddecode,[1,4,5]);
    dedata1=dedata(:,inddecode)';
    [linearized_maze,linear_pos]=linearize_8arm(dedata1,maze1d,deseq1);
    ind=linear_pos(:,2)>50;linear_pos(ind,2)=50;
    linear_maze=nanmean(linearized_maze(:,1:35,:),3)';linear_maze(16:end,:)=0;
    for j=1:8
        linear_maze=[linear_maze;linearized_maze(:,16:end,j)'];
    end
    a=-deseq1(1,1):WinAdvance:-start_time;a=-a(end:-1:1);
    deseqfull=[a(1):WinAdvance:end_time]';
    ruler=deseq1(:,1);template=deseqfull(:,1);[outputindex,match_err]=match(template,ruler,0);
    lia=abs(match_err)<WinAdvance/10;
    if sum(lia)~=size(deseq1,1)
        disp('Error deseqfull size!');
    else
        deseqfull(:,2)=lia;
    end
    linear_maze_full=nan*ones(315,size(deseqfull,1));
    linear_maze_full(:,lia)=linear_maze;
    linear_pos_full=nan*ones(size(deseqfull,1),6);
    linear_pos_full(lia,:)=linear_pos;
    ratpos_full=linear_pos_full(:,5)+(linear_pos_full(:,2)-15)/35-0.5;
    ind=linear_pos_full(:,5)==0;
    ratpos_full(ind)=linear_pos_full(ind)/35-0.5;

    figure(in);a1=subplot(8,11,[23:32,34:43,45:54,56:65]+22);pn=6;
    imagesc([deseqfull(1,1) deseqfull(end,1)],[-0.5 8.5],linear_maze_full);set(gca,'YDir','normal'); 
    hold on;plot(deseqfull(1:pn:end,1),ratpos_full(1:pn:end),'c.');ylabel('Arm #');yline(0.5:7.5,'w','LineWidth',2);colormap(a1,"hot");
    hold on;plot(Position_Data(indpos,1),Position_Data(indpos,5)*9/100-0.5,'m');colorbar;%yline(4*9/100-0.5,'m--');
    title(['Trial # , Visit #, Arm # : ',num2str([trialid,pksets(pkid,[7,2])])]);
    xlim([start_time end_time]);xlabel('Time (s)');
    %xline(thetacycle(indtheta,22),'c--');xline(thetacycle(indtheta,23),'c--');

    if 1
    figure(in);subplot(8,11,[2:4]*11+44);
    plot(Position_Data(indpos,2),Position_Data(indpos,3),'k.');
    xlim([-110 110]);ylim([-110 110]);title(num2str(armseq'));
    end
    figure_title=['decode_example_',num2str(in)];save_figure(figure_title,12);
    set(findall(gcf, 'Type', 'Line'),'LineWidth',2,'MarkerSize', 6);set(gcf,'color','w');set(findobj(gcf,'type','axes'),'FontSize',15);
end
lfpexample=[lfptime(indlfp,1),lfp7(indlfp,1:7)];
csdexample=CSDall(:,indlfp);
posexample=Position_Data(indpos,:);
thetacycle1=thetacycle(indtheta,:);
cd(cachedir);save(['decode_example_',num2str(in)],'lfpexample','csdexample','posexample','deseqfull','linear_maze_full','ratpos_full', ...
    'dHPC_layer7channel3','channels','armseq','trialid','pkid','pksets','timeset','thetacycle1');
if in==10
timeset=[3703.5 3706.5];
figure(in+1);
for t=1:size(timeset,1)
    start_time=timeset(t,1);
    end_time=timeset(t,2);
    indpos= Position_Data(:,1)>=start_time & Position_Data(:,1)<=end_time ;
    indlfp= lfptime(:,1)>=start_time & lfptime(:,1)<=end_time ;
    indtheta=thetacycle(:,22)>=start_time & thetacycle(:,23)<=end_time ;
    trialid=unique(Position_Data(indpos,4));
    ind=deseqall(:,14)==trialid;
    deseq=deseqall(ind,:);
    trial=find(trialset==trialid);
    dedata=dedataall{trial};
    inddecode= deseq(:,1)>=start_time & deseq(:,1)<=end_time ;
    pk=pksets(pksets(:,1)==trialid,:);
    armseq=pk(:,2);
    pkid=find(pksets(:,5)<=end_time,1,'last');

    % below for lfp data
    figure(in+1);subplot(8,11,[1:10,12:21]);
    for j=1:7
        if j==4
            hold on;plot(lfptime(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'r');
        else
            hold on;plot(lfptime(indlfp,1),lfp7(indlfp,j)*factor+dHPC_layer7channel3(j,2),'Color',[1 1 1]*0);
        end
    end
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
    ylabel('Depth on Probe');xlim([start_time end_time]);title(num2str(in));
    %xline(thetacycle(indtheta,22),'c--');xline(thetacycle(indtheta,23),'c--');

    % below for lfp csd data
    figure(in+1);a1=subplot(8,11,[1:10,12:21]+22);
    a=imgaussfilt(CSDall(:,indlfp),1);
    imagesc(lfptime(indlfp,1),[channels(1,3) channels(end,3)],a);set(gca,'YDir','normal');colormap(a1,puor);
    yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
    ylabel('Depth on Probe');xlim([start_time end_time]);xticks([]);colorbar;caxis(0.8*max(abs(a(:)))*[-1 1]);
    %xline(thetacycle(indtheta,22),'c--');xline(thetacycle(indtheta,23),'c--');

    % below for decode data
    deseq1=deseq(inddecode,[1,4,5]);
    dedata1=dedata(:,inddecode)';
    [linearized_maze,linear_pos]=linearize_8arm(dedata1,maze1d,deseq1);
    linear_maze=nanmean(linearized_maze(:,1:35,:),3)';linear_maze(16:end,:)=0;
    for j=1:8
        linear_maze=[linear_maze;linearized_maze(:,16:end,j)'];
    end
    a=-deseq1(1,1):WinAdvance:-start_time;a=-a(end:-1:1);
    deseqfull=[a(1):WinAdvance:end_time]';
    ruler=deseq1(:,1);template=deseqfull(:,1);[outputindex,match_err]=match(template,ruler,0);
    lia=abs(match_err)<WinAdvance/10;
    if sum(lia)~=size(deseq1,1)
        disp('Error deseqfull size!');
    else
        deseqfull(:,2)=lia;
    end
    linear_maze_full=nan*ones(315,size(deseqfull,1));
    linear_maze_full(:,lia)=linear_maze;
    linear_pos_full=nan*ones(size(deseqfull,1),6);
    linear_pos_full(lia,:)=linear_pos;
    ratpos_full=linear_pos_full(:,5)+(linear_pos_full(:,2)-15)/35-0.5;
    ind=linear_pos_full(:,5)==0;
    ratpos_full(ind)=linear_pos_full(ind)/35-0.5;

    figure(in+1);a1=subplot(8,11,[23:32,34:43,45:54,56:65]+22);%pn=4;
    imagesc([deseqfull(1,1) deseqfull(end,1)],[-0.5 8.5],linear_maze_full);set(gca,'YDir','normal'); 
    hold on;plot(deseqfull(1:pn:end,1),ratpos_full(1:pn:end),'c.');ylabel('Arm #');yline(0.5:7.5,'w','LineWidth',2);colormap(a1,"hot");
    hold on;plot(Position_Data(indpos,1),Position_Data(indpos,5)*9/100-0.5,'m');colorbar;%yline(4*9/100-0.5,'m--');
    title(['Trial # , Visit #, Arm # : ',num2str([trialid,pksets(pkid,[7,2])])]);
    xlim([start_time end_time]);xlabel('Time (s)');
    %xline(thetacycle(indtheta,22),'c--');xline(thetacycle(indtheta,23),'c--');

    if 1
    figure(in+1);subplot(8,11,[2:4]*11+44);
    plot(Position_Data(indpos,2),Position_Data(indpos,3),'k.');
    xlim([-110 110]);ylim([-110 110]);title(num2str(armseq'));
    end
    figure_title=['decode_example_local_',num2str(in)];save_figure(figure_title,12);
    set(findall(gcf, 'Type', 'Line'),'LineWidth',2,'MarkerSize', 6);set(gcf,'color','w');set(findobj(gcf,'type','axes'),'FontSize',15);
end
lfpexample=[lfptime(indlfp,1),lfp7(indlfp,1:7)];
csdexample=CSDall(:,indlfp);
posexample=Position_Data(indpos,:);
thetacycle1=thetacycle(indtheta,:);
cd(cachedir);save(['decode_example_local_',num2str(in)],'lfpexample','csdexample','posexample','deseqfull','linear_maze_full','ratpos_full', ...
    'dHPC_layer7channel3','channels','armseq','trialid','pkid','pksets','timeset','thetacycle1');
end

end

draw_supplementaryfig_6(in,timeset0,cachedir);

end


function draw_supplementaryfig_6(in,timeset0,cachedir)
%DRAW_SUPPLEMENTARYFIG_6 Draw the panel for one session from decode_example_<in>.
cd(cachedir);
load(['decode_example_',num2str(in)]);
puor=slanCM('PuOr');puor=puor(256:-1:1,:);
factor=90+60*(in==16)-30*(in==12);nn=6;t=1;
start_time=timeset0(t,1);
end_time=timeset0(t,2);

keep_lfp=lfpexample(:,1)>=start_time & lfpexample(:,1)<=end_time;
lfpexample=lfpexample(keep_lfp,:);
csdexample=csdexample(:,keep_lfp);
keep_dec=deseqfull(:,1)>=start_time & deseqfull(:,1)<=end_time;
deseqfull=deseqfull(keep_dec,:);
linear_maze_full=linear_maze_full(:,keep_dec);
ratpos_full=ratpos_full(keep_dec);

close(figure(1))
figure(1);subplot(8,11,[1:10,12:21]);
for j=1:7
    if j==4
        hold on;plot(lfpexample(:,1),lfpexample(:,1+j)*factor+dHPC_layer7channel3(j,2),'r');
    else
        hold on;plot(lfpexample(:,1),lfpexample(:,1+j)*factor+dHPC_layer7channel3(j,2),'Color',[1 1 1]*0);
    end
end
hold on;plot(start_time*[1 1]+1,factor*[0 3]+dHPC_layer7channel3(3,2),'r');
yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
ylabel('Depth on Probe');xlim([start_time end_time]);title(num2str(in));

% below for lfp csd data
figure(1);a1=subplot(8,11,[1:10,12:21]+22);
imagesc(lfpexample(:,1),[channels(1,3) channels(end,3)],imgaussfilt(csdexample,1));set(gca,'YDir','normal');colormap(a1,puor);
yticks(dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
ylabel('Depth on Probe');xlim([start_time end_time]);xticks([]);caxis(0.8*max(abs(csdexample(:)))*[-1 1]);colorbar;

% spread the 8 arms apart with a small gap for readability
gap=3;
linear_maze_full2=zeros(315+9*gap,size(linear_maze_full,2));
linear_maze_full2(1:35,:)=linear_maze_full(1:35,:);
for i=1:8
    linear_maze_full2(36+gap+(i-1)*(gap+35):70+gap+(i-1)*(gap+35),:)=linear_maze_full(1+i*35:35+i*35,:);
end
figure(1);a1=subplot(8,11,[23:32,34:43,45:54,56:65]+22);pn=4;
imagesc([deseqfull(1,1) deseqfull(end,1)],[-0.5 8.5],linear_maze_full2);set(gca,'YDir','normal');
hold on;plot(deseqfull(1:pn:end,1),ratpos_full(1:pn:end),'c.');
ylabel('Arm #');yline(0.5:7.5,'w','LineWidth',3);colormap(a1,"hot");
hold on;plot(posexample(:,1),posexample(:,5)*9/100-0.5,'m');
title(['Trial # , Visit #, Arm # : ',num2str([trialid,pksets(pkid,[7,2])])]);
xlim([start_time end_time]);xlabel('Time (s)');colorbar;

figure(1);subplot(8,11,[2:4]*11+44);
plot(posexample(:,2),posexample(:,3),'k.');
xlim([-110 110]);ylim([-110 110]);title(num2str(armseq'));

figure(1);
figure_title=['SupplementaryFig_6_decode_example_',num2str(in)];save_figure(figure_title,12);
set(findall(gcf, 'Type', 'Line'),'LineWidth',2.5,'MarkerSize', 6);set(gcf,'color','w');set(findobj(gcf,'type','axes'),'FontSize',15);

end