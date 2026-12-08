% generate_SupplementaryFig_4.m
% -----------------------------------------------------------------------------
% Supplementary Fig. 4: place-field properties during movement (>= 10 cm/s,
% condition 1) and low-velocity theta (< 5 cm/s, condition 4), for CA1 and CA3
% pyramidal cells and interneurons: peak rate, spatial information rate and
% reward-arm firing variability (std/mean), with paired one-sided t-tests, plus
% example spike plots.
%
% Inputs: Field_Data_move_immobile_theta per session (from
%   CALCULATE_PLACE_FIELDS_8ARMS_NPX_move_immobile_theta, which is run when the cache
%   is missing), Position_Data_Maze, SessionSet16.
% Output: cache SupFigure_6 (built on first run) and the figure.
% Requires: Statistics and Image Processing toolboxes.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
if ~exist(fullfile(homedir,'SupFigure_6.mat'),'file')  % recompute only if the cached dataset is missing
CALCULATE_PLACE_FIELDS_8ARMS_NPX_move_immobile_theta;
unitall=[];property=[];fieldall=[];rewcenfire=[];spikeall=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('Field_Data_move_immobile_theta','field_property','unit_decode','Field_Data','spikedata');
    a=[];
    for v=1:7
        [linearized_maze]=linearize_placefield(Field_Data(:,:,:,v));
        a(:,:,v)=[squeeze(nanmean(linearized_maze(:,36:50,:),2)),squeeze(nanmean(nanmean(linearized_maze(:,1:15,:),2),3))];
    end
    lia=ismember(unit_decode(:,16),[1,2,5,6]);
    unit=unit_decode(lia,:);
    prop=field_property(lia,:,:);
    fieldall=cat(3,fieldall,Field_Data(:,:,lia,:));
    lia2=ismember(spikedata(:,2),unit(:,17));
    spikedata(:,11)=in;
    spikeall=[spikeall;spikedata(lia2,:)];
    unit(:,18)=in;
    unitall=[unitall;unit];
    property=cat(1,property,prop);
    rewcenfire=cat(1,rewcenfire,a(lia,:,:));
end
rewcenfire(:,10,:)=nanstd(rewcenfire(:,1:8,:),0,2)./nanmean(rewcenfire(:,1:8,:),2);
rewcenfire(:,11,:)=rewcenfire(:,9,:)./nanmean(rewcenfire(:,1:8,:),2);
cd(homedir);save('SupFigure_6','rewcenfire','property','unitall','spikeall',"fieldall",'-v7.3');
else
    cd(homedir);load('SupFigure_6');
end
unitid=[71,13,55,15];v1=1;vid=4;position0=110;Bin_Size=2;ns=[];
unitcode=[1,2,5,6];unitname={'ca1 pyr','ca3 pyr','ca1 int','ca3 int'};
propname={'peak field rate','field size: cm^2','proportion of abnormal value','info rate'};
% vname{v} names condition v of CALCULATE_PLACE_FIELDS_8ARMS_NPX_move_immobile_theta
% (columns of prop and rewcenfire). The panels compare v1 = 1 with vid = 4.
vname={'>= 10 cm/s','< 10 cm/s, theta','< 10 cm/s, non-theta','Theta state, velocity < 5 cm/s', ...
       '< 5 cm/s, non-theta','<= 1 cm/s, theta','<= 1 cm/s, non-theta'};
figure;
for u=1:4
    indu=unitall(:,16)==unitcode(u);
    unit=unitall(indu,:);
    prop=property(indu,:,:);ns(u,:)=[size(unit,1),sum(sum(isnan(squeeze(prop(:,1,[1,4]))),2)==0)];
    rew=squeeze(rewcenfire(indu,10,:));
    id=unitid(u);
    spi=spikeall(spikeall(:,11)==unit(id,18) & spikeall(:,2)==unit(id,17),:);
    in=unit(id,18);
    savedir=SessionSet16{in};
    cd(savedir);
    load('Position_Data_Maze.mat');
    positionbin=ceil((Position_Data(:,2:3)+position0)/Bin_Size);
    if 1
    subplot(5,4,u);
    ind=Position_Data(:,5)>=10;
    plot(positionbin(ind,1),positionbin(ind,2),'.','Color',[1 1 1]*0.5);hold on;
    ind=spi(:,9)>=10;plot(spi(ind,7),spi(ind,8),'r.');xlim([0 110]);ylim([0 110]);
    title({unitname{u},['Velocity ',vname{1}]});
    subplot(5,4,u+4);
    ind=Position_Data(:,5)<5;
    plot(positionbin(ind,1),positionbin(ind,2),'.','Color',[1 1 1]*0.5);hold on;
    % < 5 cm/s and theta (condition 4)
    ind=spi(:,9)<5 & spi(:,10)==1;plot(spi(ind,7),spi(ind,8),'r.');xlim([0 110]);ylim([0 110]);
    title({unitname{u},vname{4}});
    end
    subplot(5,4,u+4*2);
    plot(prop(:,1,v1),prop(:,1,vid),'k.');
    a=ceil(max([prop(:,1,v1);prop(:,1,vid)])/10)*10;hold on;plot([0,a],[0,a],'r--');xlim([0 a]);ylim([0 a]);
    %b=prop(:,1,v1)-prop(:,1,vid);[~,p]=ttest(b(isnan(b)),'tail','right');%p=signrank(b,0,'tail','right');
    [~,p,~,stat]=ttest(prop(:,1,v1),prop(:,1,vid),'tail','right');
    title([unitname{u},' : field peak, p=',num2str(p,2),'; t=',num2str(stat.tstat,4)]);xlabel(vname{v1});ylabel(vname{vid});
    subplot(5,4,u+4*3);
    plot(prop(:,4,v1),prop(:,4,vid),'k.');
    a=ceil(max([prop(:,4,v1);prop(:,4,vid)]));hold on;plot([0,a],[0,a],'r--');xlim([0 a]);ylim([0 a]);
    %b=prop(:,4,v1)-prop(:,4,vid);[~,p]=ttest(b,'tail','right');%p=signrank(b,0,'tail','right');
    [~,p,~,stat]=ttest(prop(:,4,v1),prop(:,4,vid),'tail','right');
    title([unitname{u},' : info rate, p=',num2str(p,2),'; t=',num2str(stat.tstat,4)]);xlabel(vname{v1});ylabel(vname{vid});
    subplot(5,4,u+4*4);
    plot(rew(:,v1),rew(:,vid),'k.');
    a=ceil(max([rew(:,v1);rew(:,vid)]));hold on;plot([0,a],[0,a],'r--');xlim([0 a]);ylim([0 a]);
    %b=rew(:,v1)-rew(:,vid);[~,p]=ttest(b,'tail','right');%p=signrank(b,0,'tail','right');
    [~,p,~,stat]=ttest(rew(:,v1),rew(:,vid),'tail','right');
    title([unitname{u},' : std/mean, p=',num2str(p,2),'; t=',num2str(stat.tstat,4)]);xlabel(vname{v1});ylabel(vname{vid});
end
figure_title='SupplementaryFig_4_Spatial_info_spikes';save_figure(figure_title,12);