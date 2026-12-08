% ExtendedDataFig_9_theta_SWR.m
% -----------------------------------------------------------------------------
% Builds the ripple CSD/LFP datasets for Extended Data Fig. 9.
%   Stage 1 (per session): CSD, raw LFP and z-scored LFP in +-150-sample windows
%     around each ripple peak (maze and SWS ripples); saves
%     fig_ripple_theta_csd_lfp_v2_sync_layer.
%   Stage 2: splits ripples into awake theta, awake non-theta and SWS (CA1 and CA3),
%     averages them, plots per-session depth profiles, and saves
%     fig5_ripple_theta_csd_lfp_mean_v2_sync_layer.
%
% Inputs (per session): Ripple_Events_PAPER5, ThetaCycle_Decode_Info_dHPC2 (from
%   theta_sequence_ripple_analysis), CSD_LFP_Visualization, HPC_Layer_Channel_LFP,
%   Rem_SW_sleep_analysis_2s (from figure_1_sleep_analysis), SessionSet16.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------
% 0. variables for plotting
close all;clear all;
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
cd(homedir);load('Rem_SW_sleep_analysis_2s','nonremall');
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('ThetaCycle_Decode_Info_dHPC2','pksets','inter_run','thetacycle');
    load('CSD_LFP_Visualization.mat', 'CSDall');
    load('Ripple_Events_PAPER5.mat','ripples','ripples_sleep_maze');
    load('HPC_Layer_Channel_LFP.mat','LFP_HPC','lfptime','dHPC_layer7channel3');   % base dorsal channels
    LFP_HPC_z=zscore(LFP_HPC(:,1:7),0,1);
   
    ruler=thetacycle(:,6);template=ripples(:,3);[outputindex,error]=match(template,ruler,0);
    ruler=thetacycle(:,22);template=ripples(:,3);[outputindex,error1]=match(template,ruler,0);
    ruler=thetacycle(:,23);template=ripples(:,3);[outputindex,error2]=match(template,ruler,0);
    ripples(:,15)=min([abs(error),abs(error1),abs(error2)],[],2);  
    ind=abs(ripples(:,11))==0.5;
    ripples(ind,12)=inter_run(ripples(ind,12),2);
    ripples(:,18)=round(pksets(ripples(:,12),7));
    ripples(:,19)=in;

    ind1=ripples(:,10)<=10 & ripples(:,2)-ripples(:,1)>0.035;
    ind2=(ripples(:,18)<=-4 | (ripples(:,18)>0 & ripples(:,18)<=8) );
    ripples=ripples(ind1 & ind2,:);
    ruler=lfptime(:,1);template=ripples(:,3);[outputindex,error]=match(template,ruler,0);
    ripples(:,20)=outputindex;
    [~,I]=sort(ripples(:,7));ripples=ripples(I,:);
    ruler=lfptime(:,1);template=ripples(:,7);[outputindex,error]=match(template,ruler,0);
    ripples(:,21)=outputindex;
    [~,I]=sort(ripples(:,8));ripples=ripples(I,:);
    ruler=lfptime(:,1);template=ripples(:,8);[outputindex,error]=match(template,ruler,0);
    ripples(:,22)=outputindex;
    [~,I]=sort(ripples(:,3));ripples=ripples(I,:); % sort ripples according to peak time

    % below to calculate for ripples during maze 
    ripple1=ripples(ripples(:,5)==0,:);halfwinN=150;
    ripple1_csd=zeros(size(ripple1,1),size(CSDall,1),2*halfwinN+1,3);
    ripple1_lfp=zeros(size(ripple1,1),7,2*halfwinN+1,3);
    ripple1_lfp_z=zeros(size(ripple1,1),7,2*halfwinN+1,3);
    ripple1(:,23:25)=0;
    for i=1:size(ripple1,1)
        for m=1:3
        ind= [ripple1(i,19+m)-halfwinN:ripple1(i,19+m)+halfwinN];
        if ind(1)>0 & ind(end)<=size(lfptime,1)
            ripple1(i,22+m)=max(lfptime(ind,1))-min(lfptime(ind,1));
            ripple1_csd(i,:,:,m)=CSDall(:,ind);
            ripple1_lfp(i,:,:,m)=LFP_HPC(ind,1:7)';
            ripple1_lfp_z(i,:,:,m)=LFP_HPC_z(ind,1:7)';
        end
        end
    end

    % below for sws
    ripplesleep=ripples_sleep_maze(ripples_sleep_maze(:,9)<0,:);
    sws=nonremall(nonremall(:,8)==in,:);
    ripplesleep(:,10)=0;% if in sws
    for i=1:size(sws,1)
        ind= ripplesleep(:,3)>=sws(i,4) & ripplesleep(:,3)<=sws(i,5) ;
        ripplesleep(ind,10)=i;
    end
    ripplesleep(:,14)=in;
    ind1= ripplesleep(:,2)-ripplesleep(:,1)>0.035 & ripplesleep(:,10)>0;
    ripplesleep=ripplesleep(ind1,:);
    if ~isempty(ripplesleep)
    ruler=lfptime(:,1);template=ripplesleep(:,3);[outputindex,error]=match(template,ruler,0);
    ripplesleep(:,20)=outputindex;
    [~,I]=sort(ripplesleep(:,7));ripplesleep=ripplesleep(I,:);
    ruler=lfptime(:,1);template=ripplesleep(:,7);[outputindex,error]=match(template,ruler,0);
    ripplesleep(:,21)=outputindex;
    [~,I]=sort(ripplesleep(:,8));ripplesleep=ripplesleep(I,:);
    ruler=lfptime(:,1);template=ripplesleep(:,8);[outputindex,error]=match(template,ruler,0);
    ripplesleep(:,22)=outputindex;
    [~,I]=sort(ripplesleep(:,3));ripplesleep=ripplesleep(I,:);
    ripplesleep(:,23:25)=0;
    end
    ripple1sleep=ripplesleep(ripplesleep(:,5)==0,:);
    ripple1sleep_csd=nan*ones(size(ripple1sleep,1),size(CSDall,1),2*halfwinN+1,3);
    ripple1sleep_lfp=nan*ones(size(ripple1sleep,1),7,2*halfwinN+1,3);
    ripple1sleep_lfp_z=nan*ones(size(ripple1sleep,1),7,2*halfwinN+1,3);

    for i=1:size(ripple1sleep,1)
        for m=1:3
        ind= [ripple1sleep(i,19+m)-halfwinN:ripple1sleep(i,19+m)+halfwinN];
        if ind(1)>0 & ind(end)<=size(lfptime,1)
            ripple1sleep(i,22+m)=max(lfptime(ind,1))-min(lfptime(ind,1));
            ripple1sleep_csd(i,:,:,m)=CSDall(:,ind);
            ripple1sleep_lfp(i,:,:,m)=LFP_HPC(ind,1:7)';
            ripple1sleep_lfp_z(i,:,:,m)=LFP_HPC_z(ind,1:7)';
        end
        end
    end
    cd(savedir);save('fig_ripple_theta_csd_lfp_v2_sync_layer','ripples','ripple1',"ripple1_lfp","ripple1_lfp_z","ripple1_csd",'halfwinN',...
        'ripplesleep','ripple1sleep',"ripple1sleep_lfp","ripple1sleep_lfp_z","ripple1sleep_csd",'-v7.3');
    in
end

close all;clear all;
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
vgroup={'0-1','1-5','5-10','> 10'};
vname={'Pause','Run'};
bname={'Reward','Center'};
behave={'Reward','Center','In','Out'};
localremote={'local','remote'};
regionrepname={'Center','Stem','Reward'};
rname={'CA1 ripples','CA3 ripples'};
HPC_layer_name=hpc_layer_labels('probe11');
plotcolors3=slanCM('bone',8);plotcolors3=plotcolors3(6:-2:2,:);
plotcolors4=slanCM('Paired',12);
defaultcolor4=slanCM('YlGnBu',8);defaultcolor4=defaultcolor4([8:-2:1],:);defaultcolor4(4,:)=[0.8828 0.7305 0.2656];%[[0 0.4470 0.7410];[0.8500 0.3250 0.0980];[0.9290 0.6940 0.1250];[0.4940 0.1840 0.5560]];
plotcolors5=slanCM('bone',6);plotcolors5=plotcolors5(6:-1:1,:);
puor=slanCM('PuOr');puor=puor(256:-1:1,:); 
reward_dis_cut=70;
% below for theta vs nontheta-related ripples
theta_time_cutoff=0.05;nn=[];mean_lfp=[];mean_lfp_z=[];mean_csd=[];ripple1all=[];
figure(1);
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('fig_ripple_theta_csd_lfp_v2_sync_layer');
    load('HPC_Layer_Channel_LFP.mat','dHPC_layer7channel3');   % base dorsal channels
    load('CSD_LFP_Visualization.mat','channels');
    dHPC_layer7channel3(:,4)=0;   % recompute CSD row (col 4 not stored in the base 7x3 table)
    for i=1:7
        dHPC_layer7channel3(i,4)=find(channels(:,3)==dHPC_layer7channel3(i,2));
    end
    ripple1(:,22)=0;
    ind=ripple1(:,15)<=theta_time_cutoff & ripple1(:,16)>0;
    ripple1(ind,22)=1;
    a1=[];a2=[];a4=[];
    for r=1:2
        for t=1:3
            if t==1
                ind=ripple1(:,22)==1 & ripple1(:,6)==r;
            elseif t==2
                ind=ripple1(:,22)==0 & ripple1(:,6)==r;
            else
                ind=ripple1sleep(:,6)==r;
            end
            nn(in,r,t)=sum(ind);
            
            if t<3
                a=squeeze(nanmean(ripple1_csd(ind,:,:,:),1));
                a1=cat(2,a1,a);mean_csd{in,r,t}=a;
                a=squeeze(nanmean(ripple1_lfp(ind,:,:,:),1));
                a2=cat(2,a2,a);mean_lfp(in,r,t,:,:,:)=a;
                a=squeeze(nanmean(ripple1_lfp_z(ind,:,:,:),1));
                a4=cat(2,a4,a);mean_lfp_z(in,r,t,:,:,:)=a;
            else
                a=squeeze(nanmean(ripple1sleep_csd(ind,:,:,:),1));
                a1=cat(2,a1,a);mean_csd{in,r,t}=a;
                a=squeeze(nanmean(ripple1sleep_lfp(ind,:,:,:),1));
                a2=cat(2,a2,a);mean_lfp(in,r,t,:,:,:)=a;
                a=squeeze(nanmean(ripple1sleep_lfp_z(ind,:,:,:),1));
                a4=cat(2,a4,a);mean_lfp_z(in,r,t,:,:,:)=a;
            end
        end
    end
    a=squeeze(nn(in,:,:));
    for m=1:3
    figure(m);subplot(4,4,in);a11=squeeze(a1(:,:,m));a22=squeeze(a2(:,:,m));
    imagesc(a11);set(gca,'YDir','normal');title(num2str(a(:)'));
    xline([1:6]*(2*halfwinN+1));colormap(puor);caxis(0.9*max(abs(a11(:)))*[-1 1]);colorbar;
    for k=1:7
        hold on;plot(a22(k,:)*6+dHPC_layer7channel3(k,4),'k');
    end
    hold on;plot([0 0],6*[0 3]+dHPC_layer7channel3(3,2),'r');
    yticks(dHPC_layer7channel3(end:-1:1,4));yticklabels(HPC_layer_name(7:-1:1));ylabel('Channel on Probe');%set(gca,'TickLength',[0 0]);
    xticks([0.5:5.5]*(2*halfwinN+1));xticklabels({'theta-CA1','none-CA1','SWS-CA1','theta-CA3','none-CA3','SWS-CA3'});
    xlabel('Time around ripple peak (s)');
    end
    ripple1all=[ripple1all;ripple1];
end
cd(homedir);save('fig5_ripple_theta_csd_lfp_mean_v2_sync_layer',"ripple1all",'mean_lfp','mean_lfp_z','mean_csd','nn',...
    'theta_time_cutoff','halfwinN','-v7.3');
