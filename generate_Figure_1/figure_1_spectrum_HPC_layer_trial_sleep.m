function figure_1_spectrum_HPC_layer_trial_sleep
% -----------------------------------------------------------------------------
% LFP power spectra and theta/delta power for each hippocampal layer in each state
% (sleep before and after the maze, maze trials), for all 16 sessions; used for
% Figure 1c, e.
%   Pass 1: theta- and delta-band power and phase per layer (theta_delta_LFP_HPC).
%   Pass 2: multitaper spectra in 2 s windows and theta/delta power per state
%           (spectrum_HPC_layer_trial_sleep_2s).
%
% Inputs (per session): HPC_Layer_Channel_LFP, Position_Data_Maze, Position_Data_Raw.
% Requires: Signal Processing and Statistics toolboxes, and Chronux (not included).
% -----------------------------------------------------------------------------

homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
% 1. below calculate theta & delta filtered LFP in dca1 channels
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('HPC_Layer_Channel_LFP');
    [thetapower,thetaphase,thetafilted]=thetafilt_npx(LFP_HPC,LFP_Frequency);
    [deltapower,deltaphase,deltafilted]=deltafilt_npx(LFP_HPC,LFP_Frequency);
    cd(savedir);save('theta_delta_LFP_HPC','lfptime','thetapower','thetaphase','thetafilted',...
        "deltafilted",'deltaphase','deltapower','LFP_Frequency','-v7.3');
    disp(['Session Completed: ',num2str(in)]);
end

homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
p2range=[250 420];p3range=[100 250];segave=0;LFP_Frequency=625;
params.Fs=LFP_Frequency;params.fpass=[1,300];win=2;
blankpos=[];winE=[];
figure;
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('Position_Data_Maze.mat');
    load('Position_Data_Raw.mat');
    load('HPC_Layer_Channel_LFP');
    load('theta_delta_LFP_HPC','thetapower','deltapower');
    
    ind=Position_Data_Raw(:,4)<0;
    position=Position_Data_Raw(ind,:);
    if (in~=13) & (in~=14)
        p2range1=p2range;p3range1=p3range;
    else
        p2range1=p2range+150;p3range1=p3range+50;
    end
    %subplot(4,5,in);plot(position(:,2),position(:,3),'.');
    %xline(p2range1,'r');yline(p3range1,'r');

    ind= (position(:,2)<=p2range1(2) & position(:,2)>=p2range1(1)) &...
        (position(:,3)<=p3range1(2) & position(:,3)>=p3range1(1)) ;
    position(~ind,2:3)=0;
    blankpos(in,:)=mean(position(:,2:3)==0,1);
    
    position1=position(position(:,4)==-1,:);
    position2=position(position(:,4)==-2,:);
    [Velocity1]=CALCULATE_VELOCITY(position1);position1(:,5)=Velocity1;
    [Velocity2]=CALCULATE_VELOCITY(position2);position2(:,5)=Velocity2;

    LFP_Frequency=625;
    inds1=lfptime(:,2)==-1;
    inds2=lfptime(:,2)==-2;
    indv=lfptime(:,2)>0;
    specset=[];Etimeset=[];theta_delta_power_set=[];
    for b=1:3
        if b==1
            data=LFP_HPC(inds1,:);datatime=lfptime(inds1,1);
            thetapower_=thetapower(inds1,:);deltapower_=deltapower(inds1,:);
            position=position1;
        elseif b==2
            data=LFP_HPC(inds2,:);datatime=lfptime(inds2,1);
            thetapower_=thetapower(inds2,:);deltapower_=deltapower(inds2,:);
            position=position2;
        elseif b==3
            data=LFP_HPC(indv,:);datatime=lfptime(indv,1);
            thetapower_=thetapower(indv,:);deltapower_=deltapower(indv,:);
            position=Position_Data;
        end
        N=size(datatime,1); % length of segmented data
        Eind1=1:LFP_Frequency*win:N-LFP_Frequency*win;
        Eind2=Eind1+LFP_Frequency*win;
        Etime=[datatime(Eind1),datatime(Eind2)];
        Etime(:,3)=Etime(:,2)-Etime(:,1);
        Etime(:,5:6)=[Eind1(:),Eind2(:)];
        if b==3
            subplot(4,4,in);histogram(Etime(:,3));title(num2str(mean(Etime(:,3)==win),2));
        end
        indE=Etime(:,3)==win;
        Etime=Etime(indE,:);
        winE(in,:,b)=[size(Etime,1),mean(indE)];

        % below to calculate spectrum
        spec=[];
        for c=1:11
            [S,f]=mtspectrumsegc(data(:,c),win,params,segave);
            if size(S,2)~=length(indE)
                disp(['Error S size : ',num2str(in)]);
            else
                S=10*log10(S(:,indE));
                spec(:,:,c)=S;
            end
        end
        specset{b}=spec;

        % below to measure rat's movement & theta, delta power
        theta_delta_power=[];
        for i=1:size(Etime,1)
            ind= position(:,1)>=Etime(i,1) & position(:,1)<=Etime(i,2) ;
            if b==3
                Etime(i,4)=mean(position(ind,5));
            else
                Etime(i,4)=mean(position(ind,5)==0 & position(ind,2)>0); % still percent
            end

            indlfp=[Etime(i,5):Etime(i,6)];
            theta_delta_power(i,:,1)=nanmean(thetapower_(indlfp,:),1);
            theta_delta_power(i,:,2)=nanmean(deltapower_(indlfp,:),1);
            theta_delta_power(i,:,3)=theta_delta_power(i,:,1)./theta_delta_power(i,:,2);
        end
        Etimeset{b}=Etime;
        theta_delta_power_set{b}=theta_delta_power;
    end
    cd(savedir);save('spectrum_HPC_layer_trial_sleep_2s','specset','Etimeset','theta_delta_power_set','winE','position1',"position2",'blankpos','f','win','-v7.3');
    disp(['Session Completed: ',num2str(in)]);
    clear thetapower deltapower LFP_HPC
end
%----------------------------------------------------------------------------------