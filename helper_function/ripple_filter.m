function [Ripple_Events,Ripple_Amplitude,Ripple_Filtered,Ripple_Amplitude_LFP_Data,Ripple_Filtered_LFP_Data]=ripple_filter(LFP_Data,LFP_Frequency,savedir,Minimum_Peak_Height_Multiplier)

% Ripple_Events
% | start time | end time | peak time | peak zscore amplitude | if ripple cluster | 
% |     1      |     2    |     3     |           4           |         5         |   

% Adapted from code by Brad E. Pfeiffer; modified by Mengni Wang, 9/9/2023.

if nargin==1
    LFP_Frequency=1/median(diff(LFP_Data(:,1)));
    savedir=[];
elseif nargin==2
    savedir=[];
end
if nargin<4
    Minimum_Peak_Height_Multiplier=3;
end
BI_STOP_FREQ_1 = 100 ;
BI_PASS_FREQ_1 = 150 ;
BI_PASS_FREQ_2 = 250 ;
BI_STOP_FREQ_2 = 300 ;
BI_STOP_ATT_1 = 40 ;
BI_PASS_RPL = 1 ;
BI_STOP_ATT_2 = 40 ;   

swrFilter2 = designfilt('bandpassfir', ...
    'StopbandFrequency1', BI_STOP_FREQ_1, ...
    'PassbandFrequency1', BI_PASS_FREQ_1, ...
    'PassbandFrequency2', BI_PASS_FREQ_2, ...
    'StopbandFrequency2', BI_STOP_FREQ_2,...
    'StopbandAttenuation1', BI_STOP_ATT_1, ...
    'PassbandRipple', BI_PASS_RPL, ...
    'StopbandAttenuation2', BI_STOP_ATT_2,...
    'SampleRate', LFP_Frequency,...
    'DesignMethod', 'equiripple');
       
    %create filtered data with bidirectional application of filter
    %bi_filt_data = filtfilt(swrFilter2, raw_ADB_input); 

Ripple_Filtered_LFP_Data=zeros(size(LFP_Data));
Ripple_Filtered_LFP_Data(:,1)=LFP_Data(:,1);
Ripple_Amplitude_LFP_Data=Ripple_Filtered_LFP_Data;
for k=2:size(LFP_Data,2)
    Ripple_Filtered=zeros(size(LFP_Data,1),2);
    Ripple_Filtered(:,1)=filtfilt(swrFilter2, LFP_Data(:,k));
    for M=1:2000000:size(Ripple_Filtered,1)  % The program crashes if much more than about 2000000 samples are transformed at once
        Ripple_Filtered(M:min([size(Ripple_Filtered,1),M+2000000]),2)=hilbert(Ripple_Filtered(M:min([size(Ripple_Filtered,1),M+2000000]),1));
    end
    Ripple_Filtered(:,2)=abs(Ripple_Filtered(:,2));
    % The following gaussian filter has a sigma of 12.5 ms
    %Ripple_Gaussian_Filter=fspecial('gaussian',[round(7*(12.5/((1/LFP_Frequency)*1000))),1],round(12.5/((1/LFP_Frequency)*1000)));
    %Ripple_Filtered(:,2)=filtfilt(Ripple_Gaussian_Filter,1,Ripple_Filtered(:,2));
    % The following z-scores the filtered trace
    Ripple_Amplitude_LFP_Data(:,k)=Ripple_Filtered(:,2);
    Ripple_Filtered_LFP_Data(:,k)=Ripple_Filtered(:,1);
end

% below identify ripple events
% Next, it finds peaks in the ripple amplitude greater than a threshold of
% the mean plus X times the standard deviation (X is defined at the start of
% this function as the "Minimum_Peak_Height_Multiplier").  It defines the
% start and stop of each event as when the amplitude crosses back below the
% mean.  Once it's found all of the events, it combines events in which the
% peaks are less than X sec from one another (X is defined at the start of
% this function as the "Minimum_Peak_Distance").

Ripple_Filtered=Ripple_Filtered_LFP_Data(:,1);
Ripple_Filtered(:,2)=mean(Ripple_Filtered_LFP_Data(:,2:end),2);

Ripple_Amplitude=Ripple_Amplitude_LFP_Data(:,1);
Ripple_Amplitude(:,2)=mean(Ripple_Amplitude_LFP_Data(:,2:end),2);
Ripple_Amplitude(:,3)=zscore(Ripple_Amplitude(:,2));
Ripple_Amplitude(:,2)=smoothdata(Ripple_Amplitude(:,2),"gaussian",20);
Ripple_Amplitude(:,2)=zscore(Ripple_Amplitude(:,2));
Mean_Ripple_Amplitude=0;%mean(Ripple_Amplitude(:,2));
STD_Ripple_Amplitude=1;%std(Ripple_Amplitude(:,2));
%Minimum_Peak_Height_Multiplier=3;
Ripple_cutoff=Mean_Ripple_Amplitude+(STD_Ripple_Amplitude*Minimum_Peak_Height_Multiplier);
Maximum_Ripple_Time_Length=1;
Minimum_Ripple_Time_Length=0.015;

[Peaks,Locations]=findpeaks(Ripple_Amplitude(:,2),'minpeakheight',Ripple_cutoff,'MinPeakDistance',0.01*LFP_Frequency);
clear Peaks;

% This eliminates peaks that occurred when the rat was moving
%Locations=Locations(find(Velocity(Index(Locations))<Velocity_Cutoff));

% This finds the start and end timepoints for each event.
ripple_endcut=0;
Ripple_Events=zeros(length(Locations),3);
Ripple_Events(:,3)=Ripple_Amplitude(Locations,1); % peak time in sec
Ripple_Events(:,4)=Ripple_Amplitude(Locations,2); % z-scored peak amplitude
for N=1:size(Ripple_Events,1),
    L=Locations(N);
    Ripple_Events(N,1)=Ripple_Amplitude(find(Ripple_Amplitude(1:L,2)<=ripple_endcut,1,'last'),1); % start time in sec
    if ~isempty(find(Ripple_Amplitude(L:end,2)<=ripple_endcut,1))
        Ripple_Events(N,2)=Ripple_Amplitude(find(Ripple_Amplitude(L:end,2)<=ripple_endcut,1)+L-1,1); % end time in sec
    else
        Ripple_Events(N,2)=Ripple_Events(N,1);
    end
end
Ripple_Events=Ripple_Events( (Ripple_Events(:,2)-Ripple_Events(:,1))>=Minimum_Ripple_Time_Length & (Ripple_Events(:,2)-Ripple_Events(:,1))<=Maximum_Ripple_Time_Length ,:);

% below combine ripple clusters
ripid=sum(abs(diff(Ripple_Events(:,1:2),1,1)),2);
ripid=[0;ripid];
ripid=cumsum(ripid>0);
ripidset=unique(ripid);
Ripple_Events(:,5)=0;
flag=0;
for i=1:size(ripidset(:),1)
    if sum(ripid==ripidset(i))>1
        flag=flag+1;
        indstart=find(ripid==ripidset(i),1);
        indend=find(ripid==ripidset(i),1,'last');
        Ripple_Events(indstart:indend,5)=-1;
        a=Ripple_Events(indstart:indend,4);
        [M,I]=max(a);
        Ripple_Events(indstart+I-1,5)=sum(ripid==ripidset(i));
    end
end
Ripple_Events=Ripple_Events( Ripple_Events(:,5)>=0,: );

Ripple_Events(:,7:8)=0;
for i=1:size(Ripple_Events,1)
    ind= LFP_Data(:,1)>=Ripple_Events(i,1) & LFP_Data(:,1)<=Ripple_Events(i,2) ;
    Ripple_Filtered1=Ripple_Filtered(ind,:);
    [~,I]=max(Ripple_Filtered1(:,2));
    if length(I)>1
        I(:,2)=Ripple_Filtered1(I,1)-Ripple_Events(i,3);
        I(:,3)=Ripple_Filtered1(I,1);
        [~,I2]=min(abs(I(:,2)));
        Ripple_Events(i,7)=I(I2(1),3); % filtered peak time
    elseif length(I)==1
        Ripple_Events(i,7)=Ripple_Filtered1(I,1);
    end

    [~,I]=min(Ripple_Filtered1(:,2));
    if length(I)>1
        I(:,2)=Ripple_Filtered1(I,1)-Ripple_Events(i,3);
        I(:,3)=Ripple_Filtered1(I,1);
        [~,I2]=min(abs(I(:,2)));
        Ripple_Events(i,8)=I(I2(1),3); % filtered trough time
    elseif length(I)==1
        Ripple_Events(i,8)=Ripple_Filtered1(I,1);
    end
end

if ~isempty(savedir)
    cd(savedir);save('Ripple_Events',"Ripple_Events",'Ripple_Amplitude');
end