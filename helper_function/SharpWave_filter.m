function [SPW_Amplitude,SPW_Events,SPW_Filtered_LFP_mean]=SharpWave_filter(LFP_Data,LFP_Frequency)

% SPW_Events
% | start time | end time | peak time | peak zscore amplitude | if SPW cluster |
% |     1      |     2    |     3     |           4           |       5        |
% SPW_Amplitude         : per-sample sharp-wave-band (5-40 Hz) amplitude trace
% SPW_Filtered_LFP_mean : the band-pass (5-40 Hz) filtered LFP trace
% Input LFP_Data: col1 time, remaining col(s) LFP; LFP_Frequency defaults to the
% rate inferred from the time column.

% Adapted from code by Brad E. Pfeiffer; modified by Mengni Wang, 9/27/2023.

if nargin<2
    LFP_Frequency=1/median(diff(LFP_Data(:,1)));
end
% The following values are used to build the bandpass filter for ripple detection
SPW_Stop_Low=4;
SPW_Pass_Low=5;             % Most papers use between 5 and 40 Hz to identify ripples
SPW_Pass_High=40;
SPW_Stop_High=45;
Stop_Band_Attenuation_One=60;
Pass_Band=1;
Stop_Band_Attenuation_Two=80;
Filter_Design_For_Ripple=fdesign.bandpass(SPW_Stop_Low, SPW_Pass_Low, SPW_Pass_High, SPW_Stop_High, Stop_Band_Attenuation_One, Pass_Band, Stop_Band_Attenuation_Two, LFP_Frequency);
SPW_Filter=design(Filter_Design_For_Ripple,'butter');  %'equiripple' and 'cheby1' and 'cheby2' also work, but 'butter' was generally faster and gave similar results
% The following gaussian filter has a sigma of 12.5 ms
Ripple_Gaussian_Filter=fspecial('gaussian',[round(7*(12.5/((1/LFP_Frequency)*1000))),1],round(12.5/((1/LFP_Frequency)*1000)));
    
SPW_Filtered_LFP=zeros(size(LFP_Data));
SPW_Power=zeros(size(LFP_Data));
SPW_Filtered_LFP(:,1)=LFP_Data(:,1);
SPW_Power(:,1)=LFP_Data(:,1);
for k=2:size(LFP_Data,2)
    SPW_Filtered=zeros(size(LFP_Data,1),2);
    SPW_Filtered(:,1)=filter(SPW_Filter,LFP_Data(:,k));
    SPW_Filtered(:,1)=SPW_Filtered(end:-1:1,1);    % Zero-phase filtering: filter, flip, filter again, flip back (filtfilt does not work with these filters)
    SPW_Filtered(:,1)=filter(SPW_Filter,SPW_Filtered(:,1));
    SPW_Filtered(:,1)=SPW_Filtered(end:-1:1,1);
    for M=1:2000000:size(SPW_Filtered,1)  % The program crashes if much more than about 2000000 samples are transformed at once
        SPW_Filtered(M:min([size(SPW_Filtered,1),M+2000000]),2)=hilbert(SPW_Filtered(M:min([size(SPW_Filtered,1),M+2000000]),1));
    end
    SPW_Filtered(:,2)=abs(SPW_Filtered(:,2));
    % The following gaussian filter has a sigma of 12.5 ms
    %Ripple_Gaussian_Filter=fspecial('gaussian',[round(7*(12.5/((1/LFP_Frequency)*1000))),1],round(12.5/((1/LFP_Frequency)*1000)));
    SPW_Filtered(:,2)=filtfilt(Ripple_Gaussian_Filter,1,SPW_Filtered(:,2));
    % The following z-scores the filtered trace
    SPW_Filtered_LFP(:,k)=zscore(SPW_Filtered(:,1));
    SPW_Power(:,k)=SPW_Filtered(:,2);
end

% below identify sharp wave events
% Next, it finds peaks in the ripple amplitude greater than a threshold of
% the mean plus X times the standard deviation (X is defined at the start of
% this function as the "Minimum_Peak_Height_Multiplier").  It defines the
% start and stop of each event as when the amplitude crosses back below the
% mean.  Once it's found all of the events, it combines events in which the
% peaks are less than X sec from one another (X is defined at the start of
% this function as the "Minimum_Peak_Distance").
SPW_Filtered_LFP_mean=-zscore(mean(SPW_Filtered_LFP(:,2:end),2));
SPW_Amplitude=SPW_Filtered_LFP(:,1);
SPW_Amplitude(:,2)=zscore(mean(SPW_Power(:,2:end),2));

Mean_SPW_Amplitude=0;%mean(Ripple_Amplitude(:,2));
STD_SPW_Amplitude=2;%std(Ripple_Amplitude(:,2));
Minimum_Peak_Height_Multiplier=1;
SPW_cutoff=Mean_SPW_Amplitude+(STD_SPW_Amplitude*Minimum_Peak_Height_Multiplier);
%Maximum_SPW_Time_Length=1;Minimum_SPW_Time_Length=0.015;
%[Peaks,Locations]=findpeaks(SPW_Amplitude(:,2),'minpeakheight',SPW_cutoff,'MinPeakDistance',0.001*LFP_Frequency);
[Peaks,Locations,PeakWidth]=findpeaks(SPW_Filtered_LFP_mean,'minpeakheight',SPW_cutoff,'MinPeakWidth',0.01*LFP_Frequency);
SPW_Events=[SPW_Filtered_LFP(Locations,1),Peaks,PeakWidth,SPW_Amplitude(Locations,2)];
%clear Peaks;

if 0   % per-event visual check of the detected ripples
figure;ynum=17;
for i=100:size(Locations,1)
    ind= [Locations(i)-round(0.5*LFP_Frequency):Locations(i)+round(0.5*LFP_Frequency)];
    ind1=ind;
    for k=1:size(LFP_Ripple,2)-1
        hold on;plot(LFP_Ripple(ind,1),LFP_Ripple(ind,1+k)+k+ynum,'k');
        hold on;plot(LFP_Ripple(ind1,1),LFP_Ripple(ind1,1+k)+k+ynum,'r');
    end
    hold on;plot(LFP_Ripple(ind,1),Ripple_Amplitude(ind,2),'b');
    hold on;plot(LFP_Ripple(ind,1),SPW_Amplitude(ind,2),'p');
    xline(LFP_Ripple(Locations(i),1),'r');
    for k=1:size(LFP_SPW,2)-1
        hold on;plot(LFP_SPW(ind,1),LFP_SPW(ind,1+k)+k,'k');
        hold on;plot(LFP_SPW(ind1,1),LFP_SPW(ind1,1+k)+k,'m');
    end
    pause;clf;
end   

% This eliminates peaks that occurred when the rat was moving
%Locations=Locations(find(Velocity(Index(Locations))<Velocity_Cutoff));

% This finds the start and end timepoints for each event.
SPW_endcut=1;
SPW_Events=zeros(length(Locations),3);
SPW_Events(:,3)=SPW_Amplitude(Locations,1); % peak time in sec
SPW_Events(:,4)=SPW_Amplitude(Locations,2); % z-scored peak amplitude
for N=1:size(SPW_Events,1)
    L=Locations(N);
    SPW_Events(N,1)=SPW_Amplitude(find(SPW_Amplitude(1:L,2)<=SPW_endcut,1,'last'),1); % start time in sec
    SPW_Events(N,2)=SPW_Amplitude(find(SPW_Amplitude(L:end,2)<=SPW_endcut,1)+L-1,1); % end time in sec
end
SPW_Events=SPW_Events( (SPW_Events(:,2)-SPW_Events(:,1))>=Minimum_SPW_Time_Length & (SPW_Events(:,2)-SPW_Events(:,1))<=Maximum_SPW_Time_Length ,:);

% below combine SPW clusters
ripid=sum(abs(diff(SPW_Events(:,1:2),1,1)),2);
ripid=[0;ripid];
ripid=cumsum(ripid>0);
ripidset=unique(ripid);
SPW_Events(:,5)=0;
flag=0;
for i=1:size(ripidset(:),1)
    if sum(ripid==ripidset(i))>1
        flag=flag+1;
        indstart=find(ripid==ripidset(i),1);
        indend=find(ripid==ripidset(i),1,'last');
        SPW_Events(indstart:indend,5)=-1;
        a=SPW_Events(indstart:indend,4);
        [M,I]=max(a);
        SPW_Events(indstart+I-1,5)=sum(ripid==ripidset(i));
    end
end
SPW_Events=SPW_Events( SPW_Events(:,5)>=0,: );
end