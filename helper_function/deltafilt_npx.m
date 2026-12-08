function [deltapower,phasedelta,deltafilted]=deltafilt_npx(raw_Data,LFP_Frequency)
% Delta (1-4 Hz) band-pass + Hilbert, applied to each column of raw_Data.
% Zero-phase Butterworth band-pass, then Hilbert transform, per channel.
%   Inputs : raw_Data      - [samples x channels] LFP
%            LFP_Frequency - sampling rate in Hz (default 625)
%   Outputs (each [samples x channels]):
%            deltapower  - delta amplitude (|Hilbert|)
%            phasedelta  - delta phase in degrees, [0,360)
%            deltafilted - band-pass filtered trace
% The Theta_* variable names come from the theta version; the band here is delta.
% Adapted from code by Brad E. Pfeiffer; modified by Mengni Wang.

if nargin<2
    LFP_Frequency=625;
end
% The following values are used to build the bandpass filter for theta detection
Theta_Stop_Low=0.5;                
Theta_Pass_Low=1;                % Some papers use as low as 4 Hz as the low cutoff
Theta_Pass_High=4;              % Some papers use as high as 12 Hz as the high cutoff
Theta_Stop_High=4.5;              
Stop_Band_Attenuation_One=60;
Pass_Band=1;
Stop_Band_Attenuation_Two=80;
Filter_Design_For_Theta=fdesign.bandpass(Theta_Stop_Low, Theta_Pass_Low, Theta_Pass_High, Theta_Stop_High, Stop_Band_Attenuation_One, Pass_Band, Stop_Band_Attenuation_Two, LFP_Frequency);
Theta_Filter=design(Filter_Design_For_Theta,'butter');  %'equiripple' and 'cheby1' and 'cheby2' also work, but 'butter' was generally faster and gave similar results

% The following gaussian filter has a sigma of 300 ms
%Theta_Gaussian_Filter=fspecial('gaussian',[round(3*(300/((1/LFP_Frequency)*1000))),1],round(300/((1/LFP_Frequency)*1000)));

deltapower=zeros(size(raw_Data));
phasedelta=zeros(size(raw_Data));
deltafilted=zeros(size(raw_Data));
%thetapower(:,1)=raw_Data(:,1);
for i=1:size(raw_Data,2)
    Theta_Filtered_LFP_Data=zeros(size(raw_Data,1),2);
    Theta_Filtered_LFP_Data(:,1)=filter(Theta_Filter,raw_Data(:,i));
    Theta_Filtered_LFP_Data(:,1)=Theta_Filtered_LFP_Data(end:-1:1,1);    % Zero-phase filtering: filter, flip, filter again, flip back (filtfilt does not work with these filters)
    Theta_Filtered_LFP_Data(:,1)=filter(Theta_Filter,Theta_Filtered_LFP_Data(:,1));
    Theta_Filtered_LFP_Data(:,1)=Theta_Filtered_LFP_Data(end:-1:1,1);    
    for M=1:2000000:size(Theta_Filtered_LFP_Data,1),  % The program crashes if much more than about 2000000 samples are transformed at once
        %Theta_Filtered_LFP_Data(:,3)=hilbert(Theta_Filtered_LFP_Data(:,2));
        Theta_Filtered_LFP_Data(M:min([size(Theta_Filtered_LFP_Data,1),M+2000000]),2)=hilbert(Theta_Filtered_LFP_Data(M:min([size(Theta_Filtered_LFP_Data,1),M+2000000]),1));
    end
    phasedelta(:,i)=(angle(Theta_Filtered_LFP_Data(:,2))*180/pi);
    phasedelta(:,i)=(phasedelta(:,i)<0)*360+phasedelta(:,i);
    Theta_Filtered_LFP_Data(:,2)=abs(Theta_Filtered_LFP_Data(:,2));
    %Theta_Filtered_LFP_Data(:,2)=filtfilt(Theta_Gaussian_Filter,1,Theta_Filtered_LFP_Data(:,2));
    % The following z-scores the filtered trace
    deltapower(:,i)=Theta_Filtered_LFP_Data(:,2);
    deltafilted(:,i)=Theta_Filtered_LFP_Data(:,1);
end