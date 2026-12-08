function Filtered_LFP_Data=LFPfilt(raw_lfp,LFP_Frequency) 

% 5-100 Hz band-pass filtering of raw LFP data.
% Adapted from code by Brad E. Pfeiffer; modified by Mengni Wang.

if nargin<2 | isempty(LFP_Frequency)
    LFP_Frequency=2500;
end

% The following values are used to build the bandpass filter for theta detection
Stop_Low=4;                
Pass_Low=5;                % Some papers use as low as 4 Hz as the low cutoff
Pass_High=100;              % Some papers use as high as 12 Hz as the high cutoff
Stop_High=105;              
Stop_Band_Attenuation_One=80;
Pass_Band=1;
Stop_Band_Attenuation_Two=80;
Filter_Design_=fdesign.bandpass(Stop_Low, Pass_Low, Pass_High, Stop_High, Stop_Band_Attenuation_One, Pass_Band, Stop_Band_Attenuation_Two, LFP_Frequency);
LFP_Filter=design(Filter_Design_,'butter');  %'equiripple' and 'cheby1' and 'cheby2' also work, but 'butter' was generally faster and gave similar results
Filtered_LFP_Data=[];
Filtered_LFP_Data=filter(LFP_Filter,raw_lfp);
Filtered_LFP_Data=Filtered_LFP_Data(end:-1:1);    % Zero-phase filtering: filter, flip, filter again, flip back (filtfilt does not work with these filters)
Filtered_LFP_Data=filter(LFP_Filter,Filtered_LFP_Data);
Filtered_LFP_Data=Filtered_LFP_Data(end:-1:1);