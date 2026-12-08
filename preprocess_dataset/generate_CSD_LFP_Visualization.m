% generate_CSD_LFP_Visualization.m
% -----------------------------------------------------------------------------
% Dorsal hippocampal current source density (CSD) and reference LFP, per session:
% 5-100 Hz band-pass of each reference LFP channel (LFPfilt), then a 5-point CSD
% kernel across the dorsal hippocampal channels [ch1 ch2].
%
% Inputs (per session): LFP_CSD, SessionSet16.
% Output: CSD_LFP_Visualization_reproduce in the session folder (CSDall [channel x
%   time], channels, lfp, lfptime). Regenerates the basic dataset
%   CSD_LFP_Visualization (the _reproduce suffix keeps the original); not needed to
%   reproduce the figures.
% Requires: Signal Processing toolbox.
% -----------------------------------------------------------------------------
clear all;close all;
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');

% dCA1 pyramidal-layer channel per session (order of SessionSet16).
dCA1_pyr_channel=[133,137,138,133,149,149,140,141,129,134,116,116,109,113,127,122];

for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('LFP_CSD','lfpcsd_ref','lfptime','LFP_Frequency','channelcsd','Not_HPC');

    % Filtered_LFP: 5-100 Hz bandpass of the reference LFP, one channel at a time.
    Filtered_LFP=[];
    for i=1:size(lfpcsd_ref,2)
        Filtered_LFP(:,i)=LFPfilt(lfpcsd_ref(:,i),LFP_Frequency);
    end
    v=[-0.23,-0.08,0.62,-0.08,-0.23];
    ch1=Not_HPC(end)+1;ch2=min(dCA1_pyr_channel(in)+5,size(channelcsd,1));
    lfp=lfpcsd_ref(:,ch1+2:ch2-2);
    chn=ch2-ch1+1;CSDall=zeros(chn-4,size(Filtered_LFP,1));
    csdlfp=Filtered_LFP(:,ch1:ch2);clear Filtered_LFP
    for t=1:size(csdlfp,1)
        u=csdlfp(t,:);
        CSDall(:,t) = conv(u,v,'valid');
    end
    channels=channelcsd(ch1+2:ch2-2,:);

    cd(savedir);save('CSD_LFP_Visualization_reproduce','CSDall','channels','lfp','lfptime','-v7.3');
    clear CSDall channels lfp lfptime lfpcsd_ref channelcsd Not_HPC LFP_Frequency csdlfp
    in
end
