function CALCULATE_PLACE_FIELDS_8ARMS_NPX_move_immobile_theta
% CALCULATE_PLACE_FIELDS_8ARMS_NPX_move_immobile_theta
% -----------------------------------------------------------------------------
% Place fields for Supplementary Fig. 4. For each session and unit, builds 2-D
% firing-rate maps (2 cm bins, Gaussian-smoothed) in seven speed/state conditions.
% Ripple periods are excluded; a sample counts as theta if it falls inside a theta
% cycle (velocity < 10 cm/s).
%
% Conditions (last dimension, v = 1..7):
%   1  >= 10 cm/s (movement)
%   2  < 10 cm/s, theta          3  < 10 cm/s, non-theta non-SWR
%   4  <  5 cm/s, theta          5  <  5 cm/s, non-theta non-SWR
%   6  <= 1 cm/s, theta          7  <= 1 cm/s, non-theta non-SWR
%
% Inputs (per session): Spike_Data_decode_trial_sleepbox, theta_trough_trough_2_v4
%   (from theta_sequence_ripple_analysis), Ripple_Events_PAPER5, Position_Data_Maze,
%   SessionSet16.
% Output: Field_Data_move_immobile_theta per session (Field_Data, Field_Data_raw,
%   field_property = [peak rate, field size (cm^2), abnormal fraction, information
%   rate], unit_decode, spikedata).
% Requires: Image Processing toolbox.
%
% Adapted from code by Brad E. Pfeiffer; modified by Mengni Wang.
% -----------------------------------------------------------------------------

% Place-field parameters
position0=110;Bin_Size=2;Velocity_Cutoff=10;Firing_Rate_Cutoff=0.001;dt=0.0335;
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
% This section calculates the 2-dimensional place fields
for in=1:16
savedir=SessionSet16{in};
cd(savedir);
load('Ripple_Events_PAPER5.mat','ripples');
load('Spike_Data_decode_trial_sleepbox.mat', 'spike_trial','unit_decode');
load('theta_trough_trough_2_v4','thetacycle');
load('Position_Data_Maze.mat');

ind=thetacycle(:,79)==0 & thetacycle(:,10)<10;
thetacycle=thetacycle(ind,:);
ind1=ripples(:,10)<=10 & ripples(:,2)-ripples(:,1)>=0.035 & ripples(:,6)==1;
ripples=ripples(ind1,:);

spike_trial(:,8)=1;
for i=1:size(ripples,1)
    ind= spike_trial(:,1)>=ripples(i,1) & spike_trial(:,1)<=ripples(i,2) ;
    spike_trial(ind,8)=0;
end
spike_trial=spike_trial(spike_trial(:,8)==1,:);
spike_trial(:,10)=0;Position_Data(:,7)=0;
for i=1:size(thetacycle,1)
    ind= spike_trial(:,1)>=thetacycle(i,22) & spike_trial(:,1)<=thetacycle(i,23) ;
    spike_trial(ind,10)=1;
    ind= Position_Data(:,1)>=thetacycle(i,22) & Position_Data(:,1)<=thetacycle(i,23) ;
    Position_Data(ind,7)=1;
end
spike_trial(:,5)=spike_trial(:,7);spikedata=spike_trial;

x=Position_Data(:,2);
y=Position_Data(:,3);
Velocity=Position_Data(:,5);
    
% This eliminates all position and spike data where the rat was moving
% slower than the Velocity_Cutoff, then bins the position information.
positionbin=ceil(([x,y]+position0)/Bin_Size);
binnum=ceil(position0*2/Bin_Size);
positionbin_ripple=ceil((ripples(:,19:20)+position0)/Bin_Size);

% Here, the total time spent moving in each position bin is calculated
Time_In_Position=zeros(binnum,binnum,7);
for i=1:binnum
    for j=1:binnum
        % movement
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity>=Velocity_Cutoff ;
        Time_In_Position(j,i,1)=sum(ind)*dt;
        % <10 cm/s, theta
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity<Velocity_Cutoff & Position_Data(:,7)==1;
        Time_In_Position(j,i,2)=sum(ind)*dt;
        % <10 cm/s, non theta non swr
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity<Velocity_Cutoff & Position_Data(:,7)==0;
        indr= positionbin_ripple(:,1)==i & positionbin_ripple(:,2)==j & ripples(:,10)<Velocity_Cutoff ;
        Time_In_Position(j,i,3)=sum(ind)*dt-nansum(ripples(indr,2)-ripples(indr,1));
        % <5 cm/s, theta
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity<5 & Position_Data(:,7)==1;
        Time_In_Position(j,i,4)=sum(ind)*dt;
        % <5 cm/s, non theta non swr
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity<5 & Position_Data(:,7)==0;
        indr= positionbin_ripple(:,1)==i & positionbin_ripple(:,2)==j & ripples(:,10)<5 ;
        Time_In_Position(j,i,5)=sum(ind)*dt-nansum(ripples(indr,2)-ripples(indr,1));
        % <1 cm/s, theta
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity<=1 & Position_Data(:,7)==1;
        Time_In_Position(j,i,6)=sum(ind)*dt;
        % <1 cm/s, non theta non swr
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity<=1 & Position_Data(:,7)==0;
        indr= positionbin_ripple(:,1)==i & positionbin_ripple(:,2)==j & ripples(:,10)<=1 ;
        Time_In_Position(j,i,7)=sum(ind)*dt-nansum(ripples(indr,2)-ripples(indr,1));
    end
end

% Here, the number of spikes in each position bin is calculated for each cell
spikedata(:,7)=positionbin(spikedata(:,5),1);
spikedata(:,8)=positionbin(spikedata(:,5),2);
% Spikes outside the +/-position0 grid are dropped (no occupancy is counted there).
ind=min(spikedata(:,7:8),[],2)>0 & max(spikedata(:,7:8),[],2)<=binnum;
if ~all(ind)
    warning('CALCULATE_PLACE_FIELDS_8ARMS_NPX_move_immobile_theta:outsideGrid', ...
        'Session %d: %d of %d spikes fall outside the +/-%g cm position grid and are excluded.', ...
        in,sum(~ind),numel(ind),position0);
end
spikedata=spikedata(ind,:);
spikedata(:,9)=Velocity(spikedata(:,5));
Spikes_In_Position=zeros(binnum,binnum,size(unit_decode,1),7);
for N=1:size(spikedata,1)
    if spikedata(N,9)>=Velocity_Cutoff
        Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),1)=Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),1)+1;
    end
    if spikedata(N,9)<Velocity_Cutoff
        Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),3-spikedata(N,10))=Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),3-spikedata(N,10))+1;
    end
    if spikedata(N,9)<5
        Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),5-spikedata(N,10))=Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),5-spikedata(N,10))+1;
    end
     if spikedata(N,9)<=1
        Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),7-spikedata(N,10))=Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),7-spikedata(N,10))+1;
    end
end

% Here, the actual firing rate (spikes/time) is calculated and saved as Field_Data
Firing_Rate_In_Position=zeros(size(Spikes_In_Position));
for N=1:size(Spikes_In_Position,3)
    for v=1:7
        Firing_Rate_In_Position(:,:,N,v)=Spikes_In_Position(:,:,N,v)./Time_In_Position(:,:,v);
    end
end
Firing_Rate_In_Position( isnan(Firing_Rate_In_Position) )=0;
Firing_Rate_In_Position( isinf(Firing_Rate_In_Position) )=0;
Smoothed_Firing_Rate=Firing_Rate_In_Position;
Field_Data_raw=Firing_Rate_In_Position;
Two_D_Filter=fspecial('gaussian',[20 20]*3,2);  %This is a gaussian filter with a kernel St. Dev. of 2 bins (4 cm) that filters out to 10 bins in all directions (20 cm)
for N=1:size(Firing_Rate_In_Position,3)
    for v=1:7
        Smoothed_Firing_Rate(:,:,N,v)=filter2(Two_D_Filter,Firing_Rate_In_Position(:,:,N,v));
    end
end
%Smoothed_Firing_Rate(find(isnan(Smoothed_Firing_Rate)))=0;%Smoothed_Firing_Rate(find(Smoothed_Firing_Rate<0))=0;
Field_Data=Smoothed_Firing_Rate;

% below calculate basic properties of place fields
field_property=[];
for N=1:size(Firing_Rate_In_Position,3)
    for v=1:7
        a=Field_Data(:,:,N,v);
        field_property(N,1,v)=max(a(:)); % peak field rate
        field_property(N,2,v)=sum(a(:)>max(a(:))*0.1)*4; % field size: cm^2
        field_property(N,3,v)=1-mean(a(:)>=0); % proportion of abnormal value
    end
end
% peak field rate| field size: cm^2 | proportion of abnormal value | info
% rate
% below calculate information rate for each cell
spatial_info=[];
for v=1:7
probx =Time_In_Position(:,:,v)/sum(sum(Time_In_Position(:,:,v),1),2);
for i=1:size(Field_Data,3)
    A=squeeze(Field_Data(:,:,i,v));
    clear F;F=sum(sum(probx.*A));
    if F>0
        a=log2(A/F);a((A==0))=0;
        spatial_info(i,v)=sum(sum(probx.*A.*a))/F;
    else
        spatial_info(i,v)=nan;
    end
end
end
field_property(:,4,:)=spatial_info;
cd(savedir);save('Field_Data_move_immobile_theta','Field_Data','Field_Data_raw','field_property','unit_decode','spikedata','-v7.3');
disp(['Place field analysis completed for ',num2str([in,size(Field_Data,3)]),' Units!']);
clear spikedata unit_decode Field_Data Field_Data_raw field_property spike_trial ripples Position_Data
end