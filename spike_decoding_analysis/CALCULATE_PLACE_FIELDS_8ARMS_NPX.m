function CALCULATE_PLACE_FIELDS_8ARMS_NPX(savedir,position0)
% 2-D and directional place fields of each unit for one session (step 2 of
% spike_decoding_two_methods). Input: savedir (session folder) with
% Spike_Data_decode_trial_sleepbox and Position_Data_Maze. Output:
% Field_Data_trial_sleepbox.mat in that folder.
%
% Adapted from code by Brad E. Pfeiffer; modified by Mengni Wang.
%
% If the user did not fully define the input variables, the most likely
% values are either searched for or automatically provided.
if nargin<2
    position0=110;
end
Bin_Size=2;
Velocity_Cutoff=10;
Firing_Rate_Cutoff=0.001;
dt=0.0335;

% This section calculates the 2-dimensional place fields
cd(savedir);
load('Spike_Data_decode_trial_sleepbox.mat', 'spike_trial','unit_decode');
spike_trial(:,5)=spike_trial(:,7);spikedata=spike_trial;
unit_metric_decode=unit_decode;
load Position_Data_Maze.mat

x=Position_Data(:,2);
y=Position_Data(:,3);
[Velocity,vel_angle,locdis,loc_angle,locdis_change]=calculate_location_movement(Position_Data);
locdis=smoothdata(locdis,'gaussian',50);

% This eliminates all position and spike data where the rat was moving
% slower than the Velocity_Cutoff, then bins the position information.
positionbin=ceil(([x,y]+position0)/Bin_Size);
binnum=ceil(position0*2/Bin_Size);

% Here, the total time spent moving in each position bin is calculated
Time_In_Position=zeros(binnum);
for i=1:binnum
    for j=1:binnum
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity>=Velocity_Cutoff ;
        Time_In_Position(j,i)=sum(ind);
    end
end
Time_In_Position=Time_In_Position*dt;

% Here, the number of spikes in each position bin is calculated for each cell
spikedata(:,7)=positionbin(spikedata(:,5),1);
spikedata(:,8)=positionbin(spikedata(:,5),2);
% Spikes outside the +/-position0 grid are dropped (no occupancy is counted there).
ind=min(spikedata(:,7:8),[],2)>0 & max(spikedata(:,7:8),[],2)<=binnum;
if ~all(ind)
    warning('CALCULATE_PLACE_FIELDS_8ARMS_NPX:outsideGrid', ...
        '%d of %d spikes fall outside the +/-%g cm position grid and are excluded.', ...
        sum(~ind),numel(ind),position0);
end
spikedata=spikedata(ind,:);
spikedata(:,9)=Velocity(spikedata(:,5));
Spikes_In_Position=zeros(binnum,binnum,size(unit_metric_decode,1));
for N=1:size(spikedata,1)
    if spikedata(N,9)>=Velocity_Cutoff
        Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2))=Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2))+1;
    end
end

% Here, the actual firing rate (spikes/time) is calculated and saved as Field_Data
Firing_Rate_In_Position=zeros(size(Spikes_In_Position));
for N=1:size(Spikes_In_Position,3)
    Firing_Rate_In_Position(:,:,N)=Spikes_In_Position(:,:,N)./Time_In_Position;
end
Firing_Rate_In_Position( isnan(Firing_Rate_In_Position) )=0;
Firing_Rate_In_Position( isinf(Firing_Rate_In_Position) )=0;
Smoothed_Firing_Rate=Firing_Rate_In_Position;
Field_Data_raw=Firing_Rate_In_Position;
Two_D_Filter=fspecial('gaussian',[20 20]*3,2);  %This is a gaussian filter with a kernel St. Dev. of 2 bins (4 cm) that filters out to 10 bins in all directions (20 cm)
for N=1:size(Firing_Rate_In_Position,3),
    Smoothed_Firing_Rate(:,:,N)=filter2(Two_D_Filter,Firing_Rate_In_Position(:,:,N));
end
%Smoothed_Firing_Rate(find(isnan(Smoothed_Firing_Rate)))=0;%Smoothed_Firing_Rate(find(Smoothed_Firing_Rate<0))=0;
Field_Data=Smoothed_Firing_Rate;

% below calculate basic properties of place fields
field_property=[];
for N=1:size(Firing_Rate_In_Position,3)
    a=Field_Data(:,:,N);
    field_property(N,1)=max(a(:)); % peak field rate
    field_property(N,2)=sum(a(:)>max(a(:))*0.1)*4; % field size: cm^2
    field_property(N,3)=1-mean(a(:)>=0); % proportion of abnormal value
end

% below calculate information rate for each cell
probx =Time_In_Position./sum(Time_In_Position(:));
spatial_info=[];
for i=1:size(Field_Data,3)
    A=squeeze(Field_Data(:,:,i));
    clear F;F=sum(sum(probx.*A));
    if F>0
        a=log2(A/F);a(find(A==0))=0;
        spatial_info(i)=sum(sum(probx.*A.*a))/F;
    else
        spatial_info(i)=0;
    end
end
spatial_info=spatial_info(:);
field_property(:,4)=spatial_info;

% below calculate directional field map on arms
% Here, the total time spent moving in each position bin is calculated
base_radium=24;
Time_In_Position=zeros(binnum,binnum,2); % out\in-bound
for i=1:binnum
    for j=1:binnum
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity>=Velocity_Cutoff & locdis>=base_radium & locdis_change>0 ;
        Time_In_Position(j,i,1)=sum(ind);
        ind= positionbin(:,1)==i & positionbin(:,2)==j & Velocity>=Velocity_Cutoff & locdis>=base_radium & locdis_change<0 ;
        Time_In_Position(j,i,2)=sum(ind);
    end
end
Time_In_Position=Time_In_Position*dt;

% Here, the number of spikes in each position bin is calculated for each cell
spikedata(:,10)=locdis(spikedata(:,5));
spikedata(:,11)=locdis_change(spikedata(:,5));
Spikes_In_Position=zeros(binnum,binnum,size(unit_metric_decode,1),2);
for N=1:size(spikedata,1)
    if spikedata(N,9)>=Velocity_Cutoff & spikedata(N,10)>=base_radium & spikedata(N,11)>0 
        Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),1)=Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),1)+1;
    elseif spikedata(N,9)>=Velocity_Cutoff & spikedata(N,10)>=base_radium & spikedata(N,11)<0 
        Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),2)=Spikes_In_Position(spikedata(N,8),spikedata(N,7),spikedata(N,2),2)+1;
    end
end

% Here, the actual firing rate (spikes/time) is calculated and saved as Field_Data
Firing_Rate_In_Position=zeros(size(Spikes_In_Position));
for N=1:size(Spikes_In_Position,3)
    for i=1:2
        Firing_Rate_In_Position(:,:,N,i)=Spikes_In_Position(:,:,N,i)./Time_In_Position(:,:,i);
    end
end
Firing_Rate_In_Position( isnan(Firing_Rate_In_Position) )=0;
Firing_Rate_In_Position( isinf(Firing_Rate_In_Position) )=0;
Smoothed_Firing_Rate=Firing_Rate_In_Position;
Field_Data_Directional_raw=Firing_Rate_In_Position;
Two_D_Filter=fspecial('gaussian',[20 20],2);  %This is a gaussian filter with a kernel St. Dev. of 2 bins (4 cm) that filters out to 10 bins in all directions (20 cm)
for N=1:size(Firing_Rate_In_Position,3)
    for i=1:2
        Smoothed_Firing_Rate(:,:,N,i)=filter2(Two_D_Filter,Firing_Rate_In_Position(:,:,N,i));
    end
end
%Smoothed_Firing_Rate(find(isnan(Smoothed_Firing_Rate)))=0;
%Smoothed_Firing_Rate(find(Smoothed_Firing_Rate<0))=0;
Field_Data_Directional=Smoothed_Firing_Rate;

peakfirerate_directional=[];
for N=1:size(Firing_Rate_In_Position,3)
    peakfirerate_directional(N,:)=[ max(max(Field_Data(:,:,N))), max(max(Field_Data_raw(:,:,N))), max(max(Field_Data_Directional(:,:,N,1))),max(max(Field_Data_Directional(:,:,N,2))), max(max(Field_Data_Directional_raw(:,:,N,1))),max(max(Field_Data_Directional_raw(:,:,N,2)))  ];
end
cd(savedir);save('Field_Data_trial_sleepbox','Field_Data','Field_Data_raw','Field_Data_Directional','Field_Data_Directional_raw','field_property','peakfirerate_directional');
disp(['Place field analysis completed for ',num2str(size(Field_Data,3)),' Units!']);
if 0   % per-unit visual check: field, waveform, ISI histogram
    load("Spike_Data.mat",'spike');
    figure;
for i=1:size(Field_Data,3)
    subplot(1,3,1);
    imagesc(Field_Data(:,:,i));
    title(num2str([i,field_property(i,:)],2));
    subplot(1,3,2);plot(unit_waveform_decode(i,:));
    ind=spike(:,6)==i;
    subplot(1,3,3);histogram(spike(ind,4));title(unit_metric_decode(i,10));
    pause(0.2);clf;
end
end