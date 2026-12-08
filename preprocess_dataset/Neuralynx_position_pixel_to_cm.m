function Neuralynx_position_pixel_to_cm(savedir,poscenter)
% Convert the Neuralynx maze position from pixels to centimeters, per session.
% Loads Position_Data_Raw and Data_Info from savedir, keeps maze samples, fills
% blank ([0 0]) tracking gaps, recenters on the maze center and scales to cm.
%   Inputs : savedir   - session folder
%            poscenter - [x y] maze center in pixels (optional; picked by eye, see below)
%   Saves  : Position_Data_Maze_reproduce.mat (Position_Data, PositionData, trialepoch,
%            sleep, poscenter) in the session folder. The _reproduce suffix keeps the
%            basic dataset Position_Data_Maze unchanged.
%
% Picking poscenter (rats 1142 and later; rats 1138, 1140 and 1141 use a fixed
% mazecenter):
%   1. Call with savedir only. The first figure shows the raw trajectory and its mean.
%   2. Read the maze center off the plot. The mean is not a substitute: it is off
%      center unless occupancy is equal across the eight arms.
%   3. Call again with that [x y]. Subplot 3 marks it 'k+' next to the mean 'ro'.
% If poscenter is omitted, the mean is used. The value used is saved in the output.

if nargin==1
    poscenter=[];
end
cd(savedir);
load('Position_Data_Raw.mat');
load('Data_Info.mat','ratid','record_day');
dtpos=median(diff(Position_Data_Raw(:,1)));
Position_Data_Raw=Position_Data_Raw(Position_Data_Raw(:,4)>0,:); % throw away non maze data
Position_Data_Raw(:,6)=0 ;
% remove data that falls into [0 0]
disp([num2str(mean(Position_Data_Raw(:,2)==0,1)*100,2),'% of position data is blank!']);

posmean=mean(Position_Data_Raw(:,2:3),1);
if isempty(poscenter)
    figure;
    plot(Position_Data_Raw(:,2),Position_Data_Raw(:,3),'.');hold on;plot(posmean(1),posmean(2),'ro');
    legend('Rat Position','Position Mean');
    xlabel('Pixel');ylabel('Pixel');title('Please check maze center position : ');
end

figure;
for i=1%:2
    ind=Position_Data_Raw(:,1+i)==0;
    dif=diff(ind);
    dif(end+1)=dif(end);
    startind=find(dif==1)+1;
    endind=find(dif==-1);
    if dif(1)==1
        startind=[1;startind];
    end
    if dif(end)==1
        endind=[endind;length(dif)];
    end
    blanksegment=[startind,endind,endind-startind+1];
    subplot(2,4,1);hold on;histogram(blanksegment(:,3)*dtpos);xlabel('Blank Length (s)');ylabel('Blank Segment N');
    title('Need exclude long blank position data :');
    for j=1:size(blanksegment,1)
        Position_Data_Raw(blanksegment(j,1):blanksegment(j,2),2)=Position_Data_Raw(blanksegment(j,1)-1,2);
        Position_Data_Raw(blanksegment(j,1):blanksegment(j,2),3)=Position_Data_Raw(blanksegment(j,1)-1,3);
        Position_Data_Raw(blanksegment(j,1):blanksegment(j,2),5+i)=blanksegment(j,3);
    end
end
posmean=mean(Position_Data_Raw(:,2:3),1);
if isempty(poscenter)
    poscenter=posmean;
end
subplot(2,4,3);
plot(Position_Data_Raw(:,2),Position_Data_Raw(:,3),'.');
hold on;plot(posmean(1),posmean(2),'ro');
%hold on;plot(mazecenter(1),mazecenter(2),'m*');hold on;plot(poscenter(1),poscenter(2),'k+');
%legend('Rat Position','Position Mean','Maze Center','Selected Maze Center');
xlabel('Pixel');ylabel('Pixel');title('Please check maze center position : ');

if ratid==1138 | ratid==1140 | ratid==1141 
    mazecenter=[439,234];%pixel
    poscenter=mazecenter;
    pixel_to_cm_xr=0.4245; %cm/pixel
    pixel_to_cm_xl=0.4045; %cm/pixel
    pixel_to_cm_yu=0.4404; %cm/pixel
    pixel_to_cm_yd=0.4784; %cm/pixel
    Position_Data_Raw(:,2)=Position_Data_Raw(:,2)-mazecenter(1);
    Position_Data_Raw(:,3)=Position_Data_Raw(:,3)-mazecenter(2);
    ind=Position_Data_Raw(:,2)>0;
    Position_Data_Raw(ind,2)=Position_Data_Raw(ind,2)*pixel_to_cm_xr;
    Position_Data_Raw(~ind,2)=Position_Data_Raw(~ind,2)*pixel_to_cm_xl;
    ind=Position_Data_Raw(:,3)>0;
    Position_Data_Raw(ind,3)=Position_Data_Raw(ind,3)*pixel_to_cm_yu;
    Position_Data_Raw(~ind,3)=Position_Data_Raw(~ind,3)*pixel_to_cm_yd;
    Position_Data_Raw(:,3)=-Position_Data_Raw(:,3);
elseif ratid>=1142 
    mazecenter=[360.8,216.2];% pixel
    pixel_to_cm_x=0.4230; % cm/pixel 
    pixel_to_cm_y=0.4716; % cm/pixel 
    Position_Data_Raw(:,2)=(Position_Data_Raw(:,2)-poscenter(1))*pixel_to_cm_x;
    Position_Data_Raw(:,3)=-(Position_Data_Raw(:,3)-poscenter(2))*pixel_to_cm_y;
end
Position_Data=Position_Data_Raw;
[Velocity,Position_Data]=CALCULATE_VELOCITY(Position_Data,1);
[velocity,vel_angle,locdis,loc_angle,locdis_change]=calculate_location_movement(Position_Data(:,1:3));
armidall=round(rem(630-loc_angle,360)/45)+1;armidall(armidall==9)=1;
Position_Data(:,5)=Velocity;

subplot(2,4,3);hold on;plot(mazecenter(1),mazecenter(2),'m*');
if ratid>=1142 
    hold on;plot(poscenter(1),poscenter(2),'k+');
end
legend('Rat Position','Position Mean','Maze Center','Selected Maze Center');

subplot(2,4,2);ind=Position_Data(:,6)>0;histogram(armidall(ind));
xlabel('Arm with Empty Position Value');ylabel('Data N');title('Arm 5 end was cut off; if other arm, issue: ');

typenum=8;typeindex=[typenum:-1:1]*floor(256/typenum);
plotcolors=colormap(turbo);
plotcolors=plotcolors(typeindex,:);
subplot(2,4,4);
for i=1:8
    ind=armidall==i;
    hold on;plot(Position_Data(ind,2),Position_Data(ind,3),'.','Color',plotcolors(i,:));
    xlim([-110 110]);ylim([-110 110]);
end
hold on;plot(0,0,'k+');xlabel('Position X (cm)');ylabel('Position Y (cm)');title('Processed Position Data');
legend('Arm 1','Arm 2','Arm 3','Arm 4','Arm 5','Arm 6','Arm 7','Arm 8');

subplot(2,4,5);histogram(Velocity);xlabel('Velocity (cm/s)');ylabel('Data N');
subplot(2,4,6);histogram(Position_Data(:,2));hold on;histogram(Position_Data(:,3));
xlabel('Position (cm)');ylabel('Data N');legend('X','Y');
subplot(2,4,7);histogram(loc_angle);hold on;histogram(loc_angle(locdis>40));
xlabel('Position Angle');ylabel('Data N');title([num2str(ratid),' ',record_day]);legend('loc angle','loc>40, angle');

figure_title='Neuralynx_Position_Process';
annotation('textbox', [0.5, 1, 0, 0], 'string', figure_title);
set(findall(gcf, 'Type', 'Line'),'LineWidth',2,'MarkerSize', 8);set(gcf,'color','w');set(findobj(gcf,'type','axes'),'FontSize',10);
save_figure(figure_title);

trialepoch(:,4)=0; % percent of time with blank position data for each trial
for i=1:size(trialepoch,1)
    ind=Position_Data(:,4)==i;
    trialepoch(i,4)=max(Position_Data(ind,6))*dtpos;%max(max(Position_Data(ind,6:7),[],1))*dtpos;
end
% below add distance and arm info to each position timestamp
Position_Data(:,7)=vecnorm(Position_Data(:,2:3),2,2); % distance to center
Position_Data(:,8)=armidall; % arm id
% below save position data with struct, new since 06/28/2025
PositionData=[];
PositionData.time=Position_Data(:,1);
PositionData.xpos=Position_Data(:,2);
PositionData.ypos=Position_Data(:,3);
PositionData.trialid=Position_Data(:,4);
PositionData.velocity=Position_Data(:,5);
PositionData.ifblankdata=Position_Data(:,6);
PositionData.distance_to_center=Position_Data(:,7);
PositionData.armID=Position_Data(:,8);
PositionData.locdis_change=locdis_change;
cd(savedir);save('Position_Data_Maze_reproduce','Position_Data','PositionData','trialepoch','sleep','poscenter','-v7.3');
end

% below for child functions that are used in the program
function [Velocity,Position_Data]=CALCULATE_VELOCITY(Position_Data,fc)

% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% 
% This program takes the Position_Data input, which is a two-dimensional
% matrix in which each row is a timepoint, the first column is time, the
% second column is the X-position, and the third column is the Y-position.
% 
% The output, Velocity, is the same length as Position_Data, and provides a
% single velocity for every timepoint in Position_Data.
% 
% Adapted from code by Brad E. Pfeiffer; modified by Mengni Wang.
% 
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
if nargin<2
    fc=0;
end
% below smooth position data by applying a butter filter at cutoff frequency
% 1 Hz (means allowing signals from 0 to 1 Hz to pass)
if fc>0
fs=1/median(diff(Position_Data(:,1)));
[FilterA,FilterB]=butter(2,fc*2/fs);
Position_Data(:,2)=filtfilt(FilterA,FilterB,Position_Data(:,2));
Position_Data(:,3)=filtfilt(FilterA,FilterB,Position_Data(:,3));
end
% This section calculates various qualities, like velocity, from the
% position data.
Time_Change=diff(Position_Data(:,1));
Time_Change(end+1)=Time_Change(end);
Time_Change((Time_Change>(10*median(Time_Change))))=median(Time_Change); %This removes large time jumps (from sleep sessions)
% This filter smooths out the timepoints -- Neuralynx position timepoints
% aren't perfectly at a fixed rate. Without this smoothing step, the resulting
% velocities show significant artifactual oscillations.
[FilterA,FilterB]=butter(2,0.02);
Time_Change=filtfilt(FilterA,FilterB,Time_Change);
Time_Change((Time_Change<=0))=min(Time_Change((Time_Change>0)))/10;
X_Movement=diff(Position_Data(:,2));
X_Movement(end+1)=X_Movement(end);
Y_Movement=diff(Position_Data(:,3));
Y_Movement(end+1)=Y_Movement(end);
Distance_Moved=sqrt((X_Movement.^2)+(Y_Movement.^2));
Velocity=abs(Distance_Moved./Time_Change);
Velocity((Velocity<0))=0;

clear FilterA;
clear FilterB;
clear Distance Moved;
clear Time_Change;

end

function [velocity,vel_angle,locdis,loc_angle,locdis_change,velocity_accelerate,vel_angle_accelerate,loc_armid]=calculate_location_movement(Position_Data)

% to calculate an animal's instant velocity ('velocity'), movement angle
% ('vel_angle'), distance to center (locdis), and location angle ('loc_angle')
% Mengni Wang, 03/04/2022, UCSD

t=Position_Data(:,1);
x=Position_Data(:,2);
y=Position_Data(:,3);
% below to calculate animal's instant velocity
Time_Change=diff(t);
Time_Change(end+1)=Time_Change(end);
indt=find(Time_Change>=0.1);
X_Movement=diff(x);
X_Movement(end+1)=X_Movement(end);
Y_Movement=diff(y);
Y_Movement(end+1)=Y_Movement(end);
Distance_Moved=sqrt((X_Movement.^2)+(Y_Movement.^2));
velocity=abs(Distance_Moved./Time_Change);
velocity(indt)=0;
velocity=smoothdata(velocity,'gaussian',30);%Velocity=movmean(Velocity,30);
% below for velocity acceleration
velocity_accelerate=diff(velocity);
velocity_accelerate(end+1)=velocity_accelerate(end);
velocity_accelerate=velocity_accelerate./Time_Change;
velocity_accelerate(indt)=0;

% below velocity angle
refvec=[ones(length(velocity),1),zeros(length(velocity),1)];
pos_move=[X_Movement,Y_Movement];
vel_angle=acosd(dot(pos_move,refvec,2)./vecnorm(pos_move,2,2));
vel_angle(Y_Movement<0)=360-vel_angle(Y_Movement<0);
vel_angle(isnan(vel_angle))=0;
% below for velocity angle acceleration
vel_angle_accelerate=diff(vel_angle);
vel_angle_accelerate=vel_angle_accelerate+(vel_angle_accelerate<-180)*360-(vel_angle_accelerate>180)*360;
vel_angle_accelerate(end+1)=vel_angle_accelerate(end);
vel_angle_accelerate=vel_angle_accelerate./Time_Change;
vel_angle_accelerate(indt)=0;
%anglesmooth=movmean_angle(angle,15);

% below location distance to maze center and angle
refvec=[ones(length(x),1),zeros(length(x),1)];
pos_move=[x,y];    
locdis=vecnorm(pos_move,2,2);
loc_angle=acosd(dot(pos_move,refvec,2)./vecnorm(pos_move,2,2));
loc_angle(y<0)=360-loc_angle(y<0);
loc_angle(isnan(loc_angle))=0;

% below calculate locdis_change
locdis_change=diff(locdis);
locdis_change(end+1)=locdis_change(end);
%locdis_change=smoothdata(locdis_change,'gaussian',30);

loc_armid=round(rem(630-loc_angle,360)/45)+1;% arm id
loc_armid(loc_armid==9)=1;
end
