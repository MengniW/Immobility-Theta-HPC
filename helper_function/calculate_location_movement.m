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