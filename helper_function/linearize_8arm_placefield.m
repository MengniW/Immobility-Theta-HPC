function [linear_field,linear_field_pos,fieldinfo,linear_field_change,position_1d]=linearize_8arm_placefield(Field_Data,maze1d,position)

% Linearize 8-arm PLACE-FIELD maps onto a 1D arm coordinate.
%   Field_Data - stack of 2D place-field maps; maze1d - maze bin table;
%   position - 2D positions.
%   Outputs: linear_field, linear_field_pos, fieldinfo, linear_field_change, position_1d.
% Mengni Wang, 07/2024, UCSD
binsize=2;num=size(Field_Data,3);
fielddata2=zeros(num,size(maze1d,1));
for i=1:num
    a=squeeze(Field_Data(:,:,i));
    fielddata2(i,:)=a(:);
end
maze1d_field=fielddata2(:,maze1d(:,1)>0);
maze1d_position=maze1d(maze1d(:,1)>0,2:3);
maze1d_angle=angle_to_right(maze1d_position);
maze1d_armid=round(rem(630-maze1d_angle,360)/45)+1;% arm id
maze1d_armid(maze1d_armid==9)=1;
arm_angle=zeros(8,1);
for i=1:8
    ind=maze1d_armid==i;
    arm_angle(i)=round(circ_meand(maze1d_angle(ind)));
end
maze1d_dis=vecnorm(maze1d_position,2,2);
maze1d_angledif=arm_angle(maze1d_armid)-maze1d_angle;
maze1d_disarm=maze1d_dis.*cosd(maze1d_angledif);
linear_field=zeros(num,50,8);
for i=1:8
    for p=1:50
        ind= maze1d_armid==i & ceil(maze1d_disarm/binsize)==p ;
        linear_field(:,p,i)=nanmean(maze1d_field(:,ind),2);
    end
end
linear_field_pos=[];
linear_field_pos(:,1)=nanmean(nanmean(linear_field(:,1:15,:),3),2);
linear_field_pos(:,2:9)=squeeze(nanmean(linear_field(:,16:end,:),2));

if nargin==3 & ~isempty(position)
    position_angle=angle_to_right(position);
    position_armid=round(rem(630-position_angle,360)/45)+1;% arm id
    position_armid(position_armid==9)=1;
    position_dis=vecnorm(position,2,2);
    position_angledif=arm_angle(position_armid)-position_angle;
    position_disarm=position_dis.*cosd(position_angledif);
    position_1d=[position_armid,min(50,ceil(position_disarm/binsize))];
else
    position_1d=[];
end

if nargout>2
linear_field_outchange=zeros(size(linear_field));smoothbinn=3;
for p=1:50
    if p<smoothbinn
        linear_field_outchange(:,p,:)=nanmean(linear_field(:,p+1:p+smoothbinn,:),2)-nanmean(linear_field(:,1:p,:),2);
    elseif p>50-smoothbinn
        linear_field_outchange(:,p,:)=nanmean(linear_field(:,p+1:end,:),2)-nanmean(linear_field(:,p-smoothbinn+1:p,:),2);
    else
        linear_field_outchange(:,p,:)=nanmean(linear_field(:,p+1:p+smoothbinn,:),2)-nanmean(linear_field(:,p-smoothbinn+1:p,:),2);
    end
end
linear_field_inchange=zeros(size(linear_field));smoothbinn=3;
for p=1:50
    if p<smoothbinn+1
        linear_field_inchange(:,p,:)=nanmean(linear_field(:,1:p-1,:),2)-nanmean(linear_field(:,p:p+smoothbinn-1,:),2);
    elseif p>50-smoothbinn
        linear_field_inchange(:,p,:)=nanmean(linear_field(:,p-smoothbinn:p-1,:),2)-nanmean(linear_field(:,p:end,:),2);
    else
        linear_field_inchange(:,p,:)=nanmean(linear_field(:,p-smoothbinn:p-1,:),2)-nanmean(linear_field(:,p:p+smoothbinn-1,:),2);
    end
end
linear_field_change=cat(4,linear_field_outchange,linear_field_inchange);
% below for field center
if 0   % field-center metrics (not used)
    fieldinfo=zeros(num,6);
    [M,I]=max(maze1d_field,[],2);
    fieldinfo(:,1:2)=maze1d_position(I,:);
    field_angle=angle_to_right(fieldinfo(:,1:2));
    field_armid=round(rem(630-field_angle,360)/45)+1;% arm id
    field_armid(field_armid==9)=1;
    field_dis=vecnorm(fieldinfo(:,1:2),2,2);
    field_angledif=arm_angle(field_armid)-field_angle;
    field_disarm=field_dis.*cosd(field_angledif);
    fieldinfo(:,3)=field_armid;
    fieldinfo(:,4)=ceil(field_disarm/binsize);
    fieldinfo(:,5)=field_armid;
    indcenter=field_disarm<30;
    fieldinfo(indcenter,5)=0;
    fieldinfo(:,6)=M;
else
    fieldinfo=zeros(num,6);
    for i=1:size(linear_field,1)
        a=squeeze(linear_field(i,:,:));
        [Mp,Ip]=max(a,[],1);
        [Ma,Ia]=max(Mp);
        A=squeeze(Field_Data(:,:,i));
        [M,I] = max(A(:));
        [I_row, I_col] = ind2sub(size(A),I);% corresponding to position data's 2nd and 3rd column
        fieldinfo(i,:)=[Ma,Ia,Ia,Ip(Ia),I_col*binsize-110-binsize/2,I_row*binsize-110-binsize/2]; % peak firing rate | arm or center | arm id | peak dis | peak x pos cm | peak y pos cm |
    end
    indcenter=fieldinfo(:,4)<=15;
    fieldinfo(indcenter,2)=0;
end

if 0   % per-unit check plot (disabled)
figure;
for i=1:num
    subplot(1,2,1);
    imagesc([-110 110],[-110 110],Field_Data(:,:,i));hold on;plot(fieldinfo(i,1),fieldinfo(i,2),'r+');
    subplot(1,2,2);
    imagesc(squeeze(linear_field(i,:,:)));hold on;plot(fieldinfo(i,3),fieldinfo(i,4),'r+');
    title(num2str(i));
    pause;clf;
end
end
end
end
function angle=angle_to_right(coordinates)

% this function is to calculate angles in [0, 360) degrees between the input: n-by-2 coordinates,
% (each row is coordinate in two-dimensional plane) from direction (1,0)
% anti-clockwise in corresponding rows.
% Mengni Wang, 3/15/2022, UCSD

if size(coordinates,2)~=2
    disp('Error! Input of angle_to_right function should be in n-by-2!');
else
    n=size(coordinates,1);
    refvec=[ones(n,1),zeros(n,1)];
    angle=acosd(dot(coordinates,refvec,2)./vecnorm(coordinates,2,2));
    angle(coordinates(:,2)<0)=360-angle(coordinates(:,2)<0);
    angle(isnan(angle))=0;
end
end