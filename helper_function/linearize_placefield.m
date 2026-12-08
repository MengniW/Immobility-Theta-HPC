function [linearized_maze,fieldpeak_global,fieldpeak]=linearize_placefield(Field_Data)

% Linearize 2D place-field maps to a 1D arm coordinate. The grid follows the maps:
% n bins of 2 cm centered on -(n-1):2:(n-1) cm, as built by
% CALCULATE_PLACE_FIELDS_8ARMS_NPX* (110 bins, centers at +/-109 cm).
%   Field_Data - stack of 2D place-field maps, square in the first two dimensions.
%   Outputs: linearized_maze, fieldpeak_global, fieldpeak.
% Mengni Wang, 04/2024, UCSD
binsize=2;
assert(size(Field_Data,1)==size(Field_Data,2), ...
    'linearize_placefield: maps must be square, got %dx%d.',size(Field_Data,1),size(Field_Data,2));
binmax=(size(Field_Data,1)-1)*binsize/2;
x = -binmax:binsize:binmax;
y = -binmax:binsize:binmax;
[X,Y] = meshgrid(x,y);
maze1d_position=[X(:),Y(:)]; % x,y

num=size(Field_Data,3);
Field_Data2=[];
for N=1:size(Field_Data,3)
    A=Field_Data(:,:,N);
    Field_Data2(:,N)=A(:);
end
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
linearized_maze=zeros(num,50,8);
for i=1:8
    for p=1:50
        ind= maze1d_armid==i & ceil(maze1d_disarm/binsize)==p ;
        linearized_maze(:,p,i)=squeeze(nanmean(Field_Data2(ind,:),1));
    end
end
linearized_maze=movmean(linearized_maze,5,2,"omitnan");
fieldpeak=[];
for i=1:8
    [M,I]=max(linearized_maze(:,:,i),[],2);
    fieldpeak(:,i,1:2)=[M,I];
    [M,I]=max(linearized_maze(:,15:50,i),[],2);
    fieldpeak(:,i,4:5)=[M,I+14];
end
fieldpeak(:,:,3)=squeeze(nanmean(linearized_maze,2));
fieldpeak(:,:,6)=squeeze(nanmean(linearized_maze(:,15:50,:),2));

% below for global peak position
fieldpeak_global=[];fieldpeakglobal=[];
[M,I]=max(Field_Data2,[],1);
fieldpeakglobal(:,1:2)=maze1d_position(I,:);
fieldpeak_angle=angle_to_right(fieldpeakglobal(:,1:2));
fieldpeak_armid=round(rem(630-fieldpeak_angle,360)/45)+1;% arm id
fieldpeak_armid(fieldpeak_armid==9)=1;
fieldpeak_dis=vecnorm(fieldpeakglobal(:,1:2),2,2);
fieldpeak_angledif=arm_angle(fieldpeak_armid)-fieldpeak_angle;
fieldpeak_disarm=fieldpeak_dis.*cosd(fieldpeak_angledif);
fieldpeak_global(:,1)=fieldpeak_armid;
fieldpeak_global(:,2)=ceil(fieldpeak_disarm/binsize);
fieldpeak_global(:,3)=fieldpeak_armid;
indcenter=(fieldpeak_global(:,2)*binsize)<=30;
fieldpeak_global(indcenter,3)=0;