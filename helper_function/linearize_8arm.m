function [linear_maze,linear_pos,linear_maze_rat]=linearize_8arm(decodedata,maze1d,deseq)

% Linearize 8-arm DECODED data onto a 1D arm coordinate.
%   decodedata - 2D decoded posterior over maze bins; maze1d - maze bin table;
%   deseq - decoded sequence with position.
%   Outputs: linear_maze, linear_pos, linear_maze_rat.
% Mengni Wang, 04/2024, UCSD
binsize=2;num=size(decodedata,1);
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
%maze1d_linearbin=zeros(size(maze1d,1),2);
linear_maze=zeros(num,50,8);
for i=1:8
    for p=1:50
        ind= maze1d_armid==i & ceil(maze1d_disarm/binsize)==p ;
        linear_maze(:,p,i)=mean(decodedata(:,ind),2);
        %maze1d_linearbin(ind,:)=[i,p];
    end
end
linear_maze=movmean(linear_maze,5,2,"omitnan");

if nargin==3
    linear_pos=zeros(size(deseq,1),4);
    istrial=size(deseq,2)>=3;
    if istrial
    % below for actual position
    deseq_angle=angle_to_right(deseq(:,2:3));
    deseq_armid=round(rem(630-deseq_angle,360)/45)+1;% arm id
    deseq_armid(deseq_armid==9)=1;
    deseq_dis=vecnorm(deseq(:,2:3),2,2);
    deseq_angledif=arm_angle(deseq_armid)-deseq_angle;
    deseq_disarm=deseq_dis.*cosd(deseq_angledif);
    linear_pos(:,1)=deseq_armid;
    linear_pos(:,2)=ceil(deseq_disarm/binsize);
    linear_pos(:,5)=deseq_armid;
    indcenter=(linear_pos(:,2)*binsize)<30;
    linear_pos(indcenter,5)=0;
    end
    % below for decoded position
    [M,I]=max(decodedata,[],2);
    deseq(:,4:5)=maze1d_position(I,:);
    deseq_angle_decode=angle_to_right(deseq(:,4:5));
    deseq_armid_decode=round(rem(630-deseq_angle_decode,360)/45)+1;% arm id
    deseq_armid_decode(deseq_armid_decode==9)=1;
    deseq_dis_decode=vecnorm(deseq(:,4:5),2,2);
    deseq_angledif_decode=arm_angle(deseq_armid_decode)-deseq_angle_decode;
    deseq_disarm_decode=deseq_dis_decode.*cosd(deseq_angledif_decode);
    linear_pos(:,3)=deseq_armid_decode;
    linear_pos(:,4)=ceil(deseq_disarm_decode/binsize);
    linear_pos(:,6)=deseq_armid_decode;
    indcenter=(linear_pos(:,4)*binsize)<30;
    linear_pos(indcenter,6)=0;
    if ~istrial
        linear_pos=linear_pos(:,[3:4,6]);
    end

    if nargout==3 & istrial
        linear_maze_rat=zeros(121,size(linear_pos,1));
        linearized_maze2=squeeze(sum(linear_maze,3));
        linearized_maze3=zeros(size(linearized_maze2));
        for i=1:size(linear_pos,1)
            a=squeeze(linear_maze(i,:,linear_pos(i,1)));
            linearized_maze3(:,i)=a;
        end
        linearized_maze4=(linearized_maze2-linearized_maze3);
        linearized_maze5=[linearized_maze4(end:-1:1,:);linearized_maze3];
        binN=60;centerbin=61;
        for i=1:size(linear_pos,1)
            ratbin=linear_pos(i,2)+60;
            startbin=max(1,ratbin-binN);
            endbin=min(120,ratbin+binN);
            a=linearized_maze5(:,i);
            linear_maze_rat(centerbin+startbin-ratbin:centerbin+endbin-ratbin,i)=a(startbin:endbin);
        end
    end
end
if 0   % rat-centered realignment (not used)
binN=25;centerbin=31;
    dedata1_rat=zeros(centerbin*2-1,size(dedataall1,2));
    for i=1:size(dedataall1,2)
        armid=deseqall1(i,17);
        ind0=maze1d_armid==armid;
        A=zeros(size(PositionBasis,1),1);A(maze1d(:,1)>0)=dedataall1(:,i).*ind0;
        Be = reshape(A,length(y),length(x));
        J = imrotate(Be,deseqall1(i,20),'bilinear','crop');
        a=sum(J(:,56:end),1)';ratbin=round(deseqall1(i,19)/binsize);
        startbin=max(1,ratbin-binN);
        endbin=min(55,ratbin+binN);
        dedata1_rat(centerbin+startbin-ratbin:centerbin+endbin-ratbin,i)=a(startbin:endbin);
    end
end