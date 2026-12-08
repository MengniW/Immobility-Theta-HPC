function InOutBound_Behavior_Analysis(in)
% -----------------------------------------------------------------------------
% InOutBound_Behavior_Analysis(in): splits the maze trajectory of session `in`
% (index in SessionSet16) into runs. Each arm visit is split into outbound, reward
% and inbound segments, plus the time between runs.
%
% Inputs (per session): Position_Data_Maze, Arm_Visit_Confirmed, SessionSet16.
% Output: InOutBound_Behavior_Analysis_reproduce in the session folder (pksets,
%   pos_behave_marker, inter_run, pkwander). Regenerates the basic dataset
%   InOutBound_Behavior_Analysis (the _reproduce suffix keeps the original); not
%   needed to reproduce the figures.
% Requires: Signal Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
%clear all;close all;set(0,'DefaultFigureColormap',feval('turbo'));in=16
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
savedir=SessionSet16{in};
velocity_cutoff=10;
cd(savedir);
load('Position_Data_Maze.mat'); 
t=Position_Data(:,1);
x=Position_Data(:,2);
y=Position_Data(:,3);
[velocity,vel_angle,locdis,loc_angle,locdis_change,~,vel_angle_accelerate]=calculate_location_movement(Position_Data);
loc_armid=round(rem(630-loc_angle,360)/45)+1;% arm id
loc_armid(loc_armid==9)=1;
load('Arm_Visit_Confirmed.mat');
pksets(:,14)=pksets(:,10)-pksets(:,5);% time duration outbound
pksets(:,15)=pksets(:,6)-pksets(:,12);% time duration inbound
pksets(:,20)=pksets(:,12)-pksets(:,10);% time duration reward

pksets(:,21:26)=0;pos_behave_marker=100*ones(size(t));
for i=1:size(pksets,1)
    ind= t>=pksets(i,5) & t<=pksets(i,10) ;
    ind1=find(ind,1);
    ind2=find(ind,1,'last');
    pos=[t(ind),velocity(ind),locdis(ind),locdis_change(ind)];
    ind30=find(pos(:,3)<=30,1,'last');
    indv=find( pos(1:ind30,4)<0 | pos(1:ind30,2)<velocity_cutoff ,1,'last');
%    indvel=find(pos(indv:end,2)>=velocity_cutoff,1);
    if ~isempty(indv)
        pksets(i,21)=(ind1+indv);
    else
        pksets(i,21)=ind1;
    end
    ind70=find(pos(:,3)>=70,1);
    pksets(i,22)=ind2;
    if ~isempty(ind70)
        indv=find(pos(ind70:end,2)<velocity_cutoff,1);
        if ~isempty(indv)
            pksets(i,22)=(ind1-3+ind70+indv);
        end
    end
    pos_behave_marker(ind1:pksets(i,21)-1)=.5;
    pos_behave_marker(pksets(i,21):pksets(i,22))=1;
    marker=pos_behave_marker(ind);
    pksets(i,25)=sum(marker==1 & pos(:,4)>=0 & pos(:,2)>=velocity_cutoff)/sum(marker==1);

    ind= t>=pksets(i,12) & t<=pksets(i,6) ;
    ind1=find(ind,1);
    ind2=find(ind,1,'last');
    pos=[t(ind),velocity(ind),locdis(ind),locdis_change(ind)];
    ind70=find(pos(:,3)>=70,1,'last');
    pksets(i,23)=ind1;
    if ~isempty(ind70)
        indv=find(pos(1:ind70,2)<velocity_cutoff,1,'last');
        if ~isempty(indv)
            pksets(i,23)=(ind1+indv);
        end
    end
    ind30=find(pos(:,3)<=30,1);
    indv=find( pos(ind30:end,2)<velocity_cutoff | pos(ind30:end,4)>0,1);
    if ~isempty(indv)
        pksets(i,24)=(ind1+ind30+indv-3);
    else
        pksets(i,24)=find(ind,1,'last');
    end
    pos_behave_marker(pksets(i,23):pksets(i,24))=-1;
    pos_behave_marker(pksets(i,24)+1:ind2)=-.5;
    marker=pos_behave_marker(ind);
    pksets(i,26)=sum(marker==-1 & pos(:,4)<=0 & pos(:,2)>=velocity_cutoff)/sum(marker==-1); 
    
    pos_behave_marker(pksets(i,22):pksets(i,23))=0;
end

if 0   % visual check of the trial segmentation
figure;
for i=1:size(trials,1)
    ind0=Position_Data(:,4)==trials(i,1);
    ind1=ind0 & pos_behave_marker(:,1)==.5;
    ind2=ind0 & pos_behave_marker(:,1)==1;
    ind3=ind0 & pos_behave_marker(:,1)==-.5;
    ind4=ind0 & pos_behave_marker(:,1)==-1;
    ind5=ind0 & pos_behave_marker(:,1)==0;

    %yyaxis left
    plot(t(ind0),locdis(ind0),'k.');hold on;
    plot(t(ind1),locdis(ind1),'bo');hold on;
    plot(t(ind2),locdis(ind2),'b.');hold on;
    plot(t(ind3),locdis(ind3),'ro');hold on;
    plot(t(ind4),locdis(ind4),'r.');hold on;
    plot(t(ind5),locdis(ind5),'g.');

    %yyaxis right;plot(t(ind0),locdis_change(ind0),'k.');hold on;
    title(i);
    pause;clf;
end

[B,I]=sort(pksets(:,26));
figure;
for j=1:100
    i=I(j);
    ind0= t>=pksets(i,5) & t<=pksets(i,6) ;
    ind00= t>=pksets(i,5)-10 & t<=pksets(i,6)+10 ;
    ind1=ind0 & pos_behave_marker==.5;
    ind2=ind0 & pos_behave_marker==1;
    ind3=ind0 & pos_behave_marker==-.5;
    ind4=ind0 & pos_behave_marker==-1;
    ind5=ind0 & pos_behave_marker==0;

    %yyaxis left
    plot(t(ind00),locdis(ind00),'m.');hold on;
    plot(t(ind0),locdis(ind0),'k.');hold on;
    plot(t(ind1),locdis(ind1),'bo');hold on;
    plot(t(ind2),locdis(ind2),'b.');hold on;
    plot(t(ind3),locdis(ind3),'ro');hold on;
    plot(t(ind4),locdis(ind4),'r.');hold on;
    plot(t(ind5),locdis(ind5),'g.');

    %yyaxis right;plot(t(ind0),locdis_change(ind0),'k.');hold on;
    title([i,pksets(i,25:26)]);
    pause;clf;

end
end

pkbouts=[];pkwander=[];   
pkbouts=[t(pksets(:,21:24)),locdis(pksets(:,21:24))];
pkwander=[pksets(:,5),t(pksets(:,21)),t(pksets(:,24)),pksets(:,6)];

%ind= pkbouts(:,5)<40 & pkbouts(:,6)>=70 & pkbouts(:,7)>=70 & pkbouts(:,8)<40 ;
%ind= pksets(:,8)<40 & pksets(:,9)<40 & pksets(:,11)>=70 & pksets(:,13)>=70 ;
%disp(['Exclude ',num2str(sum(ind==0)),' Arm Visit Out of ',num2str(length(ind))]);
inter_run=[];
for i=1:size(trials,1)
    pks=pksets(pksets(:,1)==trials(i,1),:);
    ind0=find(pksets(:,1)==trials(i,1),1)-1;
    pkwander1=pkwander(pksets(:,1)==trials(i,1),:);
    a=[];
    for j=1:size(pks,1)-1
        if pkwander1(j,4)==pkwander1(j+1,1)
            a(j,:)=[trials(i),ind0+j,pks(j,[2,7]),pkwander1(j,3:4),pkwander1(j+1,2),pks(j+1,[2,7])];
            % | 1.trial id | 2.pk id | 3.arm id | 4.visit id | 5.wander start time |
            % 6.wander closest time | 7.wander end time | 8.post arm id | 9.post visit id | 
        else
            a(j,:)=0; 
        end
    end
    inter_run=[inter_run;a];
end

pos_behave_marker=-100*ones(length(t),2);
% | 1.behave marker | 2.related pkrun or inter id | 
for i=1:size(pksets,1)
    pos_behave_marker(pksets(i,22):pksets(i,23),1)=0; % reward
    pos_behave_marker(pksets(i,21):pksets(i,22),1)=1; % outbound run
    pos_behave_marker(pksets(i,23):pksets(i,24),1)=-1; % inbound run
    pos_behave_marker(pksets(i,21):pksets(i,24),2)=i;
end
inter_run(:,10:20)=0;
for i=1:size(inter_run,1)
    ind= t>inter_run(i,5) & t<=inter_run(i,6) ;
    pos_behave_marker(ind,1)=-.5; % inter run
    pos_behave_marker(ind,2)=i;
    ind= t>inter_run(i,6) & t<inter_run(i,7) ;
    pos_behave_marker(ind,1)=.5; % inter run
    pos_behave_marker(ind,2)=i; 

    ind= t>inter_run(i,5) & t<=inter_run(i,7) ;
    inter_run(i,10:11)=[mean(velocity(ind)>=velocity_cutoff),max(locdis(ind))];
    inter_run(i,12:19)=histcounts(loc_armid(ind),[.5:1:8.5])/sum(ind);
    inter_run(i,20)=mean(abs(inter_run(i,12:19)-1/8))*32/7; % concentration index [0 1]
end
%---------------------------------------------------------------------------------
% below look at velocity as a function of animals' position percentage
pksets(:,14)=t(pksets(:,22))-t(pksets(:,21)); % outbound duration
pksets(:,15)=t(pksets(:,24))-t(pksets(:,23)); % inbound duration
pksets(:,16)=t(pksets(:,23))-t(pksets(:,22)); % reward duration
%------------------------------------------------------------------------------
% visit linkage (pksets cols 31-33): row index, then the previous visit for outbound
% and the next visit for inbound.
pksets(:,31)=[1:size(pksets,1)];
pksets(:,32:33)=0;
pksets(2:end,32)=pksets(pksets(2:end,31)-1,7); % previous visit
pksets(1:end-1,33)=pksets(pksets(1:end-1,31)+1,7); % next visit
ind=abs(pksets(:,32))>abs(pksets(:,7));pksets(ind,32)=0;
ind=abs(pksets(:,33))<abs(pksets(:,7));pksets(ind,33)=0;
%------------------------------------------------------------------------------
% distance extent of each run (pksets cols 17-20): min and max distance to center
% while running outbound, then inbound.
pksets(:,17:20)=-1;
for i=1:size(pksets,1)
    ind= pos_behave_marker(:,1)==1 & pos_behave_marker(:,2)==i & ...
        velocity>=velocity_cutoff & locdis_change>=0;
    if sum(ind)>0
        pksets(i,17:18)=[min(locdis(ind)),max(locdis(ind))];
    end
    ind= pos_behave_marker(:,1)==-1 & pos_behave_marker(:,2)==i & ...
        velocity>=velocity_cutoff & locdis_change<=0;
    if sum(ind)>0
        pksets(i,19:20)=[min(locdis(ind)),max(locdis(ind))];
    end
end
% preceding visit (pksets cols 40-41): the previous row's visit and trial id. Col 40
% is zeroed across a trial boundary; 100 marks the first row.
pksets(:,40:41)=100;
pksets(2:end,40:41)=pksets(1:end-1,[7,1]);
ind=pksets(:,1)~=pksets(:,41);pksets(ind,40)=0;

cd(savedir);save('InOutBound_Behavior_Analysis_reproduce','pksets','pkwander','inter_run','pos_behave_marker');
