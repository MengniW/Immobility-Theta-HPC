% generate_new_reward_center_in_out.m
% -----------------------------------------------------------------------------
% Labels each maze position sample by distance from the maze center: reward zone,
% center, inbound or outbound. Loops over all 16 sessions.
%
% Inputs (per session): Position_Data_Maze, InOutBound_Behavior_Analysis_reproduce
%   (from InOutBound_Behavior_Analysis), SessionSet16.
% Output: new_reward_center_in_out_reproduce in the session folder
%   (pos_behave_marker, with column names in pos_behave_marker_colname; pksets,
%   inter_run, reward_dis_cut). Regenerates the basic dataset
%   new_reward_center_in_out (the _reproduce suffix keeps the original); not needed
%   to reproduce the figures.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------
clear all;close all;
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');

% new identification of behavior epochs, simply location to center
reward_dis_cut=70;pos_behave_marker_colname={'1.old marker','2.old pkid','3.new marker','4.new pkid'};
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('InOutBound_Behavior_Analysis_reproduce.mat','pos_behave_marker','pksets','inter_run');
    load('Position_Data_Maze.mat');
    Position_Data(:,6)=vecnorm(Position_Data(:,2:3),2,2);
    Position_Data(1:end-1,7)=diff(Position_Data(:,6));
    Position_Data(end,7)=Position_Data(end-1,7);
    ind=abs(pos_behave_marker(:,1))==0.5;
    pos_behave_marker(ind,2)=inter_run(pos_behave_marker(ind,2),2);
    pos_behave_marker(:,3)=0;
    ind=Position_Data(:,6)>reward_dis_cut & pos_behave_marker(:,1)~=-100;pos_behave_marker(ind,3)=1; % reward
    ind=Position_Data(:,6)<=30 & pos_behave_marker(:,1)~=-100;pos_behave_marker(ind,3)=2; % center
    ind=Position_Data(:,6)>30 & Position_Data(:,6)<=reward_dis_cut & pos_behave_marker(:,1)==-1;pos_behave_marker(ind,3)=3; % inbound
    ind=Position_Data(:,6)>30 & Position_Data(:,6)<=reward_dis_cut & pos_behave_marker(:,1)==1;pos_behave_marker(ind,3)=4; % outbound
    pos_behave_marker(:,4)=pos_behave_marker(:,2);
    for i=1:size(pksets,1)-1
        if pksets(i,1)==pksets(i+1,1)
            ind=Position_Data(:,1)>pksets(i,4)&Position_Data(:,1)<pksets(i+1,4)&pos_behave_marker(:,3)==2;
            pos_behave_marker(ind,4)=i;
        else
            ind=Position_Data(:,1)>pksets(i,4) & Position_Data(:,1)<pksets(i+1,4) & pos_behave_marker(:,3)==2 & Position_Data(:,4)==pksets(i,1);
            pos_behave_marker(ind,4)=-i;
            ind=Position_Data(:,1)>pksets(i,4) & Position_Data(:,1)<pksets(i+1,4) & pos_behave_marker(:,3)==2 & Position_Data(:,4)==pksets(i+1,1);
            pos_behave_marker(ind,4)=-i-1;
        end
    end
    ind=Position_Data(:,1)<pksets(1,4)&pos_behave_marker(:,3)==2;pos_behave_marker(ind,4)=-1;
    ind=Position_Data(:,1)>pksets(end,4)&pos_behave_marker(:,3)==2;pos_behave_marker(ind,4)=-size(pksets,1);
    pos_behave_marker(:,6:7)=Position_Data(:,6:7);
    cd(savedir);save('new_reward_center_in_out_reproduce','pos_behave_marker','pksets','inter_run','reward_dis_cut','pos_behave_marker_colname');
    fprintf('Session %d/16 completed and saved\n', in);
end
