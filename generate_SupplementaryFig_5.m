% generate_SupplementaryFig_5.m
% -----------------------------------------------------------------------------
% Supplementary Fig. 5: theta sequences by running speed, outbound vs inbound.
% Running theta cycles are split into five equal-count speed groups per session and
% direction, and the decoded sequence (+-40 cm around the rat) is averaged per group.
% Runs for both decoders (history-dependent and history-independent).
%
% Inputs (per session): theta_trough_trough_2_v4 and _noPositionTransition_v4
%   (from theta_sequence_ripple_analysis), Position_Data_Maze,
%   SessionSummary_behavior_states_efficient, SessionSet16.
% Output: cache SupFigure_8_sessions_review_<suffix>_new (rebuilt only if missing;
%   includes the speed-group ranges in cm/s) and one figure per decoder.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
datadir=paths.processed_data_dir;
cd(datadir);load('SessionSummary_behavior_states_efficient.mat','Position_Video_Set');
groupN=5;

for hd=0:1 % Loop: 1=history-dependent, 0=history-independent
    if hd==1
        datafile='theta_trough_trough_2_v4';
        fig_suffix='history_dependent';
    else
        datafile='theta_trough_trough_2_noPositionTransition_v4';
        fig_suffix='history_independent';
    end
    
    cachefile=fullfile(datadir,['SupFigure_8_sessions_review_',fig_suffix,'_new.mat']);
    if ~exist(cachefile,'file')  % recompute only if the cached dataset is missing
        thetaseq_align=[];ns=[];
        speed_group_min=nan(16,2,groupN);
        speed_group_max=nan(16,2,groupN);
        speed_group_n=zeros(16,2,groupN);
        for in=1:16
            fprintf('Building %s: session %d/16\n',fig_suffix,in);
            savedir=SessionSet16{in};
            cd(savedir);
            load(datafile,'thetaseq3','thetacycle2');
            % Match behavior states to thetacycle2
            behavior_position=Position_Video_Set{in};
            ruler=behavior_position(:,1);template=thetacycle2(:,6);[outputindex,~]=match(template,ruler,0);
            thetacycle2(:,86)=behavior_position(outputindex,4);
            % Refine Run In/Run Out based on direction change
            load('Position_Data_Maze.mat', 'Position_Data');
            [~,~,~,~,locdis_change] = calculate_location_movement(Position_Data);
            ruler2 = Position_Data(:,1); template2 = thetacycle2(:,6);
            [outputindex2, ~] = match(template2, ruler2, 0);
            dir_change = locdis_change(outputindex2);
            refined_behav = thetacycle2(:,62);
            refined_behav(refined_behav == 3 & dir_change > 0) = 0;
            refined_behav(refined_behav == 4 & dir_change < 0) = 0;
            thetacycle2(:, 97) = refined_behav;
            as=[];
            for k=1:2 % outbound / inbound
                indk=thetacycle2(:,97)==5-k & thetacycle2(:,86)==6;ns(in,k)=sum(indk); % running behavior only
                c=thetacycle2(indk,:);
                a=thetaseq3(indk,:,:);
                [sorted_speed,order]=sort(c(:,10));
                nCycles=numel(order);
                if nCycles<groupN || any(~isfinite(sorted_speed))
                    error('generate_SupplementaryFig_5:invalidSpeedGroups', ...
                        'Session %d, direction %d needs at least %d cycles with finite speeds.',in,k,groupN);
                end
                group=ceil(groupN*(1:nCycles)'/nCycles);
                a1=[];
                for i=1:groupN
                    in_group=group==i;
                    rows=order(in_group); % map speed ranks back to the original sequence rows
                    a1=[a1,squeeze(nanmean(a(rows,:,:),1))];
                    speed_group_min(in,k,i)=min(sorted_speed(in_group));
                    speed_group_max(in,k,i)=max(sorted_speed(in_group));
                    speed_group_n(in,k,i)=numel(rows);
                end
                as=[as;a1(81:121,:)]; % ±40cm at 2cm/bin = 41 bins (center at bin 101)
            end
            thetaseq_align(:,:,in)=as;
        end
        ns(:,3)=sum(ns,2); % outbound / inbound / sum
        cd(datadir);save(cachefile,'thetaseq_align','ns','speed_group_min','speed_group_max','speed_group_n','groupN','-v7.3');
    else
        cd(datadir);load(cachefile,'thetaseq_align','ns','speed_group_min','speed_group_max','speed_group_n');
    end
    
    figure;clf;set(gcf,'Color','w');
    sgtitle(['Supplementary Fig. 5: Theta Sequences by Velocity (',strrep(fig_suffix,'_',' '),')']);
    sess_names=session_labels();
    for in=1:16
        as=thetaseq_align(:,:,in);
        % as: outbound block (bottom) and inbound block (top), each -40 to +40 cm
        % around the rat, so each block is labeled with its own zero.
        nb=size(as,1)/2;
        subplot(4,4,in);imagesc([],[1 size(as,1)],as);set(gca,'YDir','normal');
        xticks(0:36:36*5);
        yticks([1, (1+nb)/2, nb+0.5, nb+(1+nb)/2, 2*nb]);
        yticklabels({'-40','0','40 / -40','0','40'});
        colorbar;
        xline([36.5:36:36*5],'w');yline(nb+0.5,'w');
        xlabel('Theta Phase (\circ)');ylabel('Distance from rat (cm)');title(sess_names{in});
    end
    % Theta-cycle counts per session (column 1 outbound, column 2 inbound).
    fprintf('%s qualified theta cycles per session:\n', fig_suffix);
    fprintf('  inbound : %s\n', strjoin(compose('%d', ns(:,2)'), ', '));
    fprintf('  outbound: %s\n', strjoin(compose('%d', ns(:,1)'), ', '));
    colormap('hot');
    figure_title=['SupplementaryFig_5_ThetaSequence_by_Velocity_',fig_suffix];
    save_figure(figure_title);
end
