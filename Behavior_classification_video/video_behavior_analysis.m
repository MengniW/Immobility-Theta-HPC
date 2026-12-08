% VIDEO_BEHAVIOR_ANALYSIS  
% Turns raw maze video into behavior states, for all 16 sessions, in 3 steps:
%   Step 1  Cut each session's maze-trial frames from the raw Neuralynx video
%           (VT1.mpg) into one .mp4 per session (input for SLEAP), and check how
%           well the video frames line up with the Neuralynx position data.
%   Step 2  SLEAP labeling is done OUTSIDE MATLAB; it writes a keypoint .csv.
%   Step 3  Read the SLEAP keypoints, classify behavior with
%           compute_behavior_states_efficient, refine the video<->position time
%           alignment per trial (align_video_position_by_trial), re-run the
%           classification on the corrected time, then pool all sessions with
%           generate_behavior_summary_v2.
%
% Input : SessionSet16, Data_Info, Position_Data_Raw, Position_Data_Maze,
%         raw VT1.mpg, and the SLEAP keypoint CSVs.
% Output: SessionSummary_behavior_states_efficient.mat (the behavior dataset
%         used downstream).

%% Step 1: generate video mp4 data for SLEAP label
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
datadir=setup_paths().processed_data_dir;
Neuralynx_video_dir=setup_paths().neuralynx_video_dir;
video_infoset=[];frameN=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('Data_Info.mat', 'inFolder3');
    load('Position_Data_Raw.mat');

    % Normalize to use current file separators
    inFolder3 = strrep(inFolder3, '\', filesep);
    % Get parts of the path
    parts = split(inFolder3, filesep);
    % Animal ID is the folder before "dayX"
    animalID = parts{end-2};      % '1142_'
    % Session folder is the last part
    sessionName = parts{end};     % '2023-05-01_09-31-37'
    dayName=parts{end-1};

    video_path=fullfile(setup_paths().neuralynx_raw_dir,animalID(1:4),sessionName,'VT1.mpg');
    v = VideoReader(video_path);
    video_time=Position_Data_Raw(1:v.NumFrames,:);
    frame_idx = round(linspace(1, size(Position_Data_Raw,1), v.NumFrames));
    [M,F]=mode(frame_idx);
    if F==1
        video_time(:,5)=Position_Data_Raw(frame_idx,1);
    else
        disp('Error in alignment btw video and Position_Data_Raw!');
    end
    video_time(:,6)=Position_Data_Raw(end-size(video_time,1)+1:end,1);

    trial_frameN=[];
    trials=unique(video_time(:,4));
    trials=trials(trials>0);
    for i=1:length(trials)
        t1=find(video_time(:,4)==trials(i),1,'first');
        t2=find(video_time(:,4)==trials(i),1,'last');
        trial_frameN(i,:)=[t1,t2];
    end

    mp4_time=video_time(video_time(:,4)>0,:);
    mp4_file=[Neuralynx_video_dir,'\session_',num2str(in),'_contrast.mp4'];
    if exist(mp4_file, 'file')
        disp(['Skipping existing video: ' mp4_file]);
    else
        if in==13 | in==14
            convert_mpg_range_to_mp4(video_path, trial_frameN(:,1:2), mp4_file,8);
        elseif in==11 | in==12
            convert_mpg_range_to_mp4(video_path, trial_frameN(:,1:2), mp4_file,5);
        else
            convert_mpg_range_to_mp4(video_path, trial_frameN(:,1:2), mp4_file);
        end
    end
    % check if same frame num
    v2=VideoReader(mp4_file);
    if v2.NumFrames~=size(mp4_time,1)
        disp('Different mp4 frame N & mp4 video time');
    end
    frameN(in,:)=[size(Position_Data_Raw,1),v.NumFrames,size(mp4_time,1)]; 
    video_infoset{in}.mp4_time=mp4_time;
    video_infoset{in}.video_time=video_time;
    video_infoset{in}.animalID=animalID;
    video_infoset{in}.dayName=dayName;
    video_infoset{in}.NeuralynxName=sessionName;
    video_infoset{in}.mp4_file=mp4_file;
    video_infoset{in}.video_path=video_path;
    video_infoset{in}.trial_epoch=[trialepoch,trial_frameN];
    in
end
cd(datadir);save('video_behavior_analysis','video_infoset','frameN');

% Aligning video frames to Neuralynx position data from the beginning of the
% session produced substantially lower alignment error than aligning from the
% end or distributing the alignment evenly across the session. Therefore,
% beginning-based alignment is used as the first approximation. In Step 3,
% alignment is further refined by aligning individual trials separately.
cd(datadir);load('video_behavior_analysis','video_infoset');
load('SessionSummary_behavior_states_efficient.mat', 'P_set')
meanerr=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('Position_Data_Maze.mat');
    mp4_time=video_infoset{in}.mp4_time;
    ruler=Position_Data(:,1);template=mp4_time(:,1);[outputindex,error]=match(template,ruler,0);
    mp4_time(:,11:12)=Position_Data(outputindex,2:3);
    ruler=Position_Data(:,1);template=mp4_time(:,5);[outputindex,error]=match(template,ruler,0);
    mp4_time(:,13:14)=Position_Data(outputindex,2:3);
    ruler=Position_Data(:,1);template=mp4_time(:,6);[outputindex,error]=match(template,ruler,0);
    mp4_time(:,15:16)=Position_Data(outputindex,2:3);
    %position=Position_Video_Set{in};
    P = P_set{in};position=[];position(:,2:3)=P.headMid;
    figure(1);subplot(4,4,in);plot(position(:,2),mp4_time(:,11),'.');hold on;plot(position(:,3),mp4_time(:,12),'.');title('Align beginning')
    figure(2);subplot(4,4,in);plot(position(:,2),mp4_time(:,13),'.');hold on;plot(position(:,3),mp4_time(:,14),'.');title('Align evenly')
    figure(3);subplot(4,4,in);plot(position(:,2),mp4_time(:,15),'.');hold on;plot(position(:,3),mp4_time(:,16),'.');title('Align end')
    figure(4);subplot(4,4,in);histogram(vecnorm(position(:,2:3)-mp4_time(:,11:12),2,2));title('Align beginning');
    figure(5);subplot(4,4,in);histogram(vecnorm(position(:,2:3)-mp4_time(:,13:14),2,2));title('Align evenly');
    figure(6);subplot(4,4,in);histogram(vecnorm(position(:,2:3)-mp4_time(:,15:16),2,2));title('Align end');
    figure(7);subplot(4,4,in);plot(vecnorm(position(:,2:3)-mp4_time(:,11:12),2,2),'.');
    hold on;plot(vecnorm(position(:,2:3)-mp4_time(:,13:14),2,2),'.');
    hold on;plot(vecnorm(position(:,2:3)-mp4_time(:,15:16),2,2),'.');
    meanerr(in,:)=[nanmean(vecnorm(position(:,2:3)-mp4_time(:,11:12),2,2)),nanmean(vecnorm(position(:,2:3)-mp4_time(:,13:14),2,2)),nanmean(vecnorm(position(:,2:3)-mp4_time(:,15:16),2,2))];
end
figure;
for in=1:16
    hold on;plot([1:3],meanerr(in,:),'ko-');
end
ylabel('Mean error (cm)');xticks(1:3);xticklabels({"Align start",'Align evenly','Align end'});xlim([0.5 3.5]);
%-----------------------------------------------------------------------------
%% Step 2: SLEAP labeling outside MATLAB
%------------------------------------------------------------------------------
%% Step 3: Incorporation of SLEAP output, behavior classification, and refined alignment between video and Neuralynx position data. 
homedir=setup_paths().session_index_dir;cd(homedir);load('SessionSet16');
datadir=setup_paths().processed_data_dir;
videodir=setup_paths().neuralynx_video_dir;
cd(datadir);load('video_behavior_analysis.mat');
P_set=[];K_set=[];S_set=[];B_set=[];params_set=[];signals_set=[];mp4_time_set=[];
Position_Video_Set=[];video_time_correct_result_set=[];correct_video_time_set=[];
overlap_raw=[];overlap_exclusive=[];check_mat=[];
figure;
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    mp4_time=video_infoset{in}.mp4_time;
    if in==13 | in==14
        keypointCsv = [videodir,'\output_12022025\labels_session13_14.v003.session_',num2str(in),'.analysis.csv'];
    elseif in==11 | in==12
        keypointCsv = [videodir,'\output_12022025\labels_session1_16_no1314.v003.session_',num2str(in),'_contrast.analysis.csv'];
    else
        keypointCsv = [videodir,'\output_12022025\labels_session1_16_no1314.v003.session_',num2str(in),'.analysis.csv'];
    end
    if in==11 | in==12
        videoFile=[videodir,'\session_',num2str(in),'_contrast.mp4'];
    else
        videoFile=[videodir,'\session_',num2str(in),'.mp4'];
    end
    % Load ratid/poscenter for the efficient function
    load(fullfile(savedir, 'Data_Info.mat'), 'ratid');
    load(fullfile(savedir, 'Position_Data_Maze.mat'));

    % 1. first time running behavior state quantification
    [S, B, params, P, K, signals] = compute_behavior_states_efficient(keypointCsv, mp4_time(:,1), ratid, poscenter);

    % 2. correct video time by shifting by trials and generate finalized video-sourced position data
    ruler=Position_Data(:,1);template=mp4_time(:,1);[outputindex,error]=match(template,ruler,0);
    mp4_time(:,5:6)=Position_Data(outputindex,2:3);
    video_position=[mp4_time(:,1),P.headMid,mp4_time(:,4)];
    position=mp4_time(:,[1,5:6,4]);
    [alignment_results, corrected_video_time] = align_video_position_by_trial(video_position, position);
    subplot(4,4,in);
    yyaxis left
    plot([alignment_results.trial_id], [alignment_results.optimal_shift], 'o-'); ylabel('Shifted frame N');
    yyaxis right
    plot([alignment_results.trial_id], [alignment_results.min_error], 'p-'); 
    hold on;plot([alignment_results.trial_id], [alignment_results.mean_error_original], 'o-'); 
    hold on;plot([alignment_results.trial_id], [alignment_results.mean_error_corrected], '*-'); 
    ylabel('Min error (cm)');xlabel('Trial ID');title(['Session ' num2str(in)]);

    % 3. second time running behavior state quantification to get finalized behavior state quantification
    % nan rows will also be removed thus the result is clean 
    [S, B, params, P, K, signals] = compute_behavior_states_efficient(keypointCsv, corrected_video_time(:,1), ratid, poscenter);
    
    state_idx = double(S.immobility) + 2*double(S.rear_like) + 3*double(S.mini_movement) + ...
        4*double(S.head_scan) + 5*double(S.in_place_turn) + 6*double(S.running);
    state_idx(state_idx == 0) = 7;%'unlabeled' (index = 7)
    behavior_position=[P.time_sec,P.centroid,state_idx,signals.centroid_speed,P.headMid,P.body,K.head_speed,K.centroid_speed,K.body_speed];
    Position_Video_Set{in}=behavior_position;
    mp4_time_set{in}=mp4_time; % original time rows
    video_time_correct_result_set{in}=alignment_results;
    correct_video_time_set{in}=corrected_video_time(:,1);% with nan rows
    P_set{in}=P;K_set{in}=K;S_set{in}=S;B_set{in}=B;signals_set{in}=signals;params_set{in}=params;
    check_mat(in,:)=[size(mp4_time,1),sum(~isnan(corrected_video_time(:,1))),size(behavior_position,1),size(P.time_sec,1)-sum(diff(P.time_sec)>0)-1];
    
    % Accumulate overlap
    overlap_raw(:,:,in)=params.overlap.matrix_frac_of_kept;
    overlap_exclusive(:,:,in)=params.overlap_exclusive.matrix_frac_of_kept;
end
% --- Generate Summary ---
SessionSummary = generate_behavior_summary_v2(params_set);
%save(fullfile(datadir, 'SessionSummary.mat'), 'SessionSummary');

% --- Add Overlap to SessionSummary ---
overlap_raw_mean       = mean(overlap_raw,       3, 'omitnan');
overlap_exclusive_mean = mean(overlap_exclusive, 3, 'omitnan');

state_names_raw = cellstr(params.overlap.state_order); % Use last session's labels
SessionSummary.OverlapRaw_mean = array2table(overlap_raw_mean, ...
    'RowNames', state_names_raw, 'VariableNames', matlab.lang.makeValidName(state_names_raw));

state_names_ex = cellstr(params.overlap_exclusive.state_order);
SessionSummary.OverlapExclusive_mean = array2table(overlap_exclusive_mean, ...
    'RowNames', state_names_ex, 'VariableNames', matlab.lang.makeValidName(state_names_ex));

cd(datadir);save('SessionSummary_behavior_states_efficient.mat', 'SessionSummary','P_set','K_set','S_set','B_set','params_set',...
    'signals_set','mp4_time_set','Position_Video_Set','video_time_correct_result_set','correct_video_time_set','check_mat','-v7.3');
