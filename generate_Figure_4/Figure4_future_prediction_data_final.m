% Figure4_future_prediction_data_final.m
% -----------------------------------------------------------------------------
% Builds the per-visit dataset for Figure 4, Supplementary Fig. 8 and Extended Data
% Figs. 2, 3, 8 and 10 (16 sessions). For each arm visit, decoding windows are
% classified as theta, SWR or non-theta-non-SWR ("none": low theta sustained for at
% least lowtheta_dur, outside ripples and theta). It computes decoded-arm
% probabilities by behavior (6) and zone (reward b = 1, center b = 2), labels arms as
% next / last / neighbor / visited / unvisited, builds arm-shuffle distributions,
% and computes state durations per visit (pk_behave).
%
% Inputs (per session): ThetaCycle_Decode_Info_dHPC2 and Analyze_Theta_Cycle_Broad
%   (from theta_sequence_ripple_analysis), new_reward_center_in_out,
%   Position_Data_Maze, Ripple_Events_PAPER5, SessionSummary_behavior_states_efficient,
%   SessionSet16.
% Output: figure4_future_prediction_data_final_history_dependent (history_dependent = 1,
%   as in the paper).
% Requires: Statistics and Signal Processing toolboxes.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();

%% Parameters
homedir = paths.session_index_dir;
datadir = paths.processed_data_dir;
timewin = 0.01;
none_cutoff = -1;
LFP_Frequency = 625;
doPlot = 0;
lowtheta_dur = 0.2;  % New parameter for low theta duration cutoff (seconds)
history_dependent = 1;  % Default: use history-dependent decoding
error_tolerant = 0.1;  % matching error tolerance for match() function (seconds)

% Set decoding file based on history_dependent switch
if history_dependent
    % true: Standard decoding (history-dependent)
    decode_file = 'ThetaCycle_Decode_Info_dHPC2';
    save_suffix = '_history_dependent';
    disp('Using history-dependent decoding (original)');
else
    % false: noPositionTransition decoding
    decode_file = 'ThetaCycle_Decode_Info_dHPC2_noPositionTransition';
    save_suffix = '_history_independent';
    disp('Using history-INdependent decoding: noPositionTransition');
end

%% Load Session Data
cd(homedir);load('SessionSet16');
% Load behavior states data
cd(datadir);
load('SessionSummary_behavior_states_efficient.mat', 'Position_Video_Set');

%% Initialize Variables
pksetsall3 = [];
deseq_thetaall = [];
deseq_noneall = [];
deseq_rippleall = [];
rippleall = [];
pk_behaveall = [];  % behavior-based metrics (6 behavior types)
posdt = 0.0335;     % Position sampling interval (seconds)
match_nan_prop = nan(16, 10);  % proportion of NaN (invalid match) for each match call per session
match_labels = {'reftheta-PosData', 'ripples-posBehave', 'thetacycle-posBehave', ...
    'deseq-posBehave', 'deseq-behavPos', 'ripples-behavPos', ...
    'ripples-reftheta', 'deseq-lowtheta', 'thetacyc-behavPos', 'posData-behavPos'};

%% Process Each Session
figure(100);
for in = 1:16
    savedir = SessionSet16{in};
    cd(savedir);
    % Load required data (depends on history_dependent switch)
    load(decode_file, 'deseqall', 'linear_pos', 'thetacycle','pksets');
    % Zone mask based on decoded radial distance (linear_pos(:,4) in cm)
    ind_reward_zone = linear_pos(:,4) >= 70;   % bins 35-50: reward zone
    load('new_reward_center_in_out','pos_behave_marker');
    load('Position_Data_Maze.mat');
    load('Analyze_Theta_Cycle_Broad', 'reftheta');
    
    % Low theta mask
    ruler = Position_Data(:,1);template = reftheta(:,1);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 1) = mean(~valid_ind);
    reftheta(:,7) = NaN;
    reftheta(valid_ind,7) = Position_Data(outputindex(valid_ind), 5); % velocity
    [segments, lowtheta_mask] = find_low_theta_segments(reftheta(:,3), reftheta(:,7), LFP_Frequency, lowtheta_dur, doPlot, none_cutoff);
    
    pksets(:,7) = round(pksets(:,7));
    pksets(:,10) = Position_Data(pksets(:,22), 1); % reward start time
    pksets(:,12) = Position_Data(pksets(:,23), 1); % reward end time
    
    % Load and filter ripples
    load('Ripple_Events_PAPER5.mat', 'ripples');
    ind = ripples(:,10) < 10 & ripples(:,2) - ripples(:,1) > 0.035 & ripples(:,6) == 1;
    ripples = ripples(ind,:);
    
    % Mark decode frames during ripples
    deseqall(:,46) = 0; % overlap with ripple
    for i = 1:size(ripples, 1)
        ind = deseqall(:,1) >= ripples(i,1) - timewin & deseqall(:,1) <= ripples(i,2) + timewin;
        deseqall(ind, 46) = 1;
    end
    
    % Update behavior epochs
    ruler = Position_Data(:,1); template = ripples(:,3);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 2) = mean(~valid_ind);
    ripples(:,11:12) = NaN;
    ripples(valid_ind,11:12) = pos_behave_marker(outputindex(valid_ind), 3:4);
    ripples = ripples(ripples(:,12) > 0, :);
    ripples(:,18) = pksets(ripples(:,12), 7);
    ripples(:,19) = in;
    
    ruler = Position_Data(:,1); template = thetacycle(:,6);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 3) = mean(~valid_ind);
    thetacycle(:,11:12) = NaN;
    thetacycle(valid_ind,11:12) = pos_behave_marker(outputindex(valid_ind), 3:4);
    
    ruler = Position_Data(:,1);template = deseqall(:,1);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 4) = mean(~valid_ind);
    deseqall(:,28:29) = NaN;
    deseqall(valid_ind,28:29) = pos_behave_marker(outputindex(valid_ind), 3:4);
    
    % Match behavior types from Position_Video_Set to deseqall
    behavior_position = Position_Video_Set{in};
    ruler = behavior_position(:,1);template = deseqall(:,1);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 5) = mean(~valid_ind);
    deseqall(:,47) = NaN;
    deseqall(valid_ind,47) = behavior_position(outputindex(valid_ind), 4);  % behavior type (1-6)
    
    % Match behavior types from Position_Video_Set to ripples
    ruler = behavior_position(:,1);template = ripples(:,3);
    [idx_beh, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 6) = mean(~valid_ind);
    ripples(:, 26) = NaN;
    ripples(valid_ind, 26) = behavior_position(idx_beh(valid_ind), 4);  % behavior type (1-6)
    
    % (not used) Match ripples to theta cycles
    % ruler = thetacycle(:,6);
    % template = ripples(:,3);
    % [outputindex, error] = match(template, ruler, 0);
    % ruler = thetacycle(:,22);
    % template = ripples(:,3);
    % [outputindex, error1] = match(template, ruler, 0);
    % ruler = thetacycle(:,23);
    % template = ripples(:,3);
    % [outputindex, error2] = match(template, ruler, 0);
    % ripples(:,15) = min([abs(error), abs(error1), abs(error2)], [], 2); % minimal temporal distance between ripples and thetacycles
    
    thetacycle(:,79) = 0;
    deseqall(:,43:44) = 0; % associated ripple id ca1 | ca3
    ripples(:,16:17) = 0;
    for i = 1:size(ripples, 1)
        ind = deseqall(:,1) >= ripples(i,1) - timewin & deseqall(:,1) <= ripples(i,2) + timewin;
        deseqall(ind, 42 + ripples(i,6)) = i;
        ripples(i, 16) = sum(ind);
        ripples(i, 17) = mean(linear_pos(ind, 5), 1);
        ind = thetacycle(:,6) >= ripples(i,1) - 0.05 & thetacycle(:,6) <= ripples(i,2) + 0.05;
        thetacycle(ind, 79) = i;
    end
    
    ruler = reftheta(:,1);template = ripples(:,3);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 7) = mean(~valid_ind);
    ripples(:,22:23) = NaN;
    ripples(valid_ind,22:23) = reftheta(outputindex(valid_ind), 3:4);
    ripples(:,24) = 0;
    % ind = ripples(:,15) <= 0.05 & ripples(:,22) > 0;
    % ripples(ind, 24) = 1; % overlap with theta
    ripples(:,25) = ripples(:,2) - ripples(:,1);
    rippleall = [rippleall; ripples];
    
    subplot(4,4,in);histogram(reftheta(:,3));title(num2str(mean(reftheta(:,3) < none_cutoff), 2));
    
    % Map the low-theta mask onto the decode clock
    ruler = reftheta(:,1);template = deseqall(:,1);
    [outputindex, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 8) = mean(~valid_ind);
    deseqall(:,45) = NaN;
    deseqall(valid_ind,45) = lowtheta_mask(outputindex(valid_ind));  % if it's low theta power epochs
    deseqall(:,46) = deseqall(:,40) > 0 | deseqall(:,46) > 0; % theta/ripple associated decoding windows
    
    % Initialize decode sequence arrays (with extra column 36 for state proportion)
    deseq_theta = nan (size(pksets, 1), 2, 6, 44);   % 6 behavior types; cols 1-9 reward zone, 37-44 full arm 1-8
    deseq_none = nan (size(pksets, 1), 2, 6, 44);    % 6 behavior types; cols 1-9 reward zone, 37-44 full arm 1-8
    deseq_ripple = nan(size(pksets, 1), 2, 6, 44);   % 6 behavior types; cols 1-9 reward zone, 37-44 full arm 1-8
    pksets(:,41:64) = 0;
    pksets(:,43:44) = nan;  % last/next arm ID: nan if not available
    
    % Calculate pk_behave for theta/ripple/none durations by behavior type
    % pk_behave dimensions: (visit, location, behavior_type, metric)
    % Metrics: 1=total_pos_time, 2=theta_duration, 3=ripple_count, 4=ripple_duration, 5=none_duration (LFP-based)
    pk_behave = nan(size(pksets, 1), 4, 7, 5);  % (visits, 4 locations, 6 behaviors, 5 metrics)

    % Get behavior types for thetacycles
    ruler = behavior_position(:,1);template = thetacycle(:,6);
    [idx_tc, error] = match(template, ruler, 0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 9) = mean(~valid_ind);
    thetacycle_behave = NaN(size(thetacycle, 1), 1);
    thetacycle_behave(valid_ind) = behavior_position(idx_tc(valid_ind), 4);

    ruler=behavior_position(:,1);template=Position_Data(:,1);[outputindex,error]=match(template,ruler,0);
    valid_ind = abs(error) < error_tolerant;
    match_nan_prop(in, 10) = mean(~valid_ind);
    positiondata_behavior = NaN(size(Position_Data, 1), 1);
    positiondata_behavior(valid_ind) = behavior_position(outputindex(valid_ind), 4);

    % Match reftheta to pos_behave_marker for location and visit (LFP-based none)
    ruler = Position_Data(:,1); template = reftheta(:,1);
    [idx_pbm, error_pbm] = match(template, ruler, 0);
    valid_pbm = abs(error_pbm) < error_tolerant;
    reftheta_loc = NaN(size(reftheta, 1), 1);
    reftheta_visit = NaN(size(reftheta, 1), 1);
    reftheta_loc(valid_pbm) = pos_behave_marker(idx_pbm(valid_pbm), 3);
    reftheta_visit(valid_pbm) = pos_behave_marker(idx_pbm(valid_pbm), 4);

    % Match reftheta to behavior_position for behavior type
    ruler = behavior_position(:,1); template = reftheta(:,1);
    [idx_bp, error_bp] = match(template, ruler, 0);
    valid_bp = abs(error_bp) < error_tolerant;
    reftheta_behave = NaN(size(reftheta, 1), 1);
    reftheta_behave(valid_bp) = behavior_position(idx_bp(valid_bp), 4);

    % Create ripple exclusion mask on reftheta samples
    reftheta_ripple = false(size(reftheta, 1), 1);
    for ri = 1:size(ripples, 1)
        reftheta_ripple(reftheta(:,1) >= ripples(ri,1) & reftheta(:,1) <= ripples(ri,2) )= true;
    end

    % LFP-based none mask: low theta segments (>= lowtheta_dur) & not during ripples
    reftheta_none = (lowtheta_mask >= lowtheta_dur) & ~reftheta_ripple;

    % Create theta mask on reftheta samples (thetacycle(:,1:2) are indices into reftheta)
    reftheta_theta = false(size(reftheta, 1), 1);
    for ti = 1:size(thetacycle, 1)
        if thetacycle(ti, 79) == 0  % not overlapping ripple
            reftheta_theta(thetacycle(ti,1):thetacycle(ti,2)) = true;
        end
    end

    % Make states mutually exclusive (priority: ripple > theta > none)
    reftheta_theta_excl = reftheta_theta & ~reftheta_ripple;
    reftheta_none_excl = reftheta_none & ~reftheta_ripple & ~reftheta_theta_excl;

    for i = 1:size(pksets, 1)
        for b = 1:4  % 4 behavioral locations: reward, center, in, out
            indb_pos = pos_behave_marker(:, 3) == b & pos_behave_marker(:, 4) == i;
            %indt_base = thetacycle(:, 11) == b & thetacycle(:, 12) == i & thetacycle(:, 79) == 0;
            indr_base = ripples(:, 11) == b & ripples(:, 12) == i;
            %indn_lfp = reftheta_none & reftheta_loc == b & reftheta_visit == i;
            pksets(i,26+b)=sum(indb_pos)*posdt; % behavior duration
            for v = 1:7  % 6 behavior types
                % Base LFP filter for this location/visit/behavior
                indb_lfp = reftheta_loc == b & reftheta_visit == i & reftheta_behave == v;

                % Ripples with this behavior type (for count metric)
                indv_ripple = ripples(:, 26) == v;

                % Calculate metrics using LFP sample domain (625 Hz)
                pk_behave(i, b, v, 1) = sum(indb_lfp) / LFP_Frequency;  % total time (LFP-based, seconds)
                pk_behave(i, b, v, 2) = sum(indb_lfp & reftheta_theta_excl) / LFP_Frequency;  % theta duration (mutually exclusive)
                pk_behave(i, b, v, 3) = sum(indr_base & indv_ripple);  % ripple count (unchanged)
                pk_behave(i, b, v, 4) = sum(indb_lfp & reftheta_ripple) / LFP_Frequency;  % ripple duration (mutually exclusive)
                pk_behave(i, b, v, 5) = sum(indb_lfp & reftheta_none_excl) / LFP_Frequency;  % none duration (mutually exclusive)
            end
        end
    end
    
    for i = 1:size(pksets, 1)
        trialid = pksets(i, 1);
        pk = round(pksets(pksets(:,1) == trialid, [2, 7, 31]));
        pkid = find(pk(:,3) == pksets(i, 31));
        pksets(i, 64) = sum(pk(:,2) <= -4) == 0 & sum(pk(:,2) == 8) > 0; % if correct trial
        
        if isempty(pkid)
            disp(['error: ', num2str([in, i])]);
        end
        
        armid = pksets(i, 2);
        
        if ~(pksets(i,7) > -4 & pksets(i,7) <= 0)
            indtheta = thetacycle(:,79) == 0 & thetacycle(:,12) == i;
            liatheta = ismember(deseqall(:,40), thetacycle(indtheta, 21));
            lia_theta_i = liatheta & deseqall(:,29) == i & deseqall(:,40) > 0 & deseqall(:,43) == 0 & deseqall(:,44) == 0;
            
            % Non-theta-non-SWR: low theta sustained for at least lowtheta_dur
            lia_none_i = deseqall(:,29) == i & deseqall(:,46) == 0 & deseqall(:,45) >= lowtheta_dur;

            lia_i = deseqall(:,29) == i;

            for v = 1:6
                indv = deseqall(:,47) == v;  % behavior type from column 47
                for b = 1:2
                    indb = deseqall(:,28) == b;
                    sel_theta = indv & indb & lia_theta_i;
                    a = histcounts(linear_pos(sel_theta & (linear_pos(:,6)==0 | ind_reward_zone), 6), [-0.5:1:8.5]);
                    total = sum(~isnan(linear_pos(sel_theta,6)));
                    deseq_theta(i, b, v, 1:9) = a / total;
                    deseq_theta(i, b, v, 35) = total;
                    % Full arm 1-8 decoded prob (all frames, no zone filter)
                    a_full = histcounts(linear_pos(sel_theta, 6), [0.5:1:8.5]);
                    deseq_theta(i, b, v, 37:44) = a_full / total;

                    sel_none = indv & indb & lia_none_i;
                    a = histcounts(linear_pos(sel_none & (linear_pos(:,6)==0 | ind_reward_zone), 6), [-0.5:1:8.5]);
                    total = sum(~isnan(linear_pos(sel_none,6)));
                    deseq_none(i, b, v, 1:9) = a / total;
                    deseq_none(i, b, v, 35) = total;
                    % Full arm 1-8 decoded prob (all frames, no zone filter)
                    a_full = histcounts(linear_pos(sel_none, 6), [0.5:1:8.5]);
                    deseq_none(i, b, v, 37:44) = a_full / total;

                    % Ripple analysis by behavior type (matching theta/none structure)
                    indripple = ripples(:,12) == i & ripples(:,11) == b & ripples(:,26) == v ;% behavior type from column 26
                    % Get decoding frames associated with these ripples (CA1 or CA3)
                    sel_ripple = ismember(deseqall(:,43), find(indripple)) | ismember(deseqall(:,44), find(indripple));
                    a = histcounts(linear_pos(sel_ripple & (linear_pos(:,6)==0 | ind_reward_zone), 6), [-0.5:1:8.5]);
                    total = sum(~isnan(linear_pos(sel_ripple,6)));
                    deseq_ripple(i, b, v, 1:9) = a / total;
                    deseq_ripple(i, b, v, 35) = total;
                    % Full arm 1-8 decoded prob (all frames, no zone filter)
                    a_full = histcounts(linear_pos(sel_ripple, 6), [0.5:1:8.5]);
                    deseq_ripple(i, b, v, 37:44) = a_full / total;

                    % Calculate state proportions (column 36)
                    ind_i = indv & indb & lia_i;
                    deseq_theta(i, b, v, 36) = deseq_theta(i, b, v, 35) / sum(ind_i);
                    deseq_none(i, b, v, 36) = deseq_none(i, b, v, 35) / sum(ind_i);
                    deseq_ripple(i, b, v, 36) = deseq_ripple(i, b, v, 35) / sum(ind_i);
                end
            end
                        
            % Assign arm representations based on visit sequence
            % last arm
            if pkid >= 2
                lastarmid = pk(pkid-1, 1);
                deseq_theta(i,:,:,10) = deseq_theta(i,:,:,1+lastarmid);
                deseq_none(i,:,:,10) = deseq_none(i,:,:,1+lastarmid);
                deseq_ripple(i,:,:,10) = deseq_ripple(i,:,:,1+lastarmid);
                pksets(i, 43) = lastarmid;
                lia = ismember([1:8], [armid, lastarmid]);
                a = find(lia == 0);
                if length(a) > 6
                    ap = randperm(length(a), 6);
                    a = a(ap);
                end
                deseq_theta(i,:,:,29:34) = deseq_theta(i,:,:,a(1:6)+1);
                deseq_none(i,:,:,29:34) = deseq_none(i,:,:,a(1:6)+1);
                deseq_ripple(i,:,:,29:34) = deseq_ripple(i,:,:,a(1:6)+1);
            end

            % next arm
            if pkid < size(pk, 1)
                nextarmid = pk(pkid+1, 1);
                deseq_theta(i,:,:,11) = deseq_theta(i,:,:,1+nextarmid);
                deseq_none(i,:,:,11) = deseq_none(i,:,:,1+nextarmid);
                deseq_ripple(i,:,:,11) = deseq_ripple(i,:,:,1+nextarmid);
                pksets(i, 44) = nextarmid;
                lia = ismember([1:8], [armid, nextarmid]);
                a = find(lia == 0);
                if length(a) > 6
                    ap = randperm(length(a), 6);
                    a = a(ap);
                end
                deseq_theta(i,:,:,17:22) = deseq_theta(i,:,:,a(1:6)+1);
                deseq_none(i,:,:,17:22) = deseq_none(i,:,:,a(1:6)+1);
                deseq_ripple(i,:,:,17:22) = deseq_ripple(i,:,:,a(1:6)+1);
            end

            if pkid < size(pk, 1) - 1
                lia = ismember([1:8], pk(1:pkid+1, 1));
                unvisitarmid = find(lia == 0);
                if ~isempty(unvisitarmid)
                    deseq_theta(i,:,:,12) = nanmean(deseq_theta(i,:,:,1+unvisitarmid), 4);
                    deseq_none(i,:,:,12) = nanmean(deseq_none(i,:,:,1+unvisitarmid), 4);
                    deseq_ripple(i,:,:,12) = nanmean(deseq_ripple(i,:,:,1+unvisitarmid), 4);
                end
            end

            lia = ismember([1:8], pk(1:pkid, 1));
            unvisitarmid2 = find(lia == 0);
            if ~isempty(unvisitarmid2)
                deseq_theta(i,:,:,13) = nanmean(deseq_theta(i,:,:,1+unvisitarmid2), 4);
                deseq_none(i,:,:,13) = nanmean(deseq_none(i,:,:,1+unvisitarmid2), 4);
                deseq_ripple(i,:,:,13) = nanmean(deseq_ripple(i,:,:,1+unvisitarmid2), 4);
            end

            visitedarmid = unique(pk(1:pkid-1, 1));
            visitedarmid = visitedarmid(visitedarmid ~= armid);
            if ~isempty(visitedarmid)
                deseq_theta(i,:,:,14) = nanmean(deseq_theta(i,:,:,1+visitedarmid), 4);
                deseq_none(i,:,:,14) = nanmean(deseq_none(i,:,:,1+visitedarmid), 4);
                deseq_ripple(i,:,:,14) = nanmean(deseq_ripple(i,:,:,1+visitedarmid), 4);
            end

            deseq_theta(i,:,:,16) = deseq_theta(i,:,:,1+armid);
            deseq_none(i,:,:,16) = deseq_none(i,:,:,1+armid);
            deseq_ripple(i,:,:,16) = deseq_ripple(i,:,:,1+armid);

            lia = ismember([1:8], armid);
            otherarmid = find(lia == 0);
            deseq_theta(i,:,:,15) = nanmean(deseq_theta(i,:,:,1+otherarmid), 4);
            deseq_none(i,:,:,15) = nanmean(deseq_none(i,:,:,1+otherarmid), 4);
            deseq_ripple(i,:,:,15) = nanmean(deseq_ripple(i,:,:,1+otherarmid), 4);

            if armid == 1
                neigh = [8, 2];
            elseif armid >= 2 & armid <= 7
                neigh = [armid-1, armid+1];
            elseif armid == 8
                neigh = [7, 1];
            end
            deseq_theta(i,:,:,23) = nanmean(deseq_theta(i,:,:,1+neigh), 4);
            deseq_none(i,:,:,23) = nanmean(deseq_none(i,:,:,1+neigh), 4);
            deseq_ripple(i,:,:,23) = nanmean(deseq_ripple(i,:,:,1+neigh), 4);

            lia = ismember([1:8], [neigh, armid]);
            otherarmid = find(lia == 0);
            deseq_theta(i,:,:,24:28) = deseq_theta(i,:,:,1+otherarmid);
            deseq_none(i,:,:,24:28) = deseq_none(i,:,:,1+otherarmid);
            deseq_ripple(i,:,:,24:28) = deseq_ripple(i,:,:,1+otherarmid);
        end
    end
    
    pksets(:,45) = in;
    pksetsall3 = [pksetsall3; pksets];
    deseq_rippleall = cat(1, deseq_rippleall, deseq_ripple);
    deseq_thetaall = cat(1, deseq_thetaall, deseq_theta);
    deseq_noneall = cat(1, deseq_noneall, deseq_none);
    pk_behaveall = cat(1, pk_behaveall, pk_behave);  
    
    clear pksets inter_run ripple1_trial ripple2 deseqall linear_pos Position_Data pos_behave_marker ripples reftheta
    disp(['Session completed: ', num2str(in)]);
end

% Display match error summary
disp('=== Match NaN proportion (rows=sessions, cols=match calls) ===');
for k = 1:10
    fprintf('  %2d. %-20s: mean=%.4f, max=%.4f\n', k, match_labels{k}, nanmean(match_nan_prop(:,k)), nanmax(match_nan_prop(:,k)));
end

%% Compute next visit ID for CC/CE/EC/EE classification (col 67)
% For each visit, col 67 = visit ID of the next visit (within same trial & session)
pksetsall3(:, 67) = nan;
idx = find(pksetsall3(1:end-1, 1) == pksetsall3(2:end, 1) & pksetsall3(1:end-1, 45) == pksetsall3(2:end, 45));
pksetsall3(idx, 67) = pksetsall3(idx+1, 7);  % next visit's visit ID (already rounded)
pksetsall3(:,65) = 8 - abs(round(pksetsall3(:,7))); % unvisited arm num
pksetsall3(:,66) = abs(round(pksetsall3(:,7))) - 1; % visited arm num excluding current arm

%% Generate shuffle distributions (reward zone only)
% 500 unseeded draws per visit (see "Statistics and reproducibility" in the README).
disp('Generating shuffle distributions...');
n_visits = size(deseq_thetaall, 1);
deseq_theta_shuffle = nan(n_visits, 2, 6, 500, 3);
deseq_none_shuffle = nan(n_visits, 2, 6, 500, 3);
deseq_ripple_shuffle = nan(n_visits, 2, 6, 500, 3);

%% Shuffle for next arm, neighbor, last arm (types 1-3)
for i = 1:size(deseq_thetaall, 1)
    sh = randi(6, 500, 1);
    for b = 1:2
        for v = 1:6
            % Theta
            a = squeeze(deseq_thetaall(i, b, v, 17:22));
            deseq_theta_shuffle(i, b, v, :, 1) = a(sh);
            a = squeeze(deseq_thetaall(i, b, v, 29:34));
            deseq_theta_shuffle(i, b, v, :, 3) = a(sh);
            a = squeeze(deseq_thetaall(i, b, v, 24:28));
            for t = 1:500
                sh2 = randperm(5, 2);
                deseq_theta_shuffle(i, b, v, t, 2) = nanmean(a(sh2));
            end

            % None
            a = squeeze(deseq_noneall(i, b, v, 17:22));
            deseq_none_shuffle(i, b, v, :, 1) = a(sh);
            a = squeeze(deseq_noneall(i, b, v, 29:34));
            deseq_none_shuffle(i, b, v, :, 3) = a(sh);
            a = squeeze(deseq_noneall(i, b, v, 24:28));
            for t = 1:500
                sh2 = randperm(5, 2);
                deseq_none_shuffle(i, b, v, t, 2) = nanmean(a(sh2));
            end

            % Ripple
            a = squeeze(deseq_rippleall(i, b, v, 17:22));
            deseq_ripple_shuffle(i, b, v, :, 1) = a(sh);
            a = squeeze(deseq_rippleall(i, b, v, 29:34));
            deseq_ripple_shuffle(i, b, v, :, 3) = a(sh);
            a = squeeze(deseq_rippleall(i, b, v, 24:28));
            for t = 1:500
                sh2 = randperm(5, 2);
                deseq_ripple_shuffle(i, b, v, t, 2) = nanmean(a(sh2));
            end
        end
    end
end

%% Save processed data
cd(datadir);
save_filename = ['figure4_future_prediction_data_final', save_suffix];
save(save_filename, 'pksetsall3', 'history_dependent','match_nan_prop', ...
    'rippleall', 'deseq_rippleall', 'deseq_ripple_shuffle', ...
    'deseq_thetaall', 'deseq_theta_shuffle', 'deseq_noneall', 'deseq_none_shuffle', ...
    'none_cutoff', 'lowtheta_dur', 'pk_behaveall', '-v7.3');
