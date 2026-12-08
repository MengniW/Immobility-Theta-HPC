% generate_ExtendedDataFig_2.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 2: behavior states vs velocity and maze location.
%   a-b: P(behavior | velocity) and P(velocity | behavior), 16 sessions pooled.
%   c, e: behavior duration and proportion at reward and center, and per visit
%        across the four maze zones (d is the maze schematic).
%   f:   total time, theta time and theta proportion for the 6 behaviors, by zone.
%
% Inputs: SessionSummary_behavior_states_efficient, Position_Data_Maze (per session),
%   figure4_future_prediction_data_final_history_dependent (from
%   Figure4_future_prediction_data_final), SessionSet16.
% Output: two figures, cache Behavior_Proportions_by_Velocity_Fine, and Source Data
%   for Extended Data Fig. 2a-c, e and f.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
datadir = paths.processed_data_dir;

% Load session summary with behavior states
load(fullfile(datadir, 'SessionSummary_behavior_states_efficient.mat'), 'S_set','P_set');%,'signals_set'

% Also need Position_Data for velocity - load from each session
homedir = paths.session_index_dir;
load(fullfile(homedir, 'SessionSet16.mat'), 'SessionSet16');

nSessions = 16;

% Define FINER velocity bins (edges)
bin_edges = [0, 1, 2, 5, 10, 15, 20, 30, 50, inf];
nBins = length(bin_edges) - 1;

% Define behavior state names (from S struct) - order matters for indexing
% Include 'unlabeled' for frames that don't match any behavior
beh_names = [behavior_labels(), {'unlabeled'}];
nBehaviors = length(beh_names);

% Container for counts: [Sessions x Behaviors x VelocityBins]
counts_all = zeros(nSessions, nBehaviors, nBins);

figure;
for in = 1:nSessions
    fprintf('Processing session %d/%d...\n', in, nSessions);
    
    if isempty(S_set{in})
        warning('Session %d: Missing data. Skipping.', in);
        continue;
    end
    
    S = S_set{in};
    P = P_set{in}; 
    load(fullfile(SessionSet16{in}, 'Position_Data_Maze.mat'));
    ruler=Position_Data(:,1);template=P.time_sec;[outputindex,error]=match(template,ruler,0);
    subplot(4,4,in);histogram(error);title(['not 0 : ',num2str(sum(error~=0))]);

    velocity_cm_s = Position_Data(outputindex,5); % velocity in cm/s
    %valid_frame_mask = mp4_time(:,8); % valid frame mask if available
    
    N = numel(velocity_cm_s);
    
    % Exclude NaN/invalid velocities
    valid = isfinite(velocity_cm_s);
    if exist('valid_frame_mask', 'var') && numel(valid_frame_mask) == N
        valid = valid & logical(valid_frame_mask);
    end
    
    % State index per frame
    % state_idx: 1=immobility, 2=rear_like, 3=mini_movement, 4=head_scan, 5=in_place_turn, 6=running, 7=unlabeled
    state_idx = double(S.immobility) + 2*double(S.rear_like) + 3*double(S.mini_movement) + ...
        4*double(S.head_scan) + 5*double(S.in_place_turn) + 6*double(S.running);
    
    % Frames with state_idx == 0 are 'unlabeled' (index = 7)
    state_idx(state_idx == 0) = 7;
    
    % Bin assignment
    for bin = 1:nBins
        if bin < nBins
            in_bin = velocity_cm_s >= bin_edges(bin) & velocity_cm_s < bin_edges(bin+1);
        else
            in_bin = velocity_cm_s >= bin_edges(bin); % last bin includes upper
        end
        
        % Apply valid mask
        in_bin = in_bin & valid;
        
        % Count each behavior in this bin (including unlabeled)
        for b = 1:nBehaviors
            counts_all(in, b, bin) = sum(state_idx(in_bin) == b);
        end
    end
end

% Normalization 1: Within each velocity bin (P(Behavior | Velocity))
% Divide by the sum across behaviors (an empty bin gives NaN).
totals_bin = sum(counts_all, 2); % [nSessions x 1 x nBins]
props_bin = counts_all ./ totals_bin;

% Normalization 2: Within each behavior type (P(Velocity | Behavior))
% Divide by the sum across velocity bins.
totals_beh = sum(counts_all, 3); % [nSessions x nBehaviors x 1]
props_beh = counts_all ./ totals_beh;

% Averages
props_mean_bin = squeeze(nanmean(props_bin, 1)); % [Behav x Bins]
props_sem_bin  = squeeze(nanstd(props_bin, 0, 1)) ./ sqrt(sum(~isnan(props_bin(:,1,1))));

props_mean_beh = squeeze(nanmean(props_beh, 1)); % [Behav x Bins]
props_sem_beh  = squeeze(nanstd(props_beh, 0, 1)) ./ sqrt(sum(~isnan(props_beh(:,1,1))));

% Bin labels for x-axis
bin_labels = cell(1, nBins);
for i = 1:nBins
    if i < nBins
        bin_labels{i} = sprintf('%g-%g', bin_edges(i), bin_edges(i+1));
    else
        bin_labels{i} = sprintf('>%g', bin_edges(i));
    end
end

% Define behavior colors (7 types including unlabeled)
behavior_colors = [1.00 0.00 0.00;   % 1 immobility - red
                   0.71 0.06 1.00;   % 2 rear - purple
                   0.84 0.61 1.00;   % 3 micromov - light purple
                   0.69 0.74 1.00;   % 4 head scan - light blue
                   0.68 1.00 0.96;   % 5 turn - cyan
                   0.17 0.30 1.00;   % 6 run - blue
                   0.5 0.5 0.5];     % 7 unlabeled - gray

% Plotting - Combined figure with velocity distribution and duration/proportion (3x2 layout)
figure('Name', 'ExtendedDataFig_2_a_e_Behavior Analysis: Velocity Distribution and Duration at Positions', 'Color', 'w', 'Position', [50 50 1400 1200]);

x = 1:nBins;

% --- Subplot 1: P(Behavior | Velocity) ---
subplot(3,2,1);
hold on;
h_lines = gobjects(nBehaviors, 1);
for b = 1:nBehaviors
    y_mean = props_mean_bin(b, :);
    y_sem = props_sem_bin(b, :);

    % SEM
    x_fill = [x, fliplr(x)];
    y_fill = [y_mean - y_sem, fliplr(y_mean + y_sem)];
    valid_fill = ~isnan(y_fill);
    if all(valid_fill)
        fill(x_fill, y_fill, behavior_colors(b,:), 'FaceAlpha', 0.5, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    % Line (no markers)
    h_lines(b) = plot(x, y_mean, '-', 'Color', behavior_colors(b,:), 'LineWidth', 2);
end
hold off;
set(gca, 'XTick', x, 'XTickLabel', bin_labels, 'FontSize', 10);
xlim([0.5, nBins + 0.5]);
ylabel('Probability', 'FontSize', 12);
title('P(Behavior | Velocity Bin)', 'FontSize', 14);
legend(h_lines, beh_names, 'Location', 'bestoutside', 'Interpreter', 'none');

% --- Subplot 2: P(Velocity | Behavior) ---
subplot(3,2,2);
hold on;
for b = 1:nBehaviors
    y_mean = props_mean_beh(b, :);
    y_sem = props_sem_beh(b, :);

    % SEM
    x_fill = [x, fliplr(x)];
    y_fill = [y_mean - y_sem, fliplr(y_mean + y_sem)];
    valid_fill = ~isnan(y_fill);
    if all(valid_fill)
        fill(x_fill, y_fill, behavior_colors(b,:), 'FaceAlpha', 0.5, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    % Line (no markers)
    plot(x, y_mean, '-', 'Color', behavior_colors(b,:), 'LineWidth', 2);
end
hold off;
set(gca, 'XTick', x, 'XTickLabel', bin_labels, 'FontSize', 10);
xlim([0.5, nBins + 0.5]);ylim([0 1]);
xlabel('Neuralynx Velocity (cm/s)', 'FontSize', 12);
ylabel('Probability', 'FontSize', 12);
title('P(Velocity Bin | Behavior)', 'FontSize', 14);

%% Continue same figure: Behavior duration at Reward and Center positions
fprintf('\n=== Creating Behavior Duration Figure ===\n');

% Load figure4 data (history_dependent = 1)
save_suffix = '_history_dependent';
disp('Using history-dependent decoding');

save_filename = fullfile(datadir, ['figure4_future_prediction_data_final', save_suffix, '.mat']);
fprintf('Loading %s...\n', save_filename);
load(save_filename, 'pk_behaveall', 'pksetsall3');

% Define qualifying indices
reward_dis_cut = 70;
ind_qualifyReward = pksetsall3(:,3) >= reward_dis_cut & pksetsall3(:,3) < 125 & pksetsall3(:,27) <= 30;
ind_qualifyCenter = pksetsall3(:,28) <= 30;

% Behavior type names (6 types + unlabeled)
behavior_names = [behavior_labels(), {'unlabeled'}];
n_behaviors = 7;
n_sessions = 16;

% Session-level durations and proportions
ses_duration = nan(2, n_behaviors, n_sessions);
ses_proportion = nan(2, n_behaviors, n_sessions);

for b = 1:2  % 1=Reward, 2=Center
    indb = (b == 1) * ind_qualifyReward + (b == 2) * ind_qualifyCenter;

    for sn = 1:n_sessions
        ind_ses = indb & pksetsall3(:,45) == sn;

        % Get durations for all behaviors including unlabeled (v=1:7)
        all_durations = squeeze(pk_behaveall(ind_ses, b, 1:7, 1));  % [nVisits x 7]

        % Get total duration from pksetsall3
        total_dur = squeeze(sum(pk_behaveall(ind_ses, b, 1:7, 1),3)); %pksetsall3(ind_ses, col_idx);

        % Calculate both duration and proportion in one pass
        ses_duration(b, :, sn) = nanmean(all_durations, 1);
        ses_proportion(b, :, sn) = nanmean(all_durations ./ total_dur, 1);
    end
end

% Calculate mean and SEM across sessions
mean_duration = squeeze(nanmean(ses_duration, 3));  % [2 x 7]
sem_duration = squeeze(nanstd(ses_duration, 0, 3)) ./ sqrt(sum(~isnan(ses_duration(:,:,1)), 3));  % [2 x 7]

mean_proportion = squeeze(nanmean(ses_proportion, 3));  % [2 x 7]
sem_proportion = squeeze(nanstd(ses_proportion, 0, 3)) ./ sqrt(sum(~isnan(ses_proportion(:,:,1)), 3));  % [2 x 7]

% Session-level duration and proportion per visit
% b=1:4 corresponds to columns 27:30
ses_visit_duration = nan(4, n_sessions);
ses_visit_proportion = nan(4, n_sessions);

% Define qualifying indices for b=1:4
indb_all = {ind_qualifyReward, ind_qualifyCenter, true(size(pksetsall3, 1), 1), true(size(pksetsall3, 1), 1)};

for sn = 1:n_sessions
    % Calculate duration for each b with specific qualifying indices
    for b = 1:4
        ind_ses = indb_all{b} & pksetsall3(:,45) == sn;
        ses_visit_duration(b, sn) = nanmean(pksetsall3(ind_ses, 26+b), 1);
    end

    % Calculate proportion using all visits in session
    ind_ses = pksetsall3(:,45) == sn;
    all_visit_durations = pksetsall3(ind_ses, 27:30);  % [nVisits x 4]
    total_per_visit = sum(all_visit_durations, 2);
    visit_props = all_visit_durations ./ repmat(total_per_visit, 1, 4);
    ses_visit_proportion(:, sn) = nanmean(visit_props, 1);
end

% Calculate mean and SEM across sessions
mean_visit_duration = nanmean(ses_visit_duration, 2);  % [4 x 1]
sem_visit_duration = nanstd(ses_visit_duration, 0, 2) ./ sqrt(sum(~isnan(ses_visit_duration), 2));

mean_visit_proportion = nanmean(ses_visit_proportion, 2);  % [4 x 1]
sem_visit_proportion = nanstd(ses_visit_proportion, 0, 2) ./ sqrt(sum(~isnan(ses_visit_proportion), 2));

% --- Subplots 3-6: Behavior Duration and Proportion at Reward and Center ---
% X positions: Reward (1-7), gap, Center (9-15)
x_reward = 1:n_behaviors;
x_center = (n_behaviors+2):(2*n_behaviors+1);
jitter_amount = 0.15;

% Subplots 1-2: Behavior Duration and Proportion
subplot_data = {ses_duration, ses_proportion};
subplot_mean = {mean_duration, mean_proportion};
subplot_ylabel = {'Duration (s)', 'Proportion'};
subplot_title = {'Behavior Duration at Reward and Center Positions', 'Behavior Proportion at Reward and Center Positions'};

for sp = 1:2
    subplot(3,2,sp+2);
    hold on;

    % Plot bars
    for v = 1:n_behaviors
        bar(x_reward(v), subplot_mean{sp}(1, v), 'FaceColor', behavior_colors(v,:), 'EdgeColor', 'k', 'LineWidth', 1);
        bar(x_center(v), subplot_mean{sp}(2, v), 'FaceColor', behavior_colors(v,:), 'EdgeColor', 'k', 'LineWidth', 1);
    end

    % Overlay session dots
    for v = 1:n_behaviors
        for b = 1:2
            x_pos = [x_reward(v), x_center(v)];
            session_vals = squeeze(subplot_data{sp}(b, v, :));
            valid_idx = isfinite(session_vals);
            if any(valid_idx)
                jitter = (rand(sum(valid_idx), 1) - 0.5) * jitter_amount;
                scatter(x_pos(b) + jitter, session_vals(valid_idx), 36, [0.3 0.3 0.3], 'filled', 'MarkerEdgeColor', 'k');
            end
        end
    end

    hold off;

    % Format plot
    set(gca, 'XTick', [mean(x_reward), mean(x_center)], 'XTickLabel', {'Reward', 'Center'}, 'FontSize', 15);
    xlim([0.5, max(x_center) + 0.5]);
    ylabel(subplot_ylabel{sp}, 'FontSize', 15);
    title(subplot_title{sp}, 'FontSize', 15);

    % Add behavior labels
    ylims = ylim;
    y_label = ylims(2) * 1.05;
    for v = 1:n_behaviors
        text(x_reward(v), y_label, behavior_names{v}, 'HorizontalAlignment', 'center', 'FontSize', 10, 'Rotation', 45);
        text(x_center(v), y_label, behavior_names{v}, 'HorizontalAlignment', 'center', 'FontSize', 10, 'Rotation', 45);
    end
    ylim([ylims(1), ylims(2) * 1.15]);
end

% Subplots 3-4: Visit Duration and Proportion
visit_colors = [1.0 0.0 0.0; 0.0 0.0 1.0; 0.0 0.8 0.0; 1.0 0.5 0.0];  % Red, Blue, Green, Orange
visit_labels = {'Reward', 'Center', 'Inbound', 'Outbound'};  % pksetsall3 columns 27:30
x_pos = 1:4;

visit_data = {ses_visit_duration, ses_visit_proportion};
visit_mean = {mean_visit_duration, mean_visit_proportion};
visit_ylabel = {'Duration per Visit (s)', 'Proportion of Time'};
visit_title = {'Duration per Visit (from pksetsall3 columns 27-30)', 'Proportion of Time per Visit (from pksetsall3 columns 27-30)'};

for sp = 3:4
    subplot(3,2,sp+2);
    hold on;

    % Plot bars
    for b = 1:4
        bar(x_pos(b), visit_mean{sp-2}(b), 'FaceColor', visit_colors(b,:), 'EdgeColor', 'k', 'LineWidth', 1);
    end

    % Overlay session dots
    for b = 1:4
        session_vals = visit_data{sp-2}(b, :);
        valid_idx = isfinite(session_vals);
        if any(valid_idx)
            jitter = (rand(sum(valid_idx), 1) - 0.5) * jitter_amount;
            scatter(x_pos(b) + jitter, session_vals(valid_idx), 36, [0.3 0.3 0.3], 'filled', 'MarkerEdgeColor', 'k');
        end
    end

    hold off;

    % Format plot
    set(gca, 'XTick', x_pos, 'XTickLabel', visit_labels, 'FontSize', 15);
    xlim([0.5, 4.5]);
    ylabel(visit_ylabel{sp-2}, 'FontSize', 15);
    title(visit_title{sp-2}, 'FontSize', 15);
end

% Save combined figure
save_figure('ExtendedDataFig_2a_e');

if ~isequal(beh_names(1:6), behavior_labels())
    error('generate_ExtendedDataFig_2:behaviorOrder', ...
        'beh_names no longer follows behavior_labels; the state_idx codes assume it does.');
end

%% ---- Source Data ED2a, ED2b, ED2c, ED2e ----
% a, b: one row per session and velocity bin. c, e: one row per session.
beh_tags7 = [behavior_labels('tags'), {'unlabeled'}];
keys_ab = table(repelem((1:nSessions)', nBins, 1), repmat(bin_labels(:), nSessions, 1), ...
    'VariableNames', {'session', 'velocity_bin_cm_s'});
Va = reshape(permute(props_bin, [3 1 2]), nSessions*nBins, nBehaviors);
Vb = reshape(permute(props_beh, [3 1 2]), nSessions*nBins, nBehaviors);
source_data_write('ED2a', [keys_ab, array2table(Va, 'VariableNames', beh_tags7)]);
source_data_write('ED2b', [keys_ab, array2table(Vb, 'VariableNames', beh_tags7)]);

zone_c = {'reward', 'center'};
cols_c = {'session'}; Vc = (1:n_sessions)';
for sp = 1:2   % duration, then proportion
    for b = 1:2
        for v = 1:n_behaviors
            if sp == 1
                cols_c{end+1} = ['duration_' zone_c{b} '_' beh_tags7{v} '_s']; %#ok<AGROW>
                Vc(:, end+1) = squeeze(ses_duration(b, v, :)); %#ok<AGROW>
            else
                cols_c{end+1} = ['proportion_' zone_c{b} '_' beh_tags7{v}]; %#ok<AGROW>
                Vc(:, end+1) = squeeze(ses_proportion(b, v, :)); %#ok<AGROW>
            end
        end
    end
end
source_data_write('ED2c', array2table(Vc, 'VariableNames', cols_c));

zone_e = lower(visit_labels);   % pksetsall3 columns 27:30
source_data_write('ED2e', array2table([(1:n_sessions)', ses_visit_duration', ses_visit_proportion'], ...
    'VariableNames', [{'session'}, strcat('duration_', zone_e, '_s'), strcat('proportion_', zone_e)]));

% Save velocity distribution data
save_data_name = fullfile(datadir, 'Behavior_Proportions_by_Velocity_Fine.mat');
save(save_data_name, 'counts_all', 'props_bin', 'props_beh', ...
    'props_mean_bin', 'props_sem_bin', 'props_mean_beh', 'props_sem_beh', ...
    'beh_names', 'bin_edges', 'bin_labels', 'nBins', 'nBehaviors', 'nSessions');
fprintf('Velocity data saved to %s\n', save_data_name);

fprintf('=== Combined Behavior Analysis Figure Complete ===\n');

%% Extended Data Fig. 2f: Total Time, Theta Time, and Theta Time Proportion across Behavior Types
% Load pk_behaveall from the current Figure 4 intermediate dataset
%datadir=paths.processed_data_dir;
%load(fullfile(datadir,'figure4_future_prediction_data_final_history_dependent'),'pk_behaveall','pksetsall3');

behavior_type_name=behavior_labels();
location_name={'Reward','Center','Inbound','Outbound'};
loc_colors=[0.8500 0.3250 0.0980; ...  % Reward - orange
            0.4940 0.1840 0.5560; ...  % Center - purple
            0.4660 0.6740 0.1880; ...  % Inbound - green
            0 0.4470 0.7410];          % Outbound - blue

% Quality filter: exclude visits with type -3 to 0
ind_quality=pksetsall3(:,7)<-3 | pksetsall3(:,7)>0;

% Compute session-level means (session x behavior x location)
total_time16=nan(16,6,4);
theta_time16=nan(16,6,4);
theta_prop16=nan(16,6,4);
for in=1:16
    indin=pksetsall3(:,45)==in & ind_quality;
    for b=1:4
        for v=1:6
            vals=pk_behaveall(indin,b,v,1);  % total position time
            tvals=pk_behaveall(indin,b,v,2); % theta duration
            total_time16(in,v,b)=nanmean(vals);
            theta_time16(in,v,b)=nanmean(tvals);
            ratio=tvals./vals;
            ratio(vals==0)=NaN;
            theta_prop16(in,v,b)=nanmean(ratio);
        end
    end
end

% Plot: 1 figure, 3 subplots, 4 lines (locations) x 6 behavior types
figure;
metric_data={total_time16,theta_time16,theta_prop16};
metric_name={'Total Time (s)','Theta Time (s)','Theta Time Proportion'};
for m=1:3
    subplot(1,3,m);
    % dummy plots for correct legend handles
    for b=1:4
        plot(0,0,'-','Color',loc_colors(b,:));hold on;
    end
    for b=1:4
        data=squeeze(metric_data{m}(:,:,b))'; % 6 x 16 (transposed for shaded_errbar)
        hold on;shaded_errbar((1:6)',data,loc_colors(b,:));
    end
    xticks(1:6);xticklabels(behavior_type_name);xtickangle(45);
    ylabel(metric_name{m});title(metric_name{m});xlim([0.5 6.5]);
    if m==1;legend(location_name,'Location','best');end
end
figure_title='ExtendedDataFig_2f_BehaviorType_Time_Theta';save_figure(figure_title,12);

%% ---- Source Data ED2f ----
% One row per session; columns by metric, zone and behavior.
loc_tags = lower(location_name);
metric_tag = {'total_time', 'theta_time', 'theta_proportion'};
unit_tag = {'_s', '_s', ''};
cols_f = {'session'}; Vf = (1:16)';
for m = 1:3
    for b = 1:4
        for v = 1:6
            cols_f{end+1} = [metric_tag{m} '_' loc_tags{b} '_' beh_tags7{v} unit_tag{m}]; %#ok<AGROW>
            Vf(:, end+1) = metric_data{m}(:, v, b); %#ok<AGROW>
        end
    end
end
source_data_write('ED2f', array2table(Vf, 'VariableNames', cols_f));
