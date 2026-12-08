function [alignment_results, corrected_video_time] = align_video_position_by_trial(video_position, position, varargin)
% ALIGN_VIDEO_POSITION_BY_TRIAL Finds optimal temporal alignment between video and position data for each trial
%
% INPUTS:
%   video_position - Nx4 matrix [time | x_pos1 | y_pos1 | trial_id]
%   position       - Mx4 matrix [time | x_pos2 | y_pos2 | trial_id]
%
% OPTIONAL PARAMETERS (name-value pairs):
%   'max_shift_sec' - Maximum shift in seconds to test (default: 1.0)
%   'metric'        - Distance metric: 'euclidean' or 'absolute' (default: 'euclidean')
%
% OUTPUTS:
%   alignment_results - Structure array with fields for each trial:
%       .trial_id       - Trial identifier
%       .optimal_shift  - Optimal frame shift (positive = video is ahead)
%       .optimal_shift_sec - Optimal shift in seconds
%       .min_error      - Minimum error at optimal shift
%       .error_curve    - Error values for all tested shifts
%       .shift_range    - Range of shifts tested
%       .n_overlap      - Number of overlapping frames at optimal shift
%       .fps            - Detected frame rate (same for both datasets)
%   corrected_video_time - Nx6: the input with column 1 shifted per trial (positions
%       untouched), plus cols 5:6 = the tracker x/y matched onto the shifted times
%
% EXAMPLE:
%   [results, corrected] = align_video_position_by_trial(video_pos, pos, 'max_shift_sec', 0.5);

% Parse optional inputs
p = inputParser;
addParameter(p, 'max_shift_sec', 1.0, @isnumeric);
addParameter(p, 'metric', 'euclidean', @(x) ismember(x, {'euclidean', 'absolute'}));
parse(p, varargin{:});

max_shift_sec = p.Results.max_shift_sec;
metric = p.Results.metric;

% Get unique trial IDs from both datasets
video_trial_ids = unique(video_position(:, 4));
position_trial_ids = unique(position(:, 4));

% Find common trials
trial_ids = intersect(video_trial_ids, position_trial_ids);
n_trials = length(trial_ids);

if n_trials == 0
    error('No common trial IDs found between video_position and position datasets');
end

% Initialize results structure
alignment_results = struct('trial_id', {}, 'optimal_shift', {}, ...
                          'optimal_shift_sec', {}, 'min_error', {}, ...
                          'error_curve', {}, 'shift_range', {}, ...
                          'n_overlap', {}, 'fps', {});

% Initialize corrected video position (will be same size as input)
corrected_video_time = video_position;

fprintf('Aligning video position for %d common trials...\n', n_trials);

% Process each trial
for t = 1:n_trials
    trial_id = trial_ids(t);

    % Extract video position data for current trial
    video_trial_idx = video_position(:, 4) == trial_id;
    trial_video_pos = video_position(video_trial_idx, 1:3); % [time | x | y]

    % Extract position data for current trial
    pos_trial_idx = position(:, 4) == trial_id;
    trial_pos = position(pos_trial_idx, 1:3); % [time | x | y]

    if isempty(trial_video_pos)
        warning('Trial %d has no video position data, skipping...', trial_id);
        continue;
    end

    if isempty(trial_pos)
        warning('Trial %d has no position data, skipping...', trial_id);
        continue;
    end

    % Calculate sampling rate (both datasets should have the same rate)
    if size(trial_video_pos, 1) > 1
        dt = median(diff(trial_video_pos(:, 1)));
        fps = 1 / dt;
    else
        warning('Trial %d has insufficient data, skipping...', trial_id);
        continue;
    end

    % Convert max_shift from seconds to frames
    max_shift_frames = round(max_shift_sec * fps);

    % Define shift range to test
    shift_range = -max_shift_frames:max_shift_frames;
    n_shifts = length(shift_range);
    error_curve = zeros(n_shifts, 1);
    overlap_counts = zeros(n_shifts, 1);

    % Test each shift
    for s = 1:n_shifts
        shift = shift_range(s);

        % Apply shift to video position indices
        % Positive shift means video is ahead (delay video to align)
        if shift >= 0
            video_idx = (1+shift):min(size(trial_video_pos,1), size(trial_pos,1)+shift);
            trial_idx_range = 1:(length(video_idx));
        else
            video_idx = 1:min(size(trial_video_pos,1)+shift, size(trial_pos,1));
            trial_idx_range = (1-shift):(length(video_idx)-shift);
        end

        % Check for valid overlap
        if isempty(video_idx) || isempty(trial_idx_range) || ...
           max(trial_idx_range) > size(trial_pos, 1)
            error_curve(s) = inf;
            overlap_counts(s) = 0;
            continue;
        end

        % Extract overlapping segments from trial-specific data
        video_segment = trial_video_pos(video_idx, 2:3); % [x, y]
        trial_segment = trial_pos(trial_idx_range, 2:3); % [x, y]

        % Ensure same length
        min_len = min(size(video_segment, 1), size(trial_segment, 1));
        if min_len == 0
            error_curve(s) = inf;
            overlap_counts(s) = 0;
            continue;
        end

        video_segment = video_segment(1:min_len, :);
        trial_segment = trial_segment(1:min_len, :);
        overlap_counts(s) = min_len;

        % Calculate error based on selected metric (handling NaN values)
        switch metric
            case 'euclidean'
                % Sum of Euclidean distances (ignoring NaN)
                diff_xy = video_segment - trial_segment;
                distances = sqrt(sum(diff_xy.^2, 2));
                % Count valid (non-NaN) distances
                valid_idx = ~isnan(distances);
                n_valid = sum(valid_idx);
                if n_valid > 0
                    error_curve(s) = sum(distances(valid_idx)) / n_valid;
                else
                    error_curve(s) = inf;
                end

            case 'absolute'
                % Sum of absolute differences in x and y (ignoring NaN)
                diff_xy = abs(video_segment - trial_segment);
                % Count valid (non-NaN) values
                valid_mask = ~isnan(diff_xy);
                n_valid = sum(valid_mask(:));
                if n_valid > 0
                    error_curve(s) = sum(diff_xy(valid_mask)) / n_valid;
                else
                    error_curve(s) = inf;
                end
        end
    end

    % Find optimal shift
    [min_error, min_idx] = min(error_curve);
    optimal_shift = shift_range(min_idx);
    optimal_shift_sec = optimal_shift / fps;
    n_overlap = overlap_counts(min_idx);

    % Store results
    alignment_results(t).trial_id = trial_id;
    alignment_results(t).optimal_shift = optimal_shift;
    alignment_results(t).optimal_shift_sec = optimal_shift_sec;
    alignment_results(t).min_error = min_error;
    alignment_results(t).error_curve = error_curve;
    alignment_results(t).shift_range = shift_range;
    alignment_results(t).n_overlap = n_overlap;
    alignment_results(t).fps = fps;

    fprintf('Trial %d: optimal shift = %d frames (%.3f sec), error = %.4f, overlap = %d frames, fps = %.1f\n', ...
            trial_id, optimal_shift, optimal_shift_sec, min_error, n_overlap, fps);

    % Apply optimal shift to correct video position for this trial
    if optimal_shift ~= 0
        trial_size = size(trial_video_pos, 1);
        time_vec = trial_video_pos(:, 1);

        if optimal_shift > 0
            % Video lags: row 1+S gets Time(1)
            shifted_time = [NaN(optimal_shift, 1);
                           time_vec(1:end-optimal_shift)];
        else
            % Video leads: row 1 gets Time(1+|S|)
            shifted_time = [time_vec(1-optimal_shift:end);
                           NaN(-optimal_shift, 1)];
        end

        % Update the time column only
        corrected_video_time(video_trial_idx, 1) = shifted_time;
    end
end

% below further confirm the time shift
ind=~isnan(corrected_video_time(:,1));
corrected_video_time(:,5:6)=nan;
ruler=position(:,1);template=corrected_video_time(ind,1);[outputindex,error]=match(template,ruler,0);
corrected_video_time(ind,5:6)=position(outputindex,2:3);
error_trial_confirm = nan(n_trials, 3);
for t = 1:n_trials
    trial_id = trial_ids(t);
    video_trial_idx = video_position(:, 4) == trial_id;
    
    % --- 1. Error with Original Time ---
    % Match original video time to position time
    t_orig = video_position(video_trial_idx, 1);
    [idx_orig, ~] = match(t_orig, position(:,1), 0);
    pos_orig = position(idx_orig, 2:3);
    
    % Video XY (Cols 2-3)
    vid_xy = video_position(video_trial_idx, 2:3);
    
    % Calculate distances
    dist_orig = sqrt(sum((vid_xy - pos_orig).^2, 2));
    mean_err_orig = mean(dist_orig, 'omitnan');
    
    % --- 2. Error with Corrected Time ---
    % Use matched positions already populated in cols 5-6
    pos_corr = corrected_video_time(video_trial_idx, 5:6);
    
    dist_corr = sqrt(sum((vid_xy - pos_corr).^2, 2));
    mean_err_corr = mean(dist_corr, 'omitnan');
    
    % Store: [TrialID, ErrOriginal, ErrCorrected]
    error_trial_confirm(t, :) = [trial_id, mean_err_orig, mean_err_corr];
    
    % Update results struct
    alignment_results(t).mean_error_original = mean_err_orig;
    alignment_results(t).mean_error_corrected = mean_err_corr;
end

disp('Trial | Mean Error (Orig) | Mean Error (Corr)');
disp(error_trial_confirm);
    

fprintf('Alignment complete for %d trials.\n', length(alignment_results));

end
