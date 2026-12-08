function SessionSummary = generate_behavior_summary_v2(params_set)
% GENERATE_BEHAVIOR_SUMMARY_V2
% Aggregates behavior classification results across multiple sessions.
% Enforces a specific order for behavior categories:
% 'immobility', 'rear_like', 'mini_movement', 'head_scan', 'in_place_turn', 'running',
% 'unlabeled' (tracked, no state matched), 'bad_data' (~keep: no usable tracking)
%
% INPUTS:
%   params_set  : Cell array of params structs (containing coverage tables)
%
% OUTPUT:
%   SessionSummary : Struct containing means and per-session stats.

    % --- Define Fixed Order ---
    target_order = {'immobility','rear_like','mini_movement','head_scan','in_place_turn','running','unlabeled','bad_data'};
    
    nSessions = numel(params_set);
    if nSessions == 0
        SessionSummary = struct();
        warning('No sessions provided.');
        return;
    end
    
    % cov_exclusive: [nBehaviors x nMetrics x nSessions], from the coverage tables in
    % params_set (metrics: frames, seconds, frac_of_all, frac_of_kept)
    
    % Metric names from the first session's table
    t1 = params_set{1}.coverage_table_exclusive;
    varNames = t1.Properties.VariableNames(2:5); % frames, seconds, frac_of_all, frac_of_kept
    nMetrics = 4;
    nBehaviors = numel(target_order);
    
    cov_exclusive = nan(nBehaviors, nMetrics, nSessions);
    keep_prop     = nan(nSessions, 2); % [frac_kept_all, n_kept_frames]
    
    % Loop through sessions
    for i = 1:nSessions
        % Extract kept proportion
        if isfield(params_set{i}, 'frac_kept_over_all_frames')
             p = params_set{i};
             keep_prop(i,:) = [p.frac_kept_over_all_frames, p.n_kept_frames];
        else
             % Older params structure without keep stats
             t = params_set{i}.coverage_table_exclusive;
             error('params struct missing keep stats');
        end
        
        % Reorder Coverage Table
        T = params_set{i}.coverage_table_exclusive;
        % Create reordered matrix row by row
        mat = nan(nBehaviors, nMetrics);
        for b = 1:nBehaviors
            lbl = target_order{b};
            % Find the row with this label ('bad_data' may also be named 'bad')
            if strcmp(lbl, 'bad') || strcmp(lbl, 'bad_data')
                rowIdx = find(strcmp(T.label, 'bad_data') | strcmp(T.label, 'bad'));
            elseif strcmp(lbl, 'unlabeled')
                rowIdx = find(strcmp(T.label, 'unlabeled') | strcmp(T.label, 'unlabeled_good'));
            else
                rowIdx = find(strcmp(T.label, lbl));
            end
            
            if ~isempty(rowIdx)
                mat(b, :) = table2array(T(rowIdx, 2:5));
            else
                % warning('Session %d missing behavior %s', i, lbl);
                mat(b, :) = 0; % Assume 0 if missing from table
            end
        end
        cov_exclusive(:, :, i) = mat;
    end
    
    % Compute Means
    cov_ex_mean = mean(cov_exclusive, 3, 'omitnan');
    keep_mean   = mean(keep_prop, 1, 'omitnan');
    
    % --- Pack Tables ---
    varNamesTable = {'frames','seconds','frac_of_all','frac_of_kept'};
    Mean_Coverage_Exclusive = array2table(cov_ex_mean, 'RowNames', target_order, 'VariableNames', varNamesTable);
    
    % --- Pack Result ---
    SessionSummary = struct();
    SessionSummary.keep_proportion      = keep_prop;
    SessionSummary.keep_proportion_mean = keep_mean;
    SessionSummary.CoverageExclusive_mean = Mean_Coverage_Exclusive;
    
    % Store per-session data reordered if needed
    SessionSummary.CoverageExclusive_session = cov_exclusive;

    % --- 1. Frames per Session (Rows=Sessions, Cols=Behaviors) ---
    frames_all = squeeze(cov_exclusive(:,1,:))'; % Transpose to get 16x8
    
    SessionSummary.Behaviors_FrameCount = array2table(frames_all, ...
        'VariableNames', target_order, ...
        'RowNames', string(1:nSessions));

    % --- 2. Proportion per Session (frac_of_all) ---
    % Use col 3 = frac_of_all
    props_all = squeeze(cov_exclusive(:,3,:))';  % Transpose to get 16x8
    
    SessionSummary.Behaviors_Proportion = array2table(props_all, ...
        'VariableNames', target_order, ...
        'RowNames', string(1:nSessions));
    
end
