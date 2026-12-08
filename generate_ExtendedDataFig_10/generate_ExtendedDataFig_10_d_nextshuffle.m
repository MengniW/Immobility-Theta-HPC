% generate_ExtendedDataFig_10_d_nextshuffle.m
% -----------------------------------------------------------------------------
% Extended Data Fig. 10d: next-arm representation by replay type. Using the labels
% from generate_ExtendedDataFig_10_ab_SWR_type, compares the decoded probability of
% the next-visited arm with 500 shuffles (random other arms), separately for
% continuous, fragmented and stationary replay and all SWRs, per behavior, with
% one-sided t-tests. The panel shows each condition as a violin of its 500 shuffle
% draws (mean and SD).
%
% Inputs: Reviewer2_point8<suffix>_replaytype (from
%   generate_ExtendedDataFig_10_ab_SWR_type), SessionSet16; per session
%   ThetaCycle_Decode_Info_dHPC2 (from theta_sequence_ripple_analysis).
% Output: cache Reviewer_2_point_4_nextshuffle<suffix> (built only if missing; the
%   shuffle is unseeded), the figure, and Source Data for Extended Data Fig. 10d.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------

clear all; close all;
paths = setup_paths();

%% Setup
homedir = paths.session_index_dir;
datadir = paths.processed_data_dir;
timewin = 0.01;
posdt = 0.0335;  % Position sampling interval (seconds)
error_tolerant = 0.1;  % matching error tolerance (seconds)
history_dependent = 1;

% Set decoding file based on history_dependent switch
if history_dependent
    decode_file = 'ThetaCycle_Decode_Info_dHPC2';
    save_suffix = '_history_dependent';
    disp('Using history-dependent decoding');
else
    decode_file = 'ThetaCycle_Decode_Info_dHPC2_noPositionTransition';
    save_suffix = '_history_independent';
    disp('Using history-INdependent decoding');
end

%% Load Session Data and Replay Classification
cd(homedir); load('SessionSet16');
cd(datadir);load(['Reviewer2_point8' save_suffix '_replaytype.mat'], 'rippleall', 'pksetsall3');

% Filter rippleall: valid location, visit, behavior, and has replay type
rippleall = rippleall(rippleall(:,11)>0 & rippleall(:,12)>0 & rippleall(:,26)<7 & rippleall(:,34)>0,:);

fprintf('\nTotal ripples with classification: %d\n', size(rippleall, 1));
fprintf('  Continuous (type=1): %d\n', sum(rippleall(:,34)==1));
fprintf('  Fragmented (type=2): %d\n', sum(rippleall(:,34)==2));
fprintf('  Stationary (type=3): %d\n', sum(rippleall(:,34)==3));

% Create sequential global visit index
pksetsall3(:,68) = (1:size(pksetsall3,1))';
fprintf('\nCreated global visit index: %d total visits\n', size(pksetsall3,1));

if ~exist(fullfile(datadir, ['Reviewer_2_point_4_nextshuffle' save_suffix '.mat']), 'file')  % recompute only if the cache is missing
%% Initialize Output Arrays
% For 4 groups: continuous(1), fragmented(2), stationary(3), all(4)
n_types = 4;
type_labels = {'Continuous', 'Fragmented', 'Stationary', 'All Ripples'};

% Next arm shuffle only: visits x locations x shuffles x behavior_types x replay_types
max_visits = size(pksetsall3, 1);  % Total number of visits
deseq_ripple_shuffle = nan(max_visits, 2, 500, 6, n_types);

% Real decoding values by replay type: visits x locations x behavior_types x replay_types
% Next arm only (col 11)
deseq_ripple_real = nan(max_visits, 2, 6, n_types);

% Total decode frame counts: visits x locations x behavior_types x replay_types
deseq_ripple_total = nan(max_visits, 2, 6, n_types);

%% Process Each Session
for in = 1:16
    fprintf('\nProcessing session %d/%d...\n', in, 16);
    savedir_sess = SessionSet16{in};
    cd(savedir_sess);

    % Load session decoding data
    load(decode_file, 'deseqall', 'linear_pos', 'pksets');

    % Zone mask based on decoded radial distance (linear_pos(:,4) in cm)
    ind_reward_zone = linear_pos(:,4) >= 70;   % bins 35-50: reward zone

    % Get session ripples
    ripples = rippleall(rippleall(:,19)==in, :);
    fprintf('  Session ripples: %d (Cont=%d, Frag=%d, Stat=%d)\n', ...
            size(ripples,1), sum(ripples(:,34)==1), sum(ripples(:,34)==2), sum(ripples(:,34)==3));

    if size(ripples, 1) == 0
        continue;
    end

    %% Associate ripples with decoding frames (as in Figure 4)
    % deseqall(:,43) = CA1 ripple ID, deseqall(:,44) = CA3 ripple ID
    deseqall(:,43:44) = 0; % associated ripple id ca1 | ca3
    ripples(:,16:17) = 0;
    for i = 1:size(ripples, 1)
        ind = deseqall(:,1) >= ripples(i,1) - timewin & deseqall(:,1) <= ripples(i,2) + timewin;
        deseqall(ind, 42 + ripples(i,6)) = i;  % ripples(i,6) is CA1(1) or CA3(2)
        ripples(i, 16) = sum(ind);  % number of decode frames
        ripples(i, 17) = mean(linear_pos(ind, 5), 1);  % mean posterior
    end

    %% Decoded arm probabilities by replay type (as in Figure 4)
    % Dimensions: (visits, locations, columns, behavior_types, replay_types)
    deseq_ripple = nan(size(pksets, 1), 2, 44, 6, n_types);
    pksets(:,43:44) = nan;  % last/next arm ID: nan if not available
    pksets(:,7) = round(pksets(:,7));

    for i = 1:size(pksets, 1)
        trialid = pksets(i, 1);
        pk = round(pksets(pksets(:,1) == trialid, [2, 7, 31]));
        pkid = find(pk(:,3) == pksets(i, 31));

        armid = pksets(i, 2);

        if ~(pksets(i,7) > -4 & pksets(i,7) <= 0)
            % Loop through replay types (1-3) + all (4)
            for type_idx = 1:n_types
                for b = 1:2  % Reward and Center only
                    for v = 1:6  % Behavior types
                        % Filter ripples by location, visit, behavior, and replay type
                        if type_idx < 4
                            % Specific replay type
                            indripple = ripples(:,12) == i & ripples(:,11) == b & ripples(:,26) == v & ripples(:,34) == type_idx;
                        else
                            % All ripples combined
                            indripple = ripples(:,12) == i & ripples(:,11) == b & ripples(:,26) == v;
                        end

                        if sum(indripple) == 0
                            continue;
                        end

                        % Get decoding frames associated with these ripples (CA1 or CA3)
                        sel_ripple = ismember(deseqall(:,43), find(indripple)) | ismember(deseqall(:,44), find(indripple));
                        a = histcounts(linear_pos(sel_ripple & (linear_pos(:,6)==0 | ind_reward_zone), 6), [-0.5:1:8.5]);
                        total = sum(~isnan(linear_pos(sel_ripple,6)));
                        deseq_ripple(i, b, 1:9, v, type_idx) = a / total;
                        deseq_ripple(i, b, 35, v, type_idx) = total;
                        % Full arm 1-8 decoded prob (all frames, no zone filter)
                        a_full = histcounts(linear_pos(sel_ripple, 6), [0.5:1:8.5]);
                        deseq_ripple(i, b, 37:44, v, type_idx) = a_full / total;
                    end
                end
            end

            % Last, next and current arm, from the visit sequence (columns 2-9 hold
            % arms 1-8)

            % last arm
            if pkid >= 2
                lastarmid = pk(pkid-1, 1);
                for type_idx = 1:n_types
                    for v = 1:6
                        deseq_ripple(i,:,10,v,type_idx) = deseq_ripple(i,:,1+lastarmid,v,type_idx);
                    end
                end
                pksets(i, 43) = lastarmid;
            end

            % next arm
            if pkid < size(pk, 1)
                nextarmid = pk(pkid+1, 1);
                for type_idx = 1:n_types
                    for v = 1:6
                        deseq_ripple(i,:,11,v,type_idx) = deseq_ripple(i,:,1+nextarmid,v,type_idx);
                    end
                end
                pksets(i, 44) = nextarmid;
                lia = ismember([1:8], [armid, nextarmid]);
                a = find(lia == 0);
                if length(a) > 6
                    ap = randperm(length(a), 6);
                    a = a(ap);
                end
                for type_idx = 1:n_types
                    for v = 1:6
                        deseq_ripple(i,:,17:22,v,type_idx) = deseq_ripple(i,:,a(1:6)+1,v,type_idx);
                    end
                end
            end

            % current arm
            for type_idx = 1:n_types
                for v = 1:6
                    deseq_ripple(i,:,16,v,type_idx) = deseq_ripple(i,:,1+armid,v,type_idx);
                end
            end
        end
    end

    % Get global visit indices for this session
    pksets_sess = pksetsall3(pksetsall3(:,45)==in, :);
    if size(pksets_sess,1) ~=size(pksets,1)
        disp(['error ! ',num2str(in)]);
    end

    % Store results using global visit indices (keep v dimension)
    for i = 1:size(pksets, 1)
        visit_global = pksets_sess(i, 68);  % Sequential global visit index

        % Copy real decoding values from deseq_ripple (keep v=1:6 behaviors)
        for type_idx = 1:n_types
            for v = 1:6
                % Next arm only (col 11)
                deseq_ripple_real(visit_global, :, v, type_idx) = deseq_ripple(i, :, 11, v, type_idx);
                % Total decode frame count (col 35)
                deseq_ripple_total(visit_global, :, v, type_idx) = deseq_ripple(i, :, 35, v, type_idx);
            end
        end

        % Generate 500 shuffles for next arm only
        for type_idx = 1:n_types
            for b = 1:2
                for v = 1:6
                    a = squeeze(deseq_ripple(i, b, 17:22, v, type_idx));  % 6 arms
                    sh_next = randi(6, [500, 1]);
                    deseq_ripple_shuffle(visit_global, b, :, v, type_idx) = a(sh_next);
                end
            end
        end
    end

    clear pksets deseqall linear_pos
    disp(['Session completed: ', num2str(in)]);
end

%% Shuffle statistics (as in Figure 4)
fprintf('\nCalculating shuffle statistics...\n');

% Visit types
i_sel = [1, 3, 4, 5];
n_visit_types = length(i_sel);
iname = {'Forced','Free','Correct free','CC','CE','Error free','EC','EE','Correct next','Error next'};
behavior_type = behavior_labels();

% Initialize arrays: (locations=2, visit_types=4, behavior_types=6, replay_types=4)
% Next arm only
mu_next_sh = nan(2, n_visit_types, 6, n_types);
err_next_sh = nan(2, n_visit_types, 6, n_types);
ps_next_r_sh = nan(2, n_visit_types, 6, n_types);
tstat_next_sh = nan(2, n_visit_types, 6, n_types);
valid_pk_N = nan(2, n_visit_types, 6, n_types);  % number of valid visits

% Qualification filters (as in Figure 4)
reward_dis_cut = 70;
n_cutoff = 5;  % minimum number of decoding frames
ind_qualifyNext = pksetsall3(:,2)~=pksetsall3(:,44) & pksetsall3(:,44)>0;
ind_qualifyReward = pksetsall3(:,3) >= reward_dis_cut & pksetsall3(:,3)<125 & pksetsall3(:,27)<=30;
ind_qualifyCenter = pksetsall3(:,28)<=30;

mu_p = 0;  % baseline for t-test

for ii = 1:n_visit_types
    i = i_sel(ii);

    % Visit type filter
    if i == 1 % correct forced visit
        indi = pksetsall3(:,7) > 0 & pksetsall3(:,7) <= 3 & pksetsall3(:,2)~=pksetsall3(:,43);
    elseif i == 3 % free visit correct
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7));
    elseif i == 4 % free visit CC
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) > 0;
    elseif i == 5 % free visit CE
        indi = ((pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7)) & pksetsall3(:,67) < 0;
    end

    for type_idx = 1:n_types
        for b = 1:2  % Reward (1) and Center (2)
            % Apply location-specific qualification
            if b == 1
                indb = ind_qualifyReward & ind_qualifyNext;
            else
                indb = ind_qualifyCenter & ind_qualifyNext;
            end

            for v = 1:6  % Behavior types
                % Combine visit type, location and n_cutoff filters
                ind = indi & indb & squeeze(deseq_ripple_total(:, b, v, type_idx)) >= n_cutoff;

                % Next arm shuffle analysis
                real_next = squeeze(deseq_ripple_real(:, b, v, type_idx));  % visits x 1
                shuffle_next = squeeze(deseq_ripple_shuffle(:, b, :, v, type_idx));  % visits x 500

                % For each shuffle: calculate P(real > shuffle) - P(real < shuffle)
                a = real_next - shuffle_next;  % visits x 500
                ind_valid = ind & ~isnan(real_next);  % valid visits with current filter

                if sum(ind_valid) > 0
                    a1 = mean(a(ind_valid,:) > 0, 1) - mean(a(ind_valid,:) < 0, 1);  % 1 x 500

                    % Statistics across shuffles
                    [~, p_r, ~, stats] = ttest(a1, mu_p, 'Tail', 'right');
                    ps_next_r_sh(b, ii, v, type_idx) = p_r;
                    tstat_next_sh(b, ii, v, type_idx) = stats.tstat;
                    mu_next_sh(b, ii, v, type_idx) = mean(a1);
                    err_next_sh(b, ii, v, type_idx) = std(a1) / sqrt(length(a1));
                    valid_pk_N(b, ii, v, type_idx) = sum(ind_valid);  % save valid visit count
                end
            end
        end
    end
end

%% Save Results
cd(datadir);
save_file = ['Reviewer_2_point_4_nextshuffle' save_suffix '.mat'];
save(save_file, 'deseq_ripple_real', 'deseq_ripple_shuffle', 'deseq_ripple_total', ...
     'type_labels', 'n_types', 'history_dependent', 'rippleall', 'pksetsall3', ...
     'i_sel', 'iname', 'n_visit_types', 'behavior_type', 'n_cutoff', ...
     'mu_next_sh', 'err_next_sh', 'ps_next_r_sh', 'tstat_next_sh', 'valid_pk_N', '-v7.3');
fprintf('\nSaved results to: %s\n', save_file);

else
    % Load pre-computed results
    cd(datadir);
    load(['Reviewer_2_point_4_nextshuffle' save_suffix '.mat']);
    fprintf('\nLoaded results from: Reviewer_2_point_4_nextshuffle%s.mat\n', save_suffix);
end
% Reset behavior_type from the helper (the cache may hold an older copy).
behavior_type = behavior_labels();

%% Plots
fprintf('\nGenerating plots...\n');

v_sel = [1, 3];  % immobility and micromovements
v_labels = behavior_type(v_sel);

% Three of the four replay groups and three of the four trial conditions are
% plotted; widen these two to plot the rest.
n_type_pub = 3;                                      % all SWRs pooled: not plotted
i_pub = [1 4 5];                                     % Forced phase / Next Correct / Next Error
ii_pub = arrayfun(@(x) find(i_sel == x, 1), i_pub);  % their positions in the cached arrays
pub_labels = {'Forced phase','Next Correct','Next Error'};
n_pub = numel(ii_pub);
b = 1;  % Reward only

%% Per-draw values for each plotted condition
% Each condition is plotted as a violin of its 500 shuffle draws, which are also the
% Source Data. Rebuilt from the cached shuffle, so this is deterministic.
reward_dis_cut = 70;
ind_qualifyNext = pksetsall3(:,2) ~= pksetsall3(:,44) & pksetsall3(:,44) > 0;
ind_qualifyReward = pksetsall3(:,3) >= reward_dis_cut & pksetsall3(:,3) < 125 & pksetsall3(:,27) <= 30;
n_draw = size(deseq_ripple_shuffle, 3);

type_tags = {'continuous','fragmented','stationary'};
cond_tags = {'forced_phase','next_correct','next_error'};
beh_tags = behavior_labels('tags');

draws = nan(n_type_pub, 2, n_pub, n_draw);           % type x behavior x condition x draw
Vd = nan(n_draw, n_type_pub * 2 * n_pub);
cols_d = cell(1, n_type_pub * 2 * n_pub);
col = 0;
for type_idx = 1:n_type_pub
    for vi = 1:2
        v = v_sel(vi);
        for jj = 1:n_pub
            i = i_pub(jj);
            if i == 1
                indi = pksetsall3(:,7) > 0 & pksetsall3(:,7) <= 3 & pksetsall3(:,2) ~= pksetsall3(:,43);
            else
                indi = pksetsall3(:,7) >= 4 & pksetsall3(:,7) <= 7;
                if i == 4, indi = indi & pksetsall3(:,67) > 0; end
                if i == 5, indi = indi & pksetsall3(:,67) < 0; end
            end
            ind = indi & ind_qualifyReward & ind_qualifyNext & ...
                  squeeze(deseq_ripple_total(:, b, v, type_idx)) >= n_cutoff;
            real_next = squeeze(deseq_ripple_real(:, b, v, type_idx));
            shuffle_next = squeeze(deseq_ripple_shuffle(:, b, :, v, type_idx));
            a = real_next - shuffle_next;
            ind_valid = ind & ~isnan(real_next);
            a1 = mean(a(ind_valid,:) > 0, 1) - mean(a(ind_valid,:) < 0, 1);

            % Check against the cached statistic.
            if abs(mean(a1) - mu_next_sh(b, ii_pub(jj), v, type_idx)) > 1e-10
                error('generate_ExtendedDataFig_10_d_nextshuffle:drift', ...
                    ['Recomputed draws for %s / %s / %s do not reproduce the cached statistics. ' ...
                     'The visit selection here no longer matches them.'], ...
                    type_tags{type_idx}, beh_tags{v}, cond_tags{jj});
            end

            draws(type_idx, vi, jj, :) = a1;
            col = col + 1;
            Vd(:, col) = a1(:);
            cols_d{col} = [type_tags{type_idx} '_' beh_tags{v} '_' cond_tags{jj}];
        end
    end
end

%% Figure: next arm at the reward location, one violin per condition
% Violin colors by trial condition, as in Figure 4a and Extended Data Fig. 8: blue,
% yellow and purple for Forced phase, Next Correct and Next Error.
cond_colors = [0.0000 0.4470 0.7410;   % default color 1
               0.9290 0.6940 0.1250;   % default color 3
               0.4940 0.1840 0.5560];  % default color 4
figure('Position', [100 100 1500 500], 'Color', 'w');

for type_idx = 1:n_type_pub
    subplot(1, n_type_pub, type_idx);
    hold on;

    % 2 behaviors x 3 trial conditions
    mu_data = nan(2, n_pub);
    err_data = nan(2, n_pub);
    ps_data = nan(2, n_pub);
    ts_data = nan(2, n_pub);
    for vi = 1:2
        v = v_sel(vi);
        for jj = 1:n_pub
            ii = ii_pub(jj);
            mu_data(vi, jj) = mu_next_sh(b, ii, v, type_idx);
            err_data(vi, jj) = err_next_sh(b, ii, v, type_idx);
            ps_data(vi, jj) = ps_next_r_sh(b, ii, v, type_idx);
            ts_data(vi, jj) = tstat_next_sh(b, ii, v, type_idx);
        end
    end

    % Grouped bars give each violin's position and width; they are then deleted.
    ba = bar(1:2, mu_data);
    xpos = vertcat(ba.XEndPoints);                                    % condition x behavior
    half_w = ba(1).BarWidth / 2 * (xpos(2, 1) - xpos(1, 1));
    delete(ba);
    yline(0, 'k', 'HandleVisibility', 'off');
    hv = gobjects(1, n_pub);
    for jj = 1:n_pub
        for vi = 1:2
            [hv(jj), mu, sd] = violin_mean_sd(xpos(jj, vi), squeeze(draws(type_idx, vi, jj, :)), ...
                half_w, cond_colors(jj, :));
            assert(abs(mu - mu_data(vi, jj)) < 1e-10 && abs(sd / sqrt(n_draw) - err_data(vi, jj)) < 1e-10, ...
                'Violin draws differ from the bar''s: %s, %s, %s.', ...
                type_labels{type_idx}, v_labels{vi}, pub_labels{jj});
        end
    end

    % y-limits follow the draws.
    d = draws(type_idx, :, :, :);
    y_lo = min(d(:)); y_hi = max(d(:)); y_pad = 0.08 * (y_hi - y_lo);
    for vi = 1:2
        for jj = 1:n_pub
            if ps_data(vi, jj) < 0.05
                text(xpos(jj, vi), max(draws(type_idx, vi, jj, :)) + 0.2 * y_pad, '*', ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                    'FontSize', 15, 'FontWeight', 'bold');
            end
        end
    end

    % Title with t-stat and p-values (rows = behaviors v=1,v=3; cols = visit types)
    title_lines = {type_labels{type_idx}};
    for vi = 1:2
        ts_str = sprintf('%.2f ', ts_data(vi, :));
        ps_str = sprintf('%.2g ', ps_data(vi, :));
        title_lines{end+1} = sprintf('%s: t=[%s] p=[%s]', v_labels{vi}, strtrim(ts_str), strtrim(ps_str));
    end
    title(title_lines, 'FontSize', 10, 'FontWeight', 'bold');
    xticks(1:2);
    xticklabels(v_labels);
    xtickangle(45);
    ylabel('P Next > shuf - < shuf', 'FontSize', 15);
    xlim([0.5 2.5]);
    ylim([y_lo - y_pad, y_hi + 2 * y_pad]);
    set(gca, 'FontSize', 12, 'TickDir', 'out');
    box off;

    % Legend on the first subplot
    if type_idx == 1
        legend(hv, pub_labels, 'Location', 'best', 'FontSize', 10);
    end
end

save_figure(['ExtendedDataFig_10_d_next_arm_shuffle_violin' save_suffix]);
fprintf('Saved next arm shuffle figure\n');

%% ---- Source Data ED10d ---------------------------------------------------
% One row per shuffle draw (the values shown by the violins); columns are prefixed
% with the replay type.
if ~history_dependent
    error('generate_ExtendedDataFig_10_d_nextshuffle:decoder', ...
        'Extended Data Fig. 10 is published on the history-dependent decoder.');
end
source_data_write('ED10d', array2table([(1:n_draw)', Vd], ...
    'VariableNames', [{'shuffle_draw'}, cols_d]));
