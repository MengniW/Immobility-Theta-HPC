% generate_Figure_1ce.m
% -----------------------------------------------------------------------------
% Figure 1c, e: mean LFP power spectra (c: immobility, running and slow-wave sleep)
% and theta/delta power ratio (e: all seven states) in the 7 dorsal layers,
% 16 sessions.
%
% Run first: figure_1_spectrum_HPC_layer_trial_sleep and figure_1_sleep_analysis.
% Inputs: HPC_Layer_Channel_LFP, theta_delta_LFP_HPC, Rem_SW_sleep_analysis_2s,
%   SessionSummary_behavior_states_efficient.
% Output: cache Figure1_Jan25_review_v2 (built on first run), two figures, and Source
%   Data for Figure 1c and 1e.
% Requires: Signal Processing and Statistics toolboxes.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
load('Rem_SW_sleep_analysis_2s','nonremall','min_nonrem_dur');
datadir=paths.processed_data_dir;
cd(datadir);load('SessionSummary_behavior_states_efficient.mat');
defaultcolor7=slanCM('deep',7);defaultcolor7(1,:)=[0.8828 0.7305 0.2656];
layerName=hpc_layer_labels();
%------------------------------------------------------------------------------
if ~exist(fullfile(datadir,'Figure1_Jan25_review_v2.mat'),'file') % compute only if the dataset is missing; otherwise load in else
%% ======================
% 1. Calculate for individual sessions
% ============================
MeanSpec_set=[];
MeanThetaDeltaPower_set=[];
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('HPC_Layer_Channel_LFP.mat', 'LFP_HPC','lfptime');
    load('theta_delta_LFP_HPC','thetapower','deltapower','lfptime');
    SWS=nonremall(nonremall(:,8)==in,4:6);
    B=B_set{in};
    MeanSpec = compute_behavior_SWS_LFP_spectrum(B, LFP_HPC(:,1:7), lfptime(:,1), SWS);
    MeanThetaDeltaPower = compute_behavior_SWS_theta_delta(B, thetapower(:,1:7), deltapower(:,1:7), lfptime(:,1), SWS);
    MeanSpec_set{in}=MeanSpec;
    MeanThetaDeltaPower_set{in}=MeanThetaDeltaPower;
    in
end
cd(datadir);save('Figure1_Jan25_review_v2','MeanSpec_set','MeanThetaDeltaPower_set','-v7.3');

refIdx = find(~cellfun(@isempty, MeanSpec_set), 1);
MeanSpec_ref = MeanSpec_set{refIdx};

f        = MeanSpec_ref.f;
beh_list = MeanSpec_ref.behaviors;
nBeh     = numel(beh_list);
nChan    = size(MeanSpec_ref.(beh_list{1}).P, 2);
nFreq    = numel(f);

MeanSpec_all = struct();
MeanSpec_all.f         = f;
MeanSpec_all.behaviors = beh_list;

%% ======================
% 2. Combine spectra (calculate mean and SEM across 16 sessions)
% ============================
for bi = 1:nBeh
    beh = beh_list{bi};

    % First pass: count valid sessions
    nUse = 0;validSession=[];
    for s = 1:numel(MeanSpec_set)
        MS = MeanSpec_set{s};
        if isempty(MS) || ~isfield(MS, beh)
            continue;
        end
        P_this = MS.(beh).P;
        if isempty(P_this), continue; end
        nUse = nUse + 1;
        validSession=[validSession,s];
    end

    if nUse == 0
        MeanSpec_all.(beh) = struct('P', [], 'SEM', [], 'nSessions', 0, 'validSession', validSession, 'theta_delta_mat_mean', [], 'theta_delta_mat_max', [], 'theta_peak_freq', [], 'theta_peaks', [],'thetapeak_mean',[],'thetapeak_sem',[]);
    else
        % Second pass: collect all spectra into a 3D array (nFreq x nChan x nSessions)
        P_all = zeros(nFreq, nChan, nUse);
        thetapks = nan(2, nChan, nUse);
        thetapeaks=[];
        idx = 0;
        for s = 1:numel(MeanSpec_set)
            MS = MeanSpec_set{s};
            if isempty(MS) || ~isfield(MS, beh)
                continue;
            end
            P_this = MS.(beh).P;
            if isempty(P_this), continue; end
            idx = idx + 1;
            P_all(:,:,idx) = P_this;
            % Quantify theta peak frequency
            for ch=1:nChan
                [pks,locs] = findpeaks(squeeze(P_this(:,ch)));
                ind=f(locs)>4 & f(locs)<10;
                nPeaks = sum(ind);
                if nPeaks == 1
                    thetapks(:,ch,idx) = [nPeaks, f(locs(ind))];
                elseif nPeaks > 1
                    % Take the peak with highest power
                    peak_freqs = f(locs(ind));
                    peak_powers = pks(ind);
                    [~, maxIdx] = max(peak_powers);
                    thetapks(:,ch,idx) = [nPeaks, peak_freqs(maxIdx)];
                end
                % else: leave as NaN (already initialized)
                thetapeaks=[thetapeaks;[pks(ind),locs(ind),ch*ones(nPeaks,1),s*ones(nPeaks,1)]];
            end
        end
        P_all=10*log10(P_all);

        thetapeak_mean=nanmean(squeeze(thetapks(2,:,:)),2);
        thetapeak_sem=nanstd(squeeze(thetapks(2,:,:)),0,2)./sqrt(sum(~isnan( squeeze(thetapks(2,:,:)) ),2));

        if 1 % not used
        % Calculate theta_delta_mat: 3 x nChan x nSessions
        % Row 1: delta power
        % Row 2: theta power
        % Row 3: theta/delta ratio
        ind_delta = (f >= 1) & (f <= 4);   % frequency indices for delta band
        ind_theta = (f >= 4) & (f <= 12);  % frequency indices for theta band

        % Method 1: Mean power in frequency band
        delta_power_mean = squeeze(mean(P_all(ind_delta, :, :), 1));  % nChan x nSessions
        theta_power_mean = squeeze(mean(P_all(ind_theta, :, :), 1));  % nChan x nSessions
        theta_delta_mean = theta_power_mean ./ delta_power_mean;      % theta/delta ratio

        theta_delta_mat_mean = zeros(3, nChan, nUse);
        theta_delta_mat_mean(1, :, :) = delta_power_mean;
        theta_delta_mat_mean(2, :, :) = theta_power_mean;
        theta_delta_mat_mean(3, :, :) = theta_delta_mean;

        % Method 2: Max (peak) power in frequency band
        delta_power_max = squeeze(max(P_all(ind_delta, :, :), [], 1));  % nChan x nSessions
        theta_power_max = squeeze(max(P_all(ind_theta, :, :), [], 1));  % nChan x nSessions
        theta_delta_max = theta_power_max ./ delta_power_max;           % theta/delta ratio

        theta_delta_mat_max = zeros(3, nChan, nUse);
        theta_delta_mat_max(1, :, :) = delta_power_max;
        theta_delta_mat_max(2, :, :) = theta_power_max;
        theta_delta_mat_max(3, :, :) = theta_delta_max;
        end

        % Calculate mean and SEM (standard error of mean)
        P_mean = mean(P_all, 3);% mV²/Hz
        P_std = std(P_all, 0, 3);
        P_SEM = P_std ./ sqrt(nUse);  % SEM = std / sqrt(n)

        MeanSpec_all.(beh) = struct( ...
            'P', P_mean, ...% Power Spectral Density (mV²/Hz)
            'SEM', P_SEM, ...
            'nSessions', nUse, ...
            'validSession', validSession,...
            'theta_delta_mat_mean', theta_delta_mat_mean,...
            'theta_delta_mat_max', theta_delta_mat_max,...
            'theta_peak_freq', thetapks,...
            'theta_peaks',thetapeaks,...
            'thetapeak_mean',thetapeak_mean,...
            'thetapeak_sem',thetapeak_sem);
    end
end
stats = [];
for bi = 1:nBeh
    beh = beh_list{bi};
    % Collect theta_delta from each session
    theta_delta_sessions = nan(nChan, 16);  % nChan x nSessions
    for s = 1:16
        if ~isempty(MeanThetaDeltaPower_set{s}) && isfield(MeanThetaDeltaPower_set{s}, beh)
            td = MeanThetaDeltaPower_set{s}.(beh).theta_delta;
            if ~isempty(td) && numel(td) >= nChan
                theta_delta_sessions(:, s) = td(1:nChan)';
            end
        end
    end

    % Statistical test
    for i = 1:nChan
        data_i = theta_delta_sessions(i, :);
        data_i = data_i(~isnan(data_i));
        if numel(data_i) >= 5
            [p, ~, stat] = signrank(data_i, 1, "tail", "right", 'method', 'approximate');
            stats(bi, i, 1:2) = [p, stat.zval];
        else
            stats(bi, i, 1:2) = [NaN, NaN];
        end
    end
end
cd(datadir);save('Figure1_Jan25_review_v2','MeanSpec_set','MeanThetaDeltaPower_set','MeanSpec_all','stats','beh_list','layerName','nChan','nBeh','-v7.3'); % 'MeanThetaDeltaPower_set2',
else
% MeanSpec_set: per-session spectra (for Source Data 1c).
cd(datadir);load('Figure1_Jan25_review_v2','MeanSpec_all','MeanSpec_set','MeanThetaDeltaPower_set','stats','beh_list','layerName','nChan','nBeh');
end
%% ======================
% 3. Plot spectra (curves): below generate figure 1 c
% ============================
f=MeanSpec_all.f;
nChan=7;nBeh=7;
figure_name='Figure 1c - Mean LFP Spectra Across Sessions by behaviors';
figure('Name',figure_name,'Color','w');
layerName=hpc_layer_labels();
% Figure 1c plots immobility, running and SWS (beh_list indices 1, 6, 7).
pub_beh = [1 6 7];
for k = 1:numel(pub_beh)
    bi = pub_beh(k);
    subplot(1,3,k);
    beh = beh_list{bi};
    P = MeanSpec_all.(beh).P;
    SEM = MeanSpec_all.(beh).SEM;
    thetapeak_mean=MeanSpec_all.(beh).thetapeak_mean;
    thetapeak_sem=MeanSpec_all.(beh).thetapeak_sem;
    if isempty(P), continue; end
    for ch = 1:nChan
        y=(P(:,8-ch));%10*log10
        err=(SEM(:,8-ch));%10*log10
        hold on;plot(f, y, 'Color', defaultcolor7(ch,:), 'LineWidth', 1.5);
        hold on;patch([f(:); flip(f(:))], [y-err; flip(y+err)], defaultcolor7(ch,:), 'FaceAlpha',0.3, 'EdgeColor','none');
    end
    if ~isempty(thetapeak_mean)
        title(num2str([thetapeak_mean';thetapeak_sem'],2));%title(sprintf('Layer %d', ch));
    else
        title(beh);
    end
    xlabel([beh,'  Frequency (Hz)']); ylabel('Power (dB)');
    xlim([0 50]);

    if k == 1
        % Layers deep to superficial; one empty label per SEM patch.
        layer_display = flip(hpc_layer_labels());
        legend(reshape([layer_display; repmat({''},1,numel(layer_display))],1,[]), 'Interpreter','none');
    end
end
sgtitle(figure_name);save_figure(figure_name);

% Source Data 1c: per-session spectra (dB), one row per session x frequency bin.
% NaN: no bouts of that state in that session.
layer_tag = hpc_layer_labels('tags');
% Column names use the behavior names from behavior_labels.
if ~isequal(beh_list(1:6), behavior_labels('fields'))
    error('generate_Figure_1ce:behOrder', ...
        'beh_list no longer matches behavior_labels(''fields''); Source Data column names would be wrong.');
end
beh_tag = [behavior_labels('tags'), {'SWS'}];
f_col = f(:);                 % pmtm returns f as a column; guard anyway
ind_f = f_col <= 50;
nF = sum(ind_f);
T1c = table(repmat(f_col(ind_f), 16, 1), repelem((1:16)', nF, 1), ...
    'VariableNames', {'freq_hz','session'});
for k = 1:numel(pub_beh)
    beh = beh_list{pub_beh(k)};
    for ch = 1:nChan
        col = nan(nF*16, 1);
        for s = 1:16
            MS = MeanSpec_set{s};
            if isempty(MS) || ~isfield(MS, beh) || isempty(MS.(beh).P), continue; end
            col((s-1)*nF + (1:nF)) = 10*log10(MS.(beh).P(ind_f, ch));
        end
        T1c.([beh_tag{pub_beh(k)},'_',layer_tag{ch}]) = col;
    end
end
source_data_write('1c', T1c);
%----------------------------------------------------------------------------------
% below generate figure 1 e
figure_name='Figure 1e - Theta to Delta Ratio';
figure('Name',figure_name,'Color','w');
nChan=7;nBeh=7;stats = [];stats_N=[];
theta_delta_all = nan(nChan, 16, nBeh);  % kept for Source Data 1e; loop overwrites theta_delta_sessions
for bi = 1:nBeh
    beh = beh_list{bi};

    % Collect theta_delta from each session
    theta_delta_sessions = nan(nChan, 16);  % nChan x nSessions
    for s = 1:16
        if ~isempty(MeanThetaDeltaPower_set{s}) && isfield(MeanThetaDeltaPower_set{s}, beh)
            td = MeanThetaDeltaPower_set{s}.(beh).theta_delta;
            if ~isempty(td) && numel(td) >= nChan
                theta_delta_sessions(:, s) = td(1:nChan)';
            end
        end
    end
    theta_delta_all(:, :, bi) = theta_delta_sessions;

    % Statistical test
    for i = 1:nChan
        data_i = theta_delta_sessions(i, :);
        data_i = data_i(~isnan(data_i));
        stats_N(bi)=numel(data_i);
        if numel(data_i) >= 0
            [p, ~, stat] = signrank(data_i, 1, "tail", "right", 'method', 'approximate');
            stats(bi, i, 1:2) = [p, stat.zval];
        else
            stats(bi, i, 1:2) = [NaN, NaN];
        end
    end

    % Plot with shaded error bar
    hold on; shaded_errbar([1:nChan], theta_delta_sessions, defaultcolor7(bi,:));
end
xticks([1:nChan]); xticklabels(layerName(1:nChan)); yline(1,'k--');
title([ num2str(stats(:,:,1), 2)]);
xlabel([ num2str(stats(:,:,2), 2)]);
ylabel('Theta / Delta Power Ratio'); xlim([0.5 nChan+.5]);
% 6 maze states plus SWS; one empty label per SEM patch.
beh_display = [behavior_labels(), {'SWS'}];
legend(reshape([beh_display; repmat({''},1,numel(beh_display))],1,[]), 'Interpreter','none');
sgtitle(figure_name);save_figure(figure_name);

% Source Data 1e: one row per session, one column per state x layer.
% NaN: no bouts of that state in that session.
T1e = table((1:16)', 'VariableNames', {'session'});
for bi = 1:nBeh
    for ch = 1:nChan
        T1e.([beh_tag{bi},'_',layer_tag{ch}]) = theta_delta_all(ch, :, bi)';
    end
end
source_data_write('1e', T1e);
%% ======================