function MeanSpec = compute_behavior_SWS_LFP_spectrum(B, lfp, lfp_t, SWS, varargin)
% Compute mean LFP spectra for each behavior and SWS epochs, using bouts (segments) >= minDurSec.
%
% INPUTS
%   B       : struct of bout tables, e.g. B.running, B.immobility, ...
%             Each table must have fields: start_t, end_t, dur (sec).
%   lfp     : [N_samples x N_channels] LFP data (e.g., 7 layers)
%   lfp_t   : [N_samples x 1] time vector for LFP in seconds
%   SWS     : slow wave sleep epochs: start time | end time | duration; in sec
%
% OPTIONAL (Name-Value):
%   'Behaviors'  : cellstr or string array of behavior names in B
%                  (default: {'running','immobility','in_place_turn',...
%                             'head_scan','rear_like','mini_movement'})
%   'MinDurSec'  : minimum bout duration in seconds (default: 1)
%   'NW'         : time-bandwidth product for pmtm (default: 3)
%   'NFFT'       : FFT length for pmtm (default: choose from fs)
%
% OUTPUT
%   MeanSpec : struct with fields:
%       .f             : frequency vector (Hz)
%       .fs            : estimated LFP sampling rate
%       .behaviors     : list of behaviors analyzed
%       .<behavior>.P  : [nFreq x nChan] mean power spectrum
%       .<behavior>.nSegments : number of segments used
%       .<behavior>.nBouts    : number of bouts (>= MinDurSec) considered
%
% ---------- Parse options ----------
p = inputParser;
addParameter(p,'Behaviors', {'immobility','rear_like','mini_movement','head_scan','in_place_turn','running','SWS'}, ...
    @(c) iscellstr(c) || isstring(c));
addParameter(p,'MinDurSec', 1, @(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'NW', 3, @(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'NFFT', [], @(x) isempty(x) || (isnumeric(x)&&isscalar(x)&&x>0));
parse(p, varargin{:});
opt = p.Results;

beh_list = cellstr(opt.Behaviors);
minDur   = opt.MinDurSec;
NW       = opt.NW;

lfp_t = lfp_t(:);
nSamples = size(lfp,1);
nChan    = size(lfp,2);

assert(numel(lfp_t)==nSamples, 'lfp_t must have same length as number of rows in lfp.');

% Estimate fs from lfp_t
dt  = median(diff(lfp_t),'omitnan');
fs  = 1/dt;

% Choose NFFT if not given
if isempty(opt.NFFT)
    % ~2 sec window at this sampling rate
    baseN = round(2*fs);
    NFFT  = 2^nextpow2(baseN);
else
    NFFT = opt.NFFT;
end

MeanSpec = struct();
MeanSpec.fs        = fs;
MeanSpec.behaviors = beh_list;

all_f = [];

% ---------- Loop over behaviors ----------
for bi = 1:numel(beh_list)-1
    beh = beh_list{bi};

    if ~isfield(B, beh)
        warning('Behavior "%s" not found in B; skipping.', beh);
        MeanSpec.(beh) = struct('P',[],'nSegments',0,'nBouts',0);
        continue;
    end

    bouts = B.(beh);
    if isempty(bouts) || height(bouts)==0
        MeanSpec.(beh) = struct('P',[],'nSegments',0,'nBouts',0);
        continue;
    end

    % Keep bouts with dur >= minDur
    keepBout = bouts.dur >= minDur;
    bouts = bouts(keepBout, :);
    nBouts = height(bouts);

    if nBouts == 0
        MeanSpec.(beh) = struct('P',[],'nSegments',0,'nBouts',0);
        continue;
    end

    sumP = [];    % accumulated power (nFreq x nChan)
    nSegUsed = 0;

    % ----- Loop over bouts -----
    for k = 1:nBouts
        t0 = bouts.start_t(k);
        t1 = bouts.end_t(k);

        % Indices in LFP time that fall inside this bout
        idx = find(lfp_t >= t0 & lfp_t <= t1);

        if numel(idx) < fs   % fewer than 1 sec of LFP samples
            continue;
        end

        seg = lfp(idx, :);   % [len_seg x nChan]

        % Compute spectrum for each channel
        for ch = 1:nChan
            sig = seg(:, ch);

            [Pxx, f] = pmtm(sig, NW, NFFT, fs);

            if isempty(all_f)
                all_f = f;
            else
                % sanity check: frequencies should match
                if numel(f) ~= numel(all_f) || any(abs(f - all_f) > 1e-6)
                    error('Frequency grids from pmtm differ between segments.');
                end
            end

            if isempty(sumP)
                sumP = zeros(numel(f), nChan);
            end

            sumP(:, ch) = sumP(:, ch) + Pxx;
        end

        nSegUsed = nSegUsed + 1;
    end

    if nSegUsed == 0
        MeanSpec.(beh) = struct('P',[],'nSegments',0,'nBouts',nBouts);
    else
        MeanSpec.(beh) = struct( ...
            'P',          sumP / nSegUsed, ...
            'nSegments',  nSegUsed, ...
            'nBouts',     nBouts);
    end
end

MeanSpec.f = all_f;

% ---------- Loop over SWS epochs ----------
for bi = 1:size(SWS,1)
    MeanSpec.SWS = struct('P',[],'nSegments',0,'nBouts',0);
    keepBout = SWS(:,3) >= minDur;
    bouts = SWS(keepBout, :);
    nBouts = size(bouts,1);

    sumP = [];    % accumulated power (nFreq x nChan)
    nSegUsed = 0;

    % ----- Loop over bouts -----
    for k = 1:nBouts
        t0 = bouts(k,1);
        t1 = bouts(k,2);

        % Indices in LFP time that fall inside this bout
        idx = find(lfp_t >= t0 & lfp_t <= t1);

        if numel(idx) < fs   % fewer than 1 sec of LFP samples
            continue;
        end

        seg = lfp(idx, :);   % [len_seg x nChan]

        % Compute spectrum for each channel
        for ch = 1:nChan
            sig = seg(:, ch);

            [Pxx, f] = pmtm(sig, NW, NFFT, fs);

            if isempty(all_f)
                all_f = f;
            else
                % sanity check: frequencies should match
                if numel(f) ~= numel(all_f) || any(abs(f - all_f) > 1e-6)
                    error('Frequency grids from pmtm differ between segments.');
                end
            end

            if isempty(sumP)
                sumP = zeros(numel(f), nChan);
            end

            sumP(:, ch) = sumP(:, ch) + Pxx;
        end

        nSegUsed = nSegUsed + 1;
    end

    if nSegUsed == 0
        MeanSpec.SWS = struct('P',[],'nSegments',0,'nBouts',nBouts);
    else
        MeanSpec.SWS = struct( ...
            'P',          sumP / nSegUsed, ...
            'nSegments',  nSegUsed, ...
            'nBouts',     nBouts);
    end
end

%% ==========================================================
doPlot = false;   % set to false if you don't want automatic plotting
layername={'CA1 sp','CA1 sr','CA1 slm','DG oml','DG mml','DG gcl','CA3'};
if doPlot && ~isempty(MeanSpec.f)
    % Collect only behaviors that have non-empty spectra
    valid_beh = {};
    for bi = 1:numel(beh_list)
        beh = beh_list{bi};
        if isfield(MeanSpec, beh) && isfield(MeanSpec.(beh),'P') && ~isempty(MeanSpec.(beh).P)
            valid_beh{end+1} = beh; %#ok<AGROW>
        end
    end

    if ~isempty(valid_beh)
        f = MeanSpec.f(:);
        % Infer #channels from first valid behavior
        P0 = MeanSpec.(valid_beh{1}).P;
        [nFreq, nChan] = size(P0); %#ok<NASGU>

        if 1
        % ==========================================================
        %  Plot spectra: for each layer, one subplot; lines = behaviors
        % Subplot layout
        nRows = 4;%ceil(sqrt(nChan));
        nCols = 2;%ceil(nChan / nRows);

        figure('Name','LFP spectra by behavior and layer','Color','w');
        cmap = lines(numel(valid_beh)); % one color per behavior

        for ch = 1:nChan
            subplot(nRows, nCols, ch); hold on;

            for bi = 1:numel(valid_beh)
                beh = valid_beh{bi};
                P = MeanSpec.(beh).P;
                if size(P,1) ~= numel(f) || size(P,2) < ch
                    continue;
                end
                spec_ch = P(:, ch);  % [nFreq x 1]
                if all(~isfinite(spec_ch))
                    continue;
                end
                plot(f, 10*log10(spec_ch), 'LineWidth', 1.5, ...
                    'Color', cmap(bi,:));
            end

            xlabel('Frequency (Hz)');xlim([0 50])
            ylabel('Power (dB)');
            title(sprintf('Layer %d', ch));
            grid on;

            if ch == 1
                legend(strrep(valid_beh,'_','\_'), ...
                       'Location','bestoutside');
            end
        end

        else
        % ==========================================================
        %  Plot spectra: for each behavior, one subplot; lines = layers

        nRows = 2;%ceil(sqrt(nChan));
        nCols = 3;%ceil(nChan / nRows);

        figure('Name','LFP spectra by behavior and layer','Color','w');
        cmap = lines(nChan); % one color per behavior

        for bi = 1:numel(valid_beh)
            beh = valid_beh{bi};
            P = MeanSpec.(beh).P;
            subplot(nRows, nCols, bi); hold on;

            for ch = 1:nChan
                if size(P,1) ~= numel(f) || size(P,2) < ch
                    continue;
                end
                spec_ch = P(:, ch);  % [nFreq x 1]
                if all(~isfinite(spec_ch))
                    continue;
                end
                plot(f, 10*log10(spec_ch), 'LineWidth', 1.5, ...
                    'Color', cmap(ch,:));
            end

            xlabel('Frequency (Hz)');xlim([0 50])
            ylabel('Power (dB)');
            title(sprintf(beh));
            grid on;

            if ch == 1
                legend(strrep(layername,'_','\_'), ...
                       'Location','bestoutside');
            end
        end

        end
    else
        warning('No valid behavior spectra to plot.');
    end
end

end
