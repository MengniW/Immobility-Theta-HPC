function MeanPower = compute_behavior_SWS_theta_delta(B, theta_power, delta_power, power_t, SWS, varargin)
% Compute mean theta power, delta power, and theta/delta ratio for each behavior and SWS epochs.
%
% INPUTS
%   B           : struct of bout tables, e.g. B.running, B.immobility, ...
%                 Each table must have fields: start_t, end_t, dur (sec).
%   theta_power : [N_samples x N_channels] theta power data
%   delta_power : [N_samples x N_channels] delta power data
%   power_t     : [N_samples x 1] time vector for power data in seconds
%   SWS         : slow wave sleep epochs: start time | end time | duration; in sec
%
% OPTIONAL (Name-Value):
%   'Behaviors'  : cellstr or string array of behavior names in B
%                  (default: {'running','immobility','in_place_turn',...
%                             'head_scan','rear_like','mini_movement','SWS'})
%   'MinDurSec'  : minimum bout duration in seconds (default: 1)
%
% OUTPUT
%   MeanPower : struct with fields:
%       .behaviors     : list of behaviors analyzed
%       .<behavior>.theta_mean     : [1 x nChan] mean theta power
%       .<behavior>.delta_mean     : [1 x nChan] mean delta power
%       .<behavior>.theta_delta    : [1 x nChan] mean theta/delta ratio
%       .<behavior>.theta_all      : [nSamples_total x nChan] all theta values
%       .<behavior>.delta_all      : [nSamples_total x nChan] all delta values
%       .<behavior>.nSamples       : number of samples used
%       .<behavior>.nBouts         : number of bouts (>= MinDurSec) considered
%
% ---------- Parse options ----------
p = inputParser;
addParameter(p,'Behaviors', {'immobility','rear_like','mini_movement','head_scan','in_place_turn','running','SWS'}, ...
    @(c) iscellstr(c) || isstring(c));
addParameter(p,'MinDurSec', 0.2, @(x)isnumeric(x)&&isscalar(x)&&x>0);
parse(p, varargin{:});
opt = p.Results;

beh_list = cellstr(opt.Behaviors);
minDur   = opt.MinDurSec;

power_t = power_t(:);
nSamples = size(theta_power, 1);
nChan    = size(theta_power, 2);

assert(numel(power_t)==nSamples, 'power_t must have same length as number of rows in theta_power.');
assert(size(delta_power,1)==nSamples && size(delta_power,2)==nChan, ...
    'delta_power must have same dimensions as theta_power.');

MeanPower = struct();
MeanPower.behaviors = beh_list;

% ---------- Loop over behaviors (excluding SWS which is handled separately) ----------
for bi = 1:numel(beh_list)
    beh = beh_list{bi};
    
    % Skip SWS here - handled separately below
    if strcmpi(beh, 'SWS')
        continue;
    end
    
    if ~isfield(B, beh)
        warning('Behavior "%s" not found in B; skipping.', beh);
        MeanPower.(beh) = struct('theta_mean',[],'delta_mean',[],'theta_delta',[],...
            'theta_all',[],'delta_all',[],'nSamples',0,'nBouts',0);
        continue;
    end
    
    bouts = B.(beh);
    if isempty(bouts) || height(bouts)==0
        MeanPower.(beh) = struct('theta_mean',[],'delta_mean',[],'theta_delta',[],...
            'theta_all',[],'delta_all',[],'nSamples',0,'nBouts',0);
        continue;
    end
    
    % Keep bouts with dur >= minDur
    keepBout = bouts.dur >= minDur;
    bouts = bouts(keepBout, :);
    nBouts = height(bouts);
    
    if nBouts == 0
        MeanPower.(beh) = struct('theta_mean',[],'delta_mean',[],'theta_delta',[],...
            'theta_all',[],'delta_all',[],'nSamples',0,'nBouts',nBouts);
        continue;
    end
    
    % Collect all samples from all bouts
    theta_collected = [];
    delta_collected = [];
    
    % ----- Loop over bouts -----
    for k = 1:nBouts
        t0 = bouts.start_t(k);
        t1 = bouts.end_t(k);
        
        % Indices in power time that fall inside this bout
        idx = find(power_t >= t0 & power_t <= t1);
        
        if isempty(idx)
            continue;
        end
        
        theta_collected = [theta_collected; theta_power(idx, :)];
        delta_collected = [delta_collected; delta_power(idx, :)];
    end
    
    nSamplesUsed = size(theta_collected, 1);
    
    if nSamplesUsed == 0
        MeanPower.(beh) = struct('theta_mean',[],'delta_mean',[],'theta_delta',[],...
            'theta_all',[],'delta_all',[],'nSamples',0,'nBouts',nBouts);
    else
        % Calculate mean theta, delta, and ratio
        theta_mean = mean(theta_collected, 1, 'omitnan');
        delta_mean = mean(delta_collected, 1, 'omitnan');
        theta_delta_ratio = theta_mean ./ delta_mean;
        
        MeanPower.(beh) = struct( ...
            'theta_mean',   theta_mean, ...
            'delta_mean',   delta_mean, ...
            'theta_delta',  theta_delta_ratio, ...
            'theta_all',    theta_collected, ...
            'delta_all',    delta_collected, ...
            'nSamples',     nSamplesUsed, ...
            'nBouts',       nBouts);
    end
end

% ---------- Handle SWS epochs ----------
if ~isempty(SWS) && size(SWS,1) > 0
    keepBout = SWS(:,3) >= minDur;
    bouts = SWS(keepBout, :);
    nBouts = size(bouts, 1);
    
    % Collect all samples from all SWS bouts
    theta_collected = [];
    delta_collected = [];
    
    for k = 1:nBouts
        t0 = bouts(k, 1);
        t1 = bouts(k, 2);
        
        % Indices in power time that fall inside this bout
        idx = find(power_t >= t0 & power_t <= t1);
        
        if isempty(idx)
            continue;
        end
        
        theta_collected = [theta_collected; theta_power(idx, :)];
        delta_collected = [delta_collected; delta_power(idx, :)];
    end
    
    nSamplesUsed = size(theta_collected, 1);
    
    if nSamplesUsed == 0
        MeanPower.SWS = struct('theta_mean',[],'delta_mean',[],'theta_delta',[],...
            'theta_all',[],'delta_all',[],'nSamples',0,'nBouts',nBouts);
    else
        % Calculate mean theta, delta, and ratio
        theta_mean = mean(theta_collected, 1, 'omitnan');
        delta_mean = mean(delta_collected, 1, 'omitnan');
        theta_delta_ratio = theta_mean ./ delta_mean;
        
        MeanPower.SWS = struct( ...
            'theta_mean',   theta_mean, ...
            'delta_mean',   delta_mean, ...
            'theta_delta',  theta_delta_ratio, ...
            'theta_all',    theta_collected, ...
            'delta_all',    delta_collected, ...
            'nSamples',     nSamplesUsed, ...
            'nBouts',       nBouts);
    end
else
    MeanPower.SWS = struct('theta_mean',[],'delta_mean',[],'theta_delta',[],...
        'theta_all',[],'delta_all',[],'nSamples',0,'nBouts',0);
end

end
