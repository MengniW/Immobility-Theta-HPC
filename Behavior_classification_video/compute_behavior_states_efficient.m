function [S, B, params, P, K, signals] = compute_behavior_states_efficient(keypointCsv, all_time_sec, ratid, poscenter, varargin)
% COMPUTE_BEHAVIOR_STATES_EFFICIENT
%
% Behavior states from SLEAP keypoints, in three parts:
%   1. Clean, interpolate and smooth keypoint positions
%   2. Kinematics (speeds and angular rates)
%   3. Outlier filtering and state classification
%
% INPUTS:
%   keypointCsv   : Path to SLEAP .analysis.csv
%   all_time_sec  : Vector of time (sec) for all frames
%   ratid         : Integer Rat ID (determines pixel-to-cm conversion)
%   poscenter     : [x,y] center of maze (for some rats)
%
% OPTIONAL NAME-VALUE PAIRS:
%   'ScoreThresh' : Confidence threshold for keypoints (default 0.3)
%   'MaxGapSec'   : Max gap to fill in positions (default 0.5)
%   'RunSpeedThresh', 'ImmobileSpeedThresh', etc. (See code)
%   'OutlierK'    : Sigma threshold for outlier removal (default 9.0)
%   'ZRearLo'     : Z-score threshold for rearing (default -3)
%

% -------------------- Parameters --------------------
p = inputParser;
% Quantification Params
addParameter(p,'ScoreThresh',0.3,@(x)isnumeric(x));
addParameter(p,'MaxGapSec',0.5,@(x)isnumeric(x));
addParameter(p,'PosSmoothMethod', 'rlowess', @(x)ischar(x)||isstring(x)); % 'sgolay' or 'rlowess'
addParameter(p,'PosSmoothWin',      21, @(x)isnumeric(x) && mod(x,2)==1); % must be odd
% State Params
addParameter(p,'RunSpeedThresh',        10, @(x)isnumeric(x)); 
addParameter(p,'ImmobileSpeedThresh',    1, @(x)isnumeric(x));
addParameter(p,'HeadscanSpeedCap',      10, @(x)isnumeric(x)); % Max speed for head scan
addParameter(p,'ZRearLo',               -3, @(x)isnumeric(x));
addParameter(p,'GapFillSec',           0.10, @(x)isnumeric(x));
addParameter(p,'MinBoutSec',           0.20, @(x)isnumeric(x));
% Cleaning Params
addParameter(p,'ScoreMin',             0.30, @(x)isnumeric(x));
addParameter(p,'OutlierWinSec',        0.20, @(x)isnumeric(x));
addParameter(p,'OutlierK',              9.0, @(x)isnumeric(x)); % outlier threshold (SD)
addParameter(p,'OutlierReplace',      false, @(x)islogical(x));
addParameter(p,'SignalSmoothSec',      0.2, @(x)isnumeric(x)); % Light smoothing for signals
addParameter(p,'ZCalibSpeedBand', [20 40], @(v)isnumeric(v));

parse(p, varargin{:});
opt = p.Results;

%% ========================================================================
%% PART 1: QUANTIFICATION (Clean, Interpolate, Smooth Positions)
%% ========================================================================
T = readtable(keypointCsv);
T = sortrows(T,'frame_idx');

% --- Remove frames with NaN time ---
% If corrected time has NaNs (from alignment shift), remove them and re-index.
if any(isnan(all_time_sec))
    % 1. Identify valid frames (1-based)
    valid_mask = ~isnan(all_time_sec);
    valid_indices_1based = find(valid_mask);
    
    % 2. Filter Time Vector
    all_time_sec = all_time_sec(valid_mask);
    
    % 3. Filter & Remap Table T
    % SLEAP frame_idx is 0-based. Convert to 1-based to check against valid_indices.
    frame_orig_1based = T.frame_idx + 1;
    
    % Find which CSV rows match a valid time index
    [ism, new_locs] = ismember(frame_orig_1based, valid_indices_1based);
    
    % Keep only matching rows
    T = T(ism, :);
    
    % Update T.frame_idx to the new all_time_sec indices (0-based)
    T.frame_idx = new_locs(ism) - 1;
end

M = numel(all_time_sec);

names = {'head_L','head_R','neck','white_L','white_R','mid'};
frame_sleap = T.frame_idx + 1;
if any(frame_sleap < 1 | frame_sleap > M)
    error('SLEAP frame_idx out of bounds: min=%d, max=%d, M=%d.', ...
          min(frame_sleap), max(frame_sleap), M);
end

kp = struct(); 
scores_full = struct();

% Pull Data & Reindex
for i = 1:numel(names)
    nm = names{i};
    nm_pixel = [names{i},'_pixel'];
    x_col = sprintf('%s_x',nm); y_col = sprintf('%s_y',nm); s_col = sprintf('%s_score',nm);
    
    kp.(nm_pixel) = nan(M,2);
    kp.(nm_pixel)(frame_sleap,:) = [T.(x_col), T.(y_col)];
    
    scores_full.(nm) = nan(M,1);
    scores_full.(nm)(frame_sleap) = T.(s_col);
end

% Clean & Interpolate
for i = 1:numel(names)
    nm = names{i};
    nm_pixel = [names{i},'_pixel'];
    % Mark bad if score is low, score is NaN
    bad = (scores_full.(nm) < opt.ScoreThresh) | isnan(scores_full.(nm));
    
    pos = kp.(nm_pixel); 
    pos(bad,:) = NaN;
    
    [pos(:,1), ~] = fill_short_time_gaps(all_time_sec, pos(:,1), opt.MaxGapSec);
    [pos(:,2), ~] = fill_short_time_gaps(all_time_sec, pos(:,2), opt.MaxGapSec);
    kp.(nm) = pos;
end

% Pixel to cm, then smooth positions
% window: PosSmoothWin (default 21 frames)
win = opt.PosSmoothWin;
for i = 1:numel(names)
    nm = names{i};
    px = kp.(nm);
    
    % Convert to cm
    cm = pixel_to_cm(ratid, poscenter, px);
    
    % Smooth cm
    % 'omitnan' ignores missing samples
    cm(:,1) = smoothdata(cm(:,1), opt.PosSmoothMethod, win, 'omitnan');
    cm(:,2) = smoothdata(cm(:,2), opt.PosSmoothMethod, win, 'omitnan');
    kp.(nm) = cm;
end

% Derived Locations
centroid = mean(cat(3, kp.head_L, kp.head_R, kp.neck, kp.mid, kp.white_L, kp.white_R), 3, 'omitnan');
headMid  = 0.5 * (kp.head_L + kp.head_R);
body     = mean(cat(3, kp.white_L, kp.white_R, kp.mid), 3, 'omitnan');

% Vectors
v_head = headMid - kp.neck;

% Estimate Body Axis (No tail)
[v_body, angle_body_dir, body_axis_ok] = estimate_body_axis_simple_kp(kp, scores_full, opt.ScoreThresh);
dotp   = sum(v_body .* v_head, 2);
crossz = v_body(:,1).*v_head(:,2) - v_body(:,2).*v_head(:,1);
angle_head_on_body = wrapTo180_local(atan2d(crossz, dotp));

% Curvature
shoulderC = 0.5*(kp.white_L + kp.white_R);
a = kp.mid - shoulderC; b = kp.neck - kp.mid;
dotab = sum(a.*b,2); crossab = a(:,1).*b(:,2) - a(:,2).*b(:,1);
curvature_deg = wrapTo180_local(atan2d(crossab, dotab));

% Distances
len_head_neck = rownorm(headMid - kp.neck);
len_head_mid  = rownorm(headMid - kp.mid);
len_mid_neck  = rownorm(kp.mid - kp.neck);
lat_width     = rownorm(kp.white_R - kp.white_L);

% P Output Struct
P = struct();
P.time_sec = all_time_sec;
P.kp = kp;
P.scores = scores_full;
P.centroid = centroid;
P.headMid = headMid;
P.body = body;
P.angle_body_dir = angle_body_dir;
P.angle_head_on_body = angle_head_on_body;
P.body_axis_ok = body_axis_ok;
P.len_head_neck = len_head_neck;
P.len_head_mid = len_head_mid;
P.len_mid_neck = len_mid_neck;
P.lat_width = lat_width;
P.curvature_deg = curvature_deg;

%% ========================================================================
%% PART 2: KINEMATICS
%% ========================================================================
t = all_time_sec;
dt = [diff(t); NaN]; dt(dt<=0) = NaN; % Forward difference

d_over_dt     = @(x) [diff(x); NaN] ./ dt;
mag           = @(v) sqrt(sum(v.^2,2));
% (no smoothing at this step)

% Speeds
v_centroid_vec = [d_over_dt(centroid(:,1)), d_over_dt(centroid(:,2))];
v_head_vec     = [d_over_dt(headMid(:,1)),  d_over_dt(headMid(:,2))];
v_body_vec     = [d_over_dt(body(:,1)),     d_over_dt(body(:,2))];

centroid_speed = mag(v_centroid_vec);
head_speed     = mag(v_head_vec);
body_speed     = mag(v_body_vec);

% Angular Rates
angle_body_dir_rate     = circ_rate_deg(angle_body_dir, t);
angle_head_on_body_rate = circ_rate_deg(angle_head_on_body, t);
% Head direction and its rate (the rate feeds turn_rate, used to detect in-place turns)
angle_head_dir = wrapTo180_local(atan2d(v_head(:,2), v_head(:,1)));
angle_head_dir_rate = circ_rate_deg(angle_head_dir, t);

% K Output Struct
K = struct();
K.time_sec = t;
K.centroid_speed = centroid_speed;
K.head_speed = head_speed;
K.body_speed = body_speed;
K.angle_body_dir_rate = angle_body_dir_rate;
K.angle_head_dir_rate = angle_head_dir_rate;
K.angle_head_on_body_rate = angle_head_on_body_rate;
K.centroid_curvature = curvature_deg; % curvature from Part 1

%% ========================================================================
%% PART 3: STATES (outlier filtering + classification)
%% ========================================================================

% --- 3a. Outlier filter, z-score and smoothing ---
[signals, masks] = internal_robust_filter(P, K, opt);

keep = masks.keep;

% Map cleaned signals to vars for thresholding
body_speed_clean = signals.body_speed;
head_speed_clean = signals.head_speed;
cent_speed_clean = signals.centroid_speed;
turn_rate        = abs(signals.body_turn_rate + signals.head_turn_rate)/2;
hob_rate         = signals.head_body_turn_rate;
Z                = signals.Z;
body_rate        = signals.body_turn_rate;
head_rate        = signals.head_turn_rate;

% --- 3b. Raw State Detection ---

% 1) RUNNING
run_raw = keep & (body_speed_clean > opt.RunSpeedThresh);
running = gapfill_then_prune(run_raw, keep, t, opt.GapFillSec, opt.MinBoutSec);

% 2) IMMOBILITY (centroid speed)
imm_raw = keep & (cent_speed_clean <= opt.ImmobileSpeedThresh); 
immobility = gapfill_then_prune(imm_raw, keep, t, opt.GapFillSec, opt.MinBoutSec);

% Data-driven Thresholds
pr = 0.75;
opt.OmegaTurn   = quantile(turn_rate(running), pr);
opt.OmegaScanHi = quantile(abs(hob_rate(running)), pr);

% 3) REAR-LIKE
% Logic: Troughs in Z, expanded to zero-crossings.
% A bout is kept only if its 95th-percentile speed is below 10 cm/s.
rear_raw  = rear_mask_from_Z_troughs_robust(Z, keep, body_speed_clean, opt.ZRearLo, 0, 10);
rear_like = gapfill_then_prune(rear_raw, keep, t, opt.GapFillSec, opt.MinBoutSec);

% 4) IN-PLACE TURN
ipt_raw = keep & (turn_rate > opt.OmegaTurn);
in_place_turn = gapfill_then_prune(ipt_raw, keep, t, opt.GapFillSec, opt.MinBoutSec);

% 5) HEAD SCAN
head_scan_raw = keep & (abs(hob_rate) > opt.OmegaScanHi) & (body_speed_clean < opt.HeadscanSpeedCap);
head_scan = gapfill_then_prune(head_scan_raw, keep, t, opt.GapFillSec, opt.MinBoutSec);

% 6) MINI MOVEMENT (Leftover)
other_raw = keep & ~running & ~immobility & ~rear_like & ~in_place_turn & ~head_scan;
mini_movement = gapfill_then_prune(other_raw, keep, t, opt.GapFillSec, opt.MinBoutSec);

unlabeled_raw = keep & ~(running | immobility | in_place_turn | rear_like | head_scan | mini_movement);

% --- 3c. Exclusivity Resolution ---
% Priority: Rear > Scan > Turn > Run > Immobility
imm2  = immobility;
rear2 = rear_like;
scan2 = head_scan;
ipt2  = in_place_turn;
run2  = running;
mini2 = mini_movement;

imm2  = imm2 & ~(run2 | rear2 | scan2 | ipt2);
scan2 = scan2 & ~rear2;
ipt2  = ipt2 & ~rear2 & ~scan2;
run2  = run2 & ~rear2 & ~scan2 & ~ipt2;

% --- 3c-2. Final Pruning (Min Duration Only) ---
% Exclusivity cuts can create tiny fragments. Prune them.
% gapSec=0: distinct bouts are not bridged; only short ones are deleted.
imm2  = gapfill_then_prune(imm2,  keep, t, 0, opt.MinBoutSec);
rear2 = gapfill_then_prune(rear2, keep, t, 0, opt.MinBoutSec);
scan2 = gapfill_then_prune(scan2, keep, t, 0, opt.MinBoutSec);
ipt2  = gapfill_then_prune(ipt2,  keep, t, 0, opt.MinBoutSec);
run2  = gapfill_then_prune(run2,  keep, t, 0, opt.MinBoutSec);
mini2 = gapfill_then_prune(mini2, keep, t, 0, opt.MinBoutSec);

% Re-calculate "Leftover Unlabeled"
unlabeled = keep & ~(run2 | imm2 | ipt2 | rear2 | scan2 | mini2);

% --- 3d. Packaging Output ---
S = struct();
S.running       = run2;
S.immobility    = imm2;
S.in_place_turn = ipt2;
S.rear_like     = rear2;
S.head_scan     = scan2;
S.mini_movement = mini2;
S.unlabeled     = unlabeled;
S.keep          = keep;

% Raw copies
S.running_raw       = running;
S.immobility_raw    = immobility;
S.in_place_turn_raw = in_place_turn;
S.rear_like_raw     = rear_like;
S.head_scan_raw     = head_scan;
S.unlabeled_raw     = unlabeled_raw;

% Bout Tables
B = struct();
B.running       = bout_table(run2, t);
B.immobility    = bout_table(imm2, t);
B.in_place_turn = bout_table(ipt2, t);
B.rear_like     = bout_table(rear2, t);
B.head_scan     = bout_table(scan2, t);
B.mini_movement = bout_table(mini2, t);

% Params
params = opt;
params.n_kept_frames = sum(keep);
params.frac_kept_over_all_frames = sum(keep) / max(1,M); % fraction of frames kept

% --- Compute Coverage Tables (Full) ---
labels = {'immobility','rear_like','mini_movement','head_scan','in_place_turn','running','unlabeled','bad_data'};
masks_raw = {S.immobility_raw, S.rear_like_raw, S.mini_movement, S.head_scan_raw, S.in_place_turn_raw, S.running_raw, S.unlabeled_raw, ~keep};
masks_ex  = {S.immobility, S.rear_like, S.mini_movement, S.head_scan, S.in_place_turn, S.running, S.unlabeled, ~keep};

% Helper for table creation
function tbl = make_cov_table(lbls, msks, t, N, N_keep)
    n = numel(lbls);
    fr = zeros(n,1); sec = zeros(n,1); fa = zeros(n,1); fk = zeros(n,1);
    for i=1:n
        fr(i) = sum(msks{i});
        sec(i)= sum(bout_table(msks{i}, t).dur, 'omitnan');
        fa(i) = fr(i)/max(1,N);
        fk(i) = fr(i)/max(1,N_keep);
    end
    tbl = table(lbls', fr, sec, fa, fk, ...
        'VariableNames', {'label','frames','seconds','frac_of_all','frac_of_kept'});
end

params.coverage_table_raw       = make_cov_table(labels, masks_raw, t, M, sum(keep));
params.coverage_table_exclusive = make_cov_table(labels, masks_ex,  t, M, sum(keep));

% --- Compute Overlap Matrices (Required for summary) ---
function ov = compute_overlap(lbls, msks, N_keep)
    n = numel(lbls);
    mat = zeros(n,n);
    for r=1:n
        for c=1:n
            % Intersection count
            mat(r,c) = sum(msks{r} & msks{c});
        end
    end
    ov.state_order = lbls;
    ov.matrix_frames = mat;
    ov.matrix_frac_of_kept = mat ./ max(1,N_keep);
end

params.overlap = compute_overlap(labels, masks_raw, sum(keep));
params.overlap_exclusive = compute_overlap(labels, masks_ex, sum(keep));

end

%% ========================================================================
%% HELPER FUNCTIONS
%% ========================================================================

% --- Internal Robust Filter ---
function [signals, masks] = internal_robust_filter(P, K, opt)
    % Gather
    N = numel(P.time_sec);
    signals = struct();
    signals.body_speed = K.body_speed;
    signals.centroid_speed = K.centroid_speed;
    signals.head_speed = K.head_speed;
    signals.body_turn_rate = K.angle_body_dir_rate;
    signals.head_turn_rate = K.angle_head_dir_rate;
    signals.head_body_turn_rate = K.angle_head_on_body_rate;
    
    % Confidence
    score_min = opt.ScoreMin;
    kp_list = {P.kp.head_L, P.kp.head_R, P.kp.neck, P.kp.mid, P.kp.white_L, P.kp.white_R};
    s_list  = {P.scores.head_L, P.scores.head_R, P.scores.neck, P.scores.mid, P.scores.white_L, P.scores.white_R};
    
    sc_mat = nanmin(cat(2, s_list{:}), [], 2);
    finite = true(N,1);
    for i=1:numel(kp_list), finite = finite & all(isfinite(kp_list{i}),2); end
    conf_ok = (sc_mat >= score_min) & finite;
    
    % Z Proxy Calculation
    L1 = P.len_head_neck; L2 = P.len_mid_neck; L3 = P.len_head_mid;
    Ssum = L1 + L2 + L3;
    spd = signals.centroid_speed;
    v1 = opt.ZCalibSpeedBand(1); v2 = opt.ZCalibSpeedBand(2);
    
    cal = conf_ok & isfinite(Ssum) & isfinite(spd) & (spd>=v1) & (spd<=v2);
    muS = mean(Ssum(cal), 'omitnan');
    sigS = std(Ssum(cal), 'omitnan');
    if isnan(muS), muS=nanmean(Ssum); sigS=nanstd(Ssum); end
    if sigS==0, sigS=1; end
    signals.Z = (Ssum - muS) ./ sigS;
    
    % Hampel & Outlier
    winPts = round(opt.OutlierWinSec / median(diff(P.time_sec),'omitnan'));
    if winPts<3, winPts=3; end
    
    fields = {'body_speed','centroid_speed','body_turn_rate','head_turn_rate','head_body_turn_rate','Z'};
    
    finite_all = true(N,1);
    core_outlier = false(N,1);
    
    for i=1:numel(fields)
        fn = fields{i};
        x = signals.(fn);
        
        % Check finite
        bad_val = ~isfinite(x);
        finite_all(bad_val) = false;
        
        % Hampel
        [x_clean, is_out] = fast_hampel(x, winPts, opt.OutlierK);
        signals.(fn) = x_clean; % Replace with clean
        
        core_outlier = core_outlier | is_out;
    end
    
    masks.keep = conf_ok & finite_all & ~core_outlier;
    
    % --- Light Signal Smoothing ---
    fns = fieldnames(signals);
    winPts = round(opt.SignalSmoothSec / median(diff(P.time_sec),'omitnan'));
    if winPts < 1, winPts=1; end
    if mod(winPts,2)==0, winPts=winPts+1; end % Force odd for zero phase shift
    for i=1:numel(fns)
        signals.(fns{i}) = smoothdata(signals.(fns{i}), 'gaussian', winPts, 'omitnan');
    end
end

function [x_clean, outMask] = fast_hampel(x, win, K)
    x = x(:);
    medx = movmedian(x, win, 'omitnan');
    madx = movmad(x, win, 1, 'omitnan');
    sig  = 1.4826 * madx;
    outMask = isfinite(x) & abs(x - medx) > (K * sig);
    x_clean = x;
    x_clean(outMask) = NaN; % Drop outliers
end

function rear_mask = rear_mask_from_Z_troughs_robust(Z, keep, body_speed, depth, zeroL, maxSpd)
    N = numel(Z);
    rear_mask = false(N,1);
    valid = keep & isfinite(Z);
    if ~any(valid), return; end
    
    % Find troughs
    negZ = -Z; negZ(~valid) = NaN;
    [~, locs] = findpeaks(negZ, 'MinPeakHeight', -depth);
    
    for k=1:numel(locs)
        c = locs(k);
        % Expand Back
        s = c;
        while s>1 && keep(s-1) && Z(s-1) < zeroL
            s = s - 1;
        end
        % Expand Fwd
        e = c;
        while e<N && keep(e+1) && Z(e+1) < zeroL
            e = e + 1;
        end
        
        % Speed check (95th percentile)
        segBits = body_speed(s:e);
        if quantile(segBits, 0.95) < maxSpd % Allow 5% of frames to be noisy
            rear_mask(s:e) = true;
        end
    end
    rear_mask(~keep) = false;
end

% --- Standard Helpers ---
function Z = gapfill_then_prune(mask, keep, t, gapSec, minSec)
    mask = logical(mask(:)); keep = logical(keep(:));
    if ~any(mask), Z=mask&keep; return; end
    mask(~keep)=false;
    
    % Gap Fill
    d=diff([false;mask;false]); s=find(d==1); e=find(d==-1)-1;
    for i=1:numel(e)-1
        if t(s(i+1)) - t(e(i)) < gapSec && all(keep(e(i)+1:s(i+1)-1))
            mask(e(i)+1:s(i+1)-1) = true;
        end
    end
    % Prune
    d=diff([false;mask;false]); s=find(d==1); e=find(d==-1)-1;
    for k=1:numel(s)
        if t(e(k)) - t(s(k)) < minSec
            mask(s(k):e(k)) = false;
        end
    end
    Z = mask & keep;
end

function tbl = bout_table(mask, t)
    mask = logical(mask(:)); 
    d=diff([false;mask;false]); s=find(d==1); e=find(d==-1)-1;
    if isempty(s)
         tbl=table([],[],[],[],[],[],'VariableNames',{'start_t','end_t','dur','start_idx','end_idx','n_frames'});
         return;
    end
    % Mapped directly from mask transitions
    dur = t(e) - t(s);
    tbl=table(t(s), t(e), dur, uint32(s), uint32(e), uint32(e-s+1), ...
        'VariableNames',{'start_t','end_t','dur','start_idx','end_idx','n_frames'});
end

function [y,mask] = fill_short_time_gaps(t,x,maxGap)
    y=x(:); mask=false(size(y));
    isn=isnan(y);
    if ~any(isn), return; end
    d=diff([false;isn;false]); s=find(d==1); e=find(d==-1)-1;
    for k=1:numel(s)
       L=s(k)-1; R=e(k)+1;
       % Check index bounds and that boundary times are valid
       if L<1 || R>numel(y) || isnan(y(L)) || isnan(y(R)) || isnan(t(L)) || isnan(t(R)), continue; end
       if t(R)-t(L) <= maxGap
           y(s(k):e(k)) = interp1([t(L) t(R)], [y(L) y(R)], t(s(k):e(k)));
           mask(s(k):e(k)) = true;
       end
    end
end

function n = rownorm(X), n=sqrt(sum(X.^2,2)); end
function ang = wrapTo180_local(ang)
    ang = mod(ang+180,360); ang(ang<=0)=ang(ang<=0)+360; ang=ang-180; 
end
function rate = circ_rate_deg(a,t)
   th=deg2rad(a(:)); 
   % Forward difference for t
   dt=[diff(t(:)); NaN];
   
   % Forward difference for angle
   dth=atan2(sin(diff(th)),cos(diff(th))); % Returns N-1 points
   
   rate=[rad2deg(dth)./dt(1:end-1); NaN];
end

function [v_body, angle_body_dir, ok] = estimate_body_axis_simple_kp(kp, S, score_min)
    v_spine = kp.neck - kp.mid;
    ok_spine = all(isfinite(v_spine),2) & min(S.mid, S.neck)>=score_min;
    
    wC = (kp.white_L + kp.white_R)/2;
    v_sh = kp.neck - wC;
    ok_sh = all(isfinite(v_sh),2) & min([S.white_L,S.white_R,S.neck],[],2)>=score_min;
    
    v_body = nan(size(kp.mid,1),2);
    v_body(ok_spine,:) = v_spine(ok_spine,:);
    use_sh = ~ok_spine & ok_sh;
    v_body(use_sh,:) = v_sh(use_sh,:);
    
    len = sqrt(sum(v_body.^2,2));
    minLen = 0.25 * median(len,'omitnan');
    ok = isfinite(len) & (len >= minLen);
    v_body(ok,:) = v_body(ok,:) ./ len(ok);
    angle_body_dir = nan(size(ok));
    angle_body_dir(ok) = wrapTo180_local(atan2d(v_body(ok,2), v_body(ok,1)));
end

function position_cm=pixel_to_cm(ratid, poscenter,position_pixel)
    if ratid==1138 || ratid==1140 || ratid==1141 
        mazecenter=[439,234];%pixel
        pixel_to_cm_xr=0.4245; %cm/pixel
        pixel_to_cm_xl=0.4045; %cm/pixel
        pixel_to_cm_yu=0.4404; %cm/pixel
        pixel_to_cm_yd=0.4784; %cm/pixel
        position_pixel(:,1)=position_pixel(:,1)-mazecenter(1);
        position_pixel(:,2)=position_pixel(:,2)-mazecenter(2);
        ind=position_pixel(:,1)>0;
        position_pixel(ind,1)=position_pixel(ind,1)*pixel_to_cm_xr;
        position_pixel(~ind,1)=position_pixel(~ind,1)*pixel_to_cm_xl;
        ind=position_pixel(:,2)>0;
        position_pixel(ind,2)=position_pixel(ind,2)*pixel_to_cm_yu;
        position_pixel(~ind,2)=position_pixel(~ind,2)*pixel_to_cm_yd;
        position_pixel(:,2)=-position_pixel(:,2);
    elseif ratid>=1142 
        pixel_to_cm_x=0.4230; % cm/pixel 
        pixel_to_cm_y=0.4716; % cm/pixel 
        position_pixel(:,1)=(position_pixel(:,1)-poscenter(1))*pixel_to_cm_x;
        position_pixel(:,2)=-(position_pixel(:,2)-poscenter(2))*pixel_to_cm_y;
    end
    position_cm=position_pixel;
end
