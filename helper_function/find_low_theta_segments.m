function [segments,maskout] = find_low_theta_segments(thetaZ, velocity, fs, minDur, doPlot, thresh)
% Find segments where theta is low AND the animal is slow.
%   thetaZ   : vector of theta power (z-score)
%   velocity : vector (same length as thetaZ) of speed in cm/s
%   fs       : sampling rate in Hz
%   minDur   : minimum segment duration in seconds (required; effective floor is 0.2 s)
%   doPlot   : (optional) if true, plot thetaZ with shaded segments
%   thresh   : (optional) theta z-score threshold (default -1)
%   segments : [N x 6] - cols 1-2 start/end time (s), 3-4 start/end index,
%              5 duration (s), 6 mean velocity
%   maskout  : [numel(thetaZ) x 1] per-sample vector holding each segment's duration
%
% A sample qualifies when thetaZ < thresh AND velocity < 10 cm/s; runs lasting
% >= max(minDur, 0.2) s are returned.

    % Parameters
    if nargin<6
        thresh = -1;
    end
    %minDur  = 0.2;          % seconds
    minSamples = round(minDur * fs);

    % Boolean mask of below-threshold samples
    lowMask = thetaZ < thresh & velocity<10;

    % Find start/stop indices of runs
    dMask = diff([0; lowMask; 0]);
    startIdx = find(dMask == 1);
    endIdx   = find(dMask == -1) - 1;

    % Keep only runs long enough
    valid = (endIdx - startIdx + 1) >= minSamples;
    startIdx = startIdx(valid);
    endIdx   = endIdx(valid);

    % Convert to seconds
    segments = [[startIdx, endIdx] / fs,[startIdx, endIdx]];
    segments(:,5)=segments(:,2)-segments(:,1);
    ind=segments(:,5)>=0.2;segments=segments(ind,:);
    
    maskout=zeros(length(thetaZ),1);
    for i=1:size(segments,1)
        ind=segments(i,3):segments(i,4);
        segments(i,6)=nanmean(velocity(ind));
        maskout(ind)=segments(i,5);
    end

    fprintf('Found %d low-theta segments (>= %.2fs)\n', size(segments,1), minDur);

    % Optional plotting
    if nargin > 2 && doPlot
        t = (0:numel(thetaZ)-1) / fs; % time vector

        figure; hold on;
        plot(t, thetaZ, 'k'); % plot theta z-score
        yline(thresh,'r--','Threshold = -1');

        % Shade segments
        yl = ylim;
        for i = 1:size(segments,1)
            patch([segments(i,1) segments(i,2) segments(i,2) segments(i,1)], ...
                  [yl(1) yl(1) yl(2) yl(2)], ...
                  [0.8 0.8 1], 'FaceAlpha',0.4, 'EdgeColor','none');
        end

        xlabel('Time (s)');
        ylabel('Theta power (z-score)');
        title('Low-theta segments (< -1, >= 0.1 s)');
        hold off;
    end
end
