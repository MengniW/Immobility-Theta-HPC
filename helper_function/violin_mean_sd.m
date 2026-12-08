function [hv, mu, sd] = violin_mean_sd(x, y, half_width, color)
% Draw the distribution of y as a narrow violin at x, with its mean and SD on top.
%   x          - center of the violin on the x-axis
%   y          - values (vector); NaN/Inf are ignored
%   half_width - half the violin's widest point, in x-axis units
%   color      - RGB fill color
%   hv (output)     - the violin's fill handle, for a legend
%   mu, sd (output) - mean(y) and std(y), drawn as a black dot and a +/- sd error bar
% The outline is a kernel density of y (ksdensity) from min(y) to max(y), scaled so
% its widest point is 2*half_width. The bandwidth is at least the gap between
% adjacent distinct values of y. A constant y is drawn as a flat line.
% Draws into the current axes and holds them.

y = y(isfinite(y));
if isempty(y)
    error('violin_mean_sd:empty', 'No finite values to draw at x = %g.', x);
end
mu = mean(y);
sd = std(y);
yv = unique(y);

hold on;
if numel(yv) > 1
    [~, ~, bw] = ksdensity(y);
    bw = max(bw, min(diff(yv)));
    yi = linspace(yv(1), yv(end), 200);
    f = ksdensity(y, yi, 'Bandwidth', bw);
    f = half_width * f(:)' / max(f);
    hv = fill([x - f, fliplr(x + f)], [yi, fliplr(yi)], color, ...
        'FaceAlpha', 0.6, 'EdgeColor', [0 0 0], 'LineWidth', 1);
else
    hv = plot(x + half_width * [-1 1], [yv yv], 'Color', color, 'LineWidth', 2);
end
errorbar(x, mu, sd, 'k.', 'LineWidth', 2, 'MarkerSize', 12);
end
