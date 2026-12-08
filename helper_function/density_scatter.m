function h = density_scatter(X, Y, nbins, markersize)
% DENSITY_SCATTER  Scatter plot colored by point density.
%   h = density_scatter(X, Y)
%   h = density_scatter(X, Y, nbins)
%   h = density_scatter(X, Y, nbins, markersize)
%
%   X, Y       - data vectors (same length)
%   nbins      - number of bins per axis (default: 50)
%   markersize - marker size (default: 15)

if nargin < 3 || isempty(nbins),    nbins = 50;  end
if nargin < 4 || isempty(markersize), markersize = 15; end

% Remove NaNs
valid = ~isnan(X) & ~isnan(Y);
X = X(valid);
Y = Y(valid);

% Define bin edges
xedges = linspace(min(X), max(X), nbins+1);
yedges = linspace(min(Y), max(Y), nbins+1);

% Count points in each 2D bin
[~, xbin] = histc(X, xedges); %#ok<HISTC>
[~, ybin] = histc(Y, yedges); %#ok<HISTC>

% Clamp edge cases
xbin(xbin == nbins+1) = nbins;
ybin(ybin == nbins+1) = nbins;

% Build 2D histogram
counts = accumarray([xbin(:), ybin(:)], 1, [nbins, nbins]);

% Look up density for each point
density = arrayfun(@(xi,yi) counts(xi,yi), xbin, ybin);

% Sort so high-density points are drawn on top
[density, order] = sort(density);
X = X(order);
Y = Y(order);

% Plot
h = scatter(X, Y, markersize, density, 'filled');
colormap(parula);
cb = colorbar;
ylabel(cb, 'Density');
set(gcf, 'Color', 'w');
set(gca, 'FontSize', 15);

end
