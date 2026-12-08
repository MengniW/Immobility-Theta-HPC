function save_figure(figure_title, fontsize, savedir)
%SAVE_FIGURE Save the current figure as .fig.
%
%   save_figure(title)                     save the figure as drawn
%   save_figure(title, fontsize)           also add the title as an annotation and
%                                          set line widths, marker sizes and axis
%                                          font sizes
%   save_figure(title, fontsize, savedir)  as above, to the given folder
%   save_figure(title, [], savedir)        save as drawn, to the given folder
%
% The default folder is setup_paths().figures_dir (created if missing).

if nargin < 2
    fontsize = [];
end

if nargin < 3 || isempty(savedir)
    savedir = setup_paths().figures_dir;
end

if ~isempty(fontsize)
    annotation('textbox', [0.4, 1, 0, 0], 'string', figure_title, ...
        'FontSize', fontsize, 'Interpreter', 'none');
    set(findall(gcf, 'Type', 'Line'), 'LineWidth', 1, 'MarkerSize', fontsize / 2);
    set(gcf, 'color', 'w');
    set(findobj(gcf, 'type', 'axes'), 'FontSize', fontsize);
end

if ~exist(savedir, 'dir')
    mkdir(savedir);
end

saveas(gcf, fullfile(savedir, [figure_title, '.fig']));
end
