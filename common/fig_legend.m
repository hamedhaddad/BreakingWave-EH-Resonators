function hl = fig_legend(ax, h, labels, loc, fs, pos)
%FIG_LEGEND  Legend with uniform line widths of the samples.  pos (optional)
%gives the lower-left corner of the legend in normalised units of ax; it is
%used for axes with a second y axis, where the automatic location may fail.
if nargin < 5, fs = 7; end
hl = legend(ax, h, labels, 'Location', loc, 'FontSize', fs, 'Interpreter', 'latex');
set(hl, 'AutoUpdate', 'off');
set(findobj(hl, 'Type', 'line'), 'LineWidth', 1.0);
if nargin >= 6
    set(hl, 'Units', 'normalized'); pa = get(ax, 'Position'); pl = get(hl, 'Position');
    set(hl, 'Position', [pa(1) + pos(1) * pa(3), pa(2) + pos(2) * pa(4), pl(3), pl(4)]);
end
end
