function ax = fig_axes(f, x, y, w, h)
%FIG_AXES  Axes at a given position (inches from the bottom-left corner).
p = get(f, 'Position'); W = p(3); H = p(4);
ax = axes('Parent', f, 'Units', 'normalized', 'Position', [x / W, y / H, w / W, h / H]);
hold(ax, 'on'); box(ax, 'on');
set(ax, 'TickDir', 'in', 'Layer', 'top', 'FontSize', fig_style_fs(), 'TickLabelInterpreter', 'latex');
end

function s = fig_style_fs()
s = 8;
end
