function h = fig_shade(ax, x1, x2, col, dir)
%FIG_SHADE  Shaded band x1..x2 (dir = 'x', vertical band) or y1..y2
%(dir = 'y', horizontal band) behind the curves of ax.
if nargin < 5, dir = 'x'; end
yl = get(ax, 'YLim'); xl = get(ax, 'XLim');
if strcmp(dir, 'x')
    h = patch(ax, [x1 x2 x2 x1], [yl(1) yl(1) yl(2) yl(2)], col, 'EdgeColor', 'none');
else
    h = patch(ax, [xl(1) xl(2) xl(2) xl(1)], [x1 x1 x2 x2], col, 'EdgeColor', 'none');
end
uistack_bottom(ax, h);
set(ax, 'XLim', xl, 'YLim', yl);
end

function uistack_bottom(ax, h)
c = get(ax, 'Children'); c = c(c ~= h);
set(ax, 'Children', [c; h]);
end
