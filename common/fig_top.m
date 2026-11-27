function fig_top(ax)
%FIG_TOP  Top border of axes that share their x axis with a second y axis.
xl = get(ax, 'XLim'); yl = get(ax, 'YLim');
plot(ax, xl, [yl(2) yl(2)], 'k-', 'LineWidth', 0.5, 'Clipping', 'off');
set(ax, 'XLim', xl, 'YLim', yl);
end
