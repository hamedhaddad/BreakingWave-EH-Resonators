function fig_cscatter(ax, x, y, v, cmap, ms)
%FIG_CSCATTER  Scatter plot with marker colours from colour map cmap for the
%values v in [0, 1] (vector graphics).
if nargin < 6, ms = 3.5; end
nc = size(cmap, 1); idx = min(nc, max(1, round(v(:) * (nc - 1)) + 1));
for i = 1:numel(x)
    plot(ax, x(i), y(i), 'o', 'MarkerSize', ms, 'MarkerEdgeColor', cmap(idx(i), :), 'MarkerFaceColor', cmap(idx(i), :));
end
end
