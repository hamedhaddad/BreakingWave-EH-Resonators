function cb = fig_colorbar(f, ax, cmap, lims, label)
%FIG_COLORBAR  Colour bar drawn with patches to the right of ax (vector
%graphics).
p = get(ax, 'Position'); fp = get(f, 'Position');
w = 0.09 / fp(3); g = 0.06 / fp(3);
cb = axes('Parent', f, 'Position', [p(1) + p(3) + g, p(2), w, p(4)], 'Box', 'on', 'TickDir', 'in', ...
          'XTick', [], 'YAxisLocation', 'right', 'FontSize', 7, 'Layer', 'top', 'TickLabelInterpreter', 'latex');
hold(cb, 'on'); nc = size(cmap, 1); dy = (lims(2) - lims(1)) / nc;
for k = 1:nc
    y0 = lims(1) + (k - 1) * dy;
    patch(cb, [0 1 1 0], [y0 y0 y0 + dy y0 + dy], cmap(k, :), 'EdgeColor', 'none');
end
xlim(cb, [0 1]); ylim(cb, lims); ylabel(cb, label, 'FontSize', 8, 'Interpreter', 'latex');
end
