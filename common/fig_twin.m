function ax2 = fig_twin(ax)
%FIG_TWIN  Second y axis on the right of ax (same x axis).
ax2 = axes('Parent', get(ax, 'Parent'), 'Units', get(ax, 'Units'), 'Position', get(ax, 'Position'), ...
           'Color', 'none', 'YAxisLocation', 'right', 'XAxisLocation', 'bottom', 'XTick', [], ...
           'XLim', get(ax, 'XLim'), 'XScale', get(ax, 'XScale'), 'Box', 'off', 'TickDir', 'in', 'FontSize', 8, 'TickLabelInterpreter', 'latex');
hold(ax2, 'on');
set(ax, 'Box', 'off');      % avoid ticks of ax on the right-hand side
end
