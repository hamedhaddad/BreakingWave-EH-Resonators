function fig_panel(ax, letter, dx)
%FIG_PANEL  Panel label "(a)" above the top-left corner of the axes.
if nargin < 3, dx = -0.12; end
text(ax, dx, 1.03, ['(' letter ')'], 'Units', 'normalized', 'FontSize', 9, ...
     'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left', 'Interpreter', 'latex');
end
