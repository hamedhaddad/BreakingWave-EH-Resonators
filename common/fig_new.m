function f = fig_new(w, h)
%FIG_NEW  New invisible figure of width w and height h (inches).
f = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 w h], 'Color', 'w');
set(f, 'PaperUnits', 'inches', 'PaperPosition', [0 0 w h], 'PaperSize', [w h]);
end
