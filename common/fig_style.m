function S = fig_style()
%FIG_STYLE  Common style of the figures of the paper: serif (Times-type)
%fonts, black axes with inward ticks, no grid, standard MATLAB line colours,
%measured data in black.  Returns the colours and the figure widths (inches).
S.C1 = [0 0.447 0.741];      % blue
S.C2 = [0.850 0.325 0.098];  % red-orange
S.C3 = [0.466 0.674 0.188];  % green
S.C4 = [0.929 0.694 0.125];  % yellow
S.C7 = [0.635 0.078 0.184];  % dark red
S.C8 = [1 0 0];              % red
S.EXP = [0 0 0];             % measured data
S.GREY = [0.74 0.74 0.74];
S.DOUBLE = 6.3;              % full text width (in)
S.FS = 9;                    % axis label font size (pt)
S.FST = 8;                   % tick label and legend font size (pt)
S.FONT = 'Times New Roman';
set(0, 'DefaultAxesFontName', S.FONT, 'DefaultTextFontName', S.FONT, ...
       'DefaultAxesFontSize', S.FST, 'DefaultTextFontSize', S.FST, ...
       'DefaultAxesTickDir', 'in', 'DefaultAxesBox', 'on', ...
       'DefaultAxesLineWidth', 0.5, 'DefaultLineLineWidth', 0.9, ...
       'DefaultAxesXColor', 'k', 'DefaultAxesYColor', 'k', ...
       'DefaultFigureColor', 'w');
end
