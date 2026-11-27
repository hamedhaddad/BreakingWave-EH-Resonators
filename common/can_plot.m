function ok = can_plot()
%CAN_PLOT  True when figures can be displayed.
ok = usejava('jvm') && feature('ShowFigureWindows');
end
