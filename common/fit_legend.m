function fit_legend(lg, f)
%FIT_LEGEND  Widen a legend box so that LaTeX entries stay inside it.
%MATLAB sizes legend boxes before the LaTeX text is laid out, so that long
%entries can extend beyond the box in the exported PDF. The box is widened
%by the factor f (default 1.15), keeping its right edge when the legend is in
%the right half of the axes and its left edge otherwise.
if nargin < 2, f = 1.15; end
drawnow;
u = lg.Units; lg.Units = 'normalized';
p = lg.Position; w = p(3) * f;
if p(1) + p(3) / 2 > 0.5, p(1) = p(1) + p(3) - w; end
p(3) = w; lg.Position = p; lg.Units = u;
end
