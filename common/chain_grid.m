function f = chain_grid(fn, zeta, fmin, fmax)
%CHAIN_GRID  Frequency grid for spectral integrals: uniform (0.05 Hz) plus
%121 points within +-30 half-power bandwidths of every resonance (31 points
%within +-15 if the global CHAIN_GRID_FAST is true: 0.2 % on the power).
global CHAIN_GRID_FAST
nr = 30; np_ = 121;
if ~isempty(CHAIN_GRID_FAST) && CHAIN_GRID_FAST, nr = 15; np_ = 31; end
if nargin < 3, fmin = 0.2; end
if nargin < 4, fmax = 100; end
g = (fmin:0.05:fmax)';
for r = 1:numel(fn)
    if fn(r) > fmin && fn(r) < fmax
        g = [g; fn(r) * (1 + zeta(r) * linspace(-nr, nr, np_)')];
    end
end
f = unique(g);
end
