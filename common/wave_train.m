function [t, F, tk, Ak] = wave_train(duration, fs, w)
%WAVE_TRAIN  Time history of the PROVERBS impact train: waves with
%gamma-distributed periods (mean Tw, CoV cvT), each breaking as an impact with
%probability Pi; random impacts from proverbs_sample.m, shape proverbs_event.m.
if nargin < 3 || isempty(w), w = wave_params(); end
t = (0:1 / fs:duration - 1 / fs)'; F = zeros(size(t));
shape = 1 / w.cvT^2; tk = []; tc = rand * w.Tw;
while tc < duration
    if rand < w.Pi, tk(end + 1) = tc; end %#ok<AGROW>
    tc = tc + gamma_rand(shape) * w.Tw / shape;
end
[Ak, tr, td] = proverbs_sample(numel(tk), w);
for j = 1:numel(tk)
    [tv, fv] = proverbs_event(Ak(j), tr(j), td(j), w);
    i0 = floor(tk(j) * fs) + 1; i1 = min(ceil((tk(j) + tv(end)) * fs) + 1, numel(t));
    if i0 > numel(t), continue; end
    idx = i0:i1; tau = t(idx) - tk(j);
    F(idx) = F(idx) + interp1(tv, fv, tau, 'linear', 0);
end
end

function g = gamma_rand(a)
% Marsaglia-Tsang gamma(a, 1) sampler (a >= 1), no toolbox needed
d = a - 1 / 3; c = 1 / sqrt(9 * d);
while true
    x = randn; v = (1 + c * x)^3;
    if v > 0 && log(rand) < 0.5 * x^2 + d - d * v + d * log(v), g = d * v; return; end
end
end
