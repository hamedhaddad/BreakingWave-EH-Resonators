function h = harvest(sys, R, w, fmin, fmax)
%HARVEST  Mean power (W, summed over all bimorphs; R scalar = same load on every
%bimorph, or one load per bimorph), RMS
%voltage (V), RMS displacement of DOF 1 (u1, m) and of every DOF (un, m) of a model under the
%breaking-wave force on DOF 1:
%   P = sum_p int |H_VpF|^2 G_FF df / R,   u1 = sqrt(int |H_x1F|^2 G_FF df).
%   sys: struct with fields fn (Hz), zeta and frf = @(f, R) -> [X, V]
%   (chain_build / chain_design / chain_prototype, or fe_system).
if nargin < 3 || isempty(w), w = wave_params(); end
if nargin < 4, fmin = 0.2; end
if nargin < 5, fmax = 100; end
f = chain_grid(sys.fn, sys.zeta, fmin, fmax);
G = wave_psd(f, w);
[X, V] = sys.frf(f, R);
V2 = sum(abs(V).^2, 2);
Rv = R(:)' .* ones(1, size(V, 2));                  % load of each bimorph
h.Vrms = sqrt(trapz(f, V2 .* G));
h.Pbeam = trapz(f, abs(V).^2 .* G, 1) ./ Rv;         % power of each bimorph
h.P = sum(h.Pbeam);
h.u1 = sqrt(trapz(f, abs(X(:, 1)).^2 .* G));
h.un = sqrt(trapz(f, abs(X).^2 .* G, 1));            % RMS displacement of every DOF
h.f = f; h.G = G; h.V = V; h.X = X;
end
