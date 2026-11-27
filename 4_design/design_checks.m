% DESIGN_CHECKS  Checks of the selected designs of Section 7 (after run_wave_design.m):
%   (1) PR selection with weights 40:60 and 60:40 (power : displacement) instead of 50:50;
%   (2) power and displacement with the integration extended from 100 Hz to 500 Hz;
%   (3) best common load: the same load R = c / (w_1 Cp) on every bimorph, c scanned.
% Reads design_results.mat and writes design_checks.txt.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'common'));
R = load(fullfile(here, 'design_results.mat'));
tp = fullfile(here, '..', '3_experiments_and_model', 'output', 'tuned_parameters.mat');
if exist(tp, 'file'), load(tp, 'ALPHA', 'ETA'); kr = ALPHA; eta = ETA; else, kr = 0.6536; eta = 0.03877; end
ZD = 0.003; w = wave_params();
global CHAIN_GRID_FAST
CHAIN_GRID_FAST = false;
fid = fopen(fullfile(here, 'design_checks.txt'), 'w');
out = @(varargin) fprintf(fid, varargin{:});
% (1) PR weights
P = R.front_P(:); U = R.front_U(:);
nrm = @(v) (v - min(v)) / (max(v) - min(v) + eps);
Pn = nrm(log(P)); Un = nrm(log(U));
for wp = [0.4 0.5 0.6]
    PR = 100 * (wp * Pn + (1 - wp) * (1 - Un)); [~, i] = max(PR);
    out('PR weights %2.0f:%2.0f -> P %.2f nW, u1 %.3f mm (%.0f %% of D1 power)\n', 100 * wp, 100 * (1 - wp), ...
        P(i), U(i), 100 * P(i) / max(P));
end
% designs: D*, D1, D2, D3
BN = R.BN; ik = find(BN(:, 1) == R.n_opt, 1);
X = [BN(ik, 1:7); R.front_X(R.sel, :)]; lab = {'D*', 'D1', 'D2', 'D3'};
c = (0.5:0.01:1.5)';
for j = 1:4
    x = X(j, :); x(1) = round(x(1));
    ch = chain_design(x, kr, eta, ZD);
    R0 = 1 / (2 * pi * ch.fn(1) * ch.Cp);
    h1 = harvest(ch, R0, w);
    h5 = harvest(ch, R0, w, 0.2, 500);
    % (2) integration to 500 Hz
    out('%s: f1 %.2f Hz, fn %.1f Hz | 100 Hz: P %.2f nW, u1 %.4f mm | 500 Hz: P %.2f nW (%+.2f %%), u1 %.4f mm (%+.2f %%)\n', ...
        lab{j}, ch.fn(1), ch.fn(end), h1.P * 1e9, h1.u1 * 1e3, h5.P * 1e9, 100 * (h5.P / h1.P - 1), ...
        h5.u1 * 1e3, 100 * (h5.u1 / h1.u1 - 1));
    % (3) best common load
    Pc = zeros(size(c));
    for q = 1:numel(c), hq = harvest(ch, c(q) * R0, w); Pc(q) = hq.P; end
    [Pm, iq] = max(Pc);
    out('%s: best common load %.2f x 1/(w1 Cp) = %.1f kOhm, P %.2f nW (%+.2f %% vs 1/(w1 Cp))\n', ...
        lab{j}, c(iq), c(iq) * R0 / 1e3, Pm * 1e9, 100 * (Pm / h1.P - 1));
end
% (4) test geometry with an MFC pair on every beam: limits (Table of limits) and the
%     static displacement of the impact face due to the mean force of the impact train
tp2 = fullfile(here, '..', '3_experiments_and_model', 'output', 'tuned_parameters.mat');
if exist(tp2, 'file'), load(tp2, 'KC'); else, KC = 6384.6; end
xt = [10, KC, 0.030, 0.027, 0.050, 0.003, 0.300];
[~, ~, d] = design_objectives(xt, kr, eta, ZD, w); c = d.lim;
out('test geometry: P %.1f nW, u1 %.3f mm, sigma_tot %.0f MPa, eps %.0f ue, delta_max %.1f mm, delta/L %.1f %%, sigma_st %.0f MPa, sag/L %.1f %%, L/t %.0f, w/L %.2f, fn/floc %.2f\n', ...
    d.P * 1e9, d.u1 * 1e3, c.sigma_tot / 1e6, c.eps_p * 1e6, c.delta_max * 1e3, 100 * c.delta_over_L, c.sigma_st / 1e6, ...
    100 * c.sag_over_L, c.L_over_t, c.w_over_L, d.fn / d.floc);
s0 = rng; rng(3, 'twister'); [~, Ft] = wave_train(3600, 2000, w); rng(s0);
ch = chain_design(xt, kr, eta, ZD); xs = ch.K \ [mean(Ft); zeros(ch.n - 1, 1)];
out('mean force of the impact train %.3f N: static displacement of the impact face %.3f mm = %.0f %% of the RMS displacement\n', ...
    mean(Ft), xs(1) * 1e3, 100 * xs(1) / d.u1);
fclose(fid);
type(fullfile(here, 'design_checks.txt'));
