% EXPORT_DESIGN_NUMBERS  Numbers of Section 7 of the paper from design_results.mat
% (run_wave_design.m). Writes paper_numbers.txt.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'common'));
R = load(fullfile(here, 'design_results.mat'));
tp = fullfile(here, '..', '3_experiments_and_model', 'output', 'tuned_parameters.mat');
if exist(tp, 'file'), load(tp, 'ALPHA', 'ETA'); kr = ALPHA; eta = ETA; else, kr = 0.6536; eta = 0.03877; end
w = wave_params(); fun = @(x) design_objectives(x, kr, eta, 0.003, w);
fid = fopen(fullfile(here, 'paper_numbers.txt'), 'w');
out = @(varargin) fprintf(fid, varargin{:});
BN = R.BN; n = BN(:, 1); Ps = BN(:, 8); M = BN(:, 12);
ik = find(n == R.n_opt, 1);
pn = (Ps - Ps(1)) / (Ps(end) - Ps(1)); mn = (M - M(1)) / (M(end) - M(1));
out('ref: P %.2f nW, u1 %.3f mm\n', R.ref_P, R.ref_u1);
out('Stage 1 per n: n, P*, u1, u1/ref %%, gain P*/P*(1), mass, k kN/m, a_m1 mm, a_m2 mm, a_m3 mm, b_m3 mm, L mm, sigma MPa, eps ue, rP, rM\n');
for j = 1:numel(n)
    out('%3d %8.1f %.3f %5.1f %5.2f %6.2f %6.2f %5.1f %5.1f %5.1f %5.2f %5.0f %5.0f %5.0f %.2f %.2f\n', n(j), Ps(j), BN(j, 9), ...
        100 * BN(j, 9) / R.ref_u1, Ps(j) / Ps(1), M(j), BN(j, 2) / 1e3, BN(j, 3:6) * 1e3, BN(j, 7) * 1e3, BN(j, 10), BN(j, 11), pn(j), mn(j));
end
out('n_opt %d: P* %.1f nW = %.0f %% of P*(nmax), mass %.2f kg = %.0f %% of mass, transducers %.0f %%, rP %.2f rM %.2f, gain %.2f, vs test %.2f, u1 %.3f\n', ...
    R.n_opt, Ps(ik), 100 * Ps(ik) / Ps(end), M(ik), 100 * M(ik) / M(end), 100 * R.n_opt / n(end), pn(ik), mn(ik), Ps(ik) / Ps(1), Ps(ik) / R.ref_P, BN(ik, 9));
out('remaining power %.0f %% needs %.1f times the mass\n', 100 - 100 * Ps(ik) / Ps(end), M(end) / M(ik));
% Stage 2
P = R.front_P(:); U = R.front_U(:);
out('front: %d designs, P %.2f-%.2f nW, u1 %.3f-%.3f mm, min ratio ref_u1/u1 %.1f\n', numel(P), min(P), max(P), min(U), max(U), R.ref_u1 / max(U));
out('front: strain active (>=0.99 limit) in %d designs; L at lower bound (+-1mm) in %d; a_m3 at lower bound in %d\n', ...
    sum(R.front_Ep >= 0.99 * R.lim_eps), sum(abs(R.front_X(:, 7) - R.lb(7)) < 1e-3), sum(abs(R.front_X(:, 5) - R.lb(5)) < 1e-3));
out('bounds lb: %s\nbounds ub: %s\n', mat2str(R.lb, 4), mat2str(R.ub, 4));
lab = {'D1', 'D2', 'D3'};
for j = 1:3
    x = R.front_X(R.sel(j), :); [~, ~, d] = fun(x);
    out('%s: n %d k %.2f kN/m a_m1 %.1f a_m2 %.1f a_m3 %.1f b_m3 %.2f L %.0f mm | f1 %.2f Hz fn %.1f Hz floc %.1f fn/floc %.2f R_L %.0f kOhm | P %.2f nW u1 %.3f mm dmax %.2f mm sig %.0f MPa eps %.0f ue mass %.2f kg | P/Pref %.2f uref/u1 %.1f\n', ...
        lab{j}, x(1), x(2) / 1e3, x(3:6) * 1e3, x(7) * 1e3, d.f1, d.fn, d.floc, d.fn / d.floc, d.R / 1e3, d.P * 1e9, d.u1 * 1e3, ...
        d.lim.delta_max * 1e3, d.lim.sigma_tot / 1e6, d.lim.eps_p * 1e6, d.mass, d.P * 1e9 / R.ref_P, R.ref_u1 / (d.u1 * 1e3));
end
out('D* vs D1: P %+.0f %%, u1 %+.0f %%\n', 100 * (Ps(ik) / P(R.sel(1)) - 1), 100 * (BN(ik, 9) / U(R.sel(1)) - 1));
out('D3/D1 power %.0f %%\n', 100 * P(R.sel(3)) / P(R.sel(1)));
CT = R.CT; out('CT: stage1 %.0f s, stage2 %.0f s (%d evals), total %.1f min\n', CT.stage1_wall_s, CT.stage2_wall_s, CT.stage2_evals, CT.total_wall_s / 60);
fclose(fid);
