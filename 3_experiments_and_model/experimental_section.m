function experimental_section()
%% Experimental section: test structure, measured data and tuned analytical model
% Reads the original measured data in the folder 'data' (next to this file)
% and produces, in the folder 'output':
%   natural_frequencies.xlsx       Table 2 (hammer and shaker tests), Table 3 (harvesting tests),
%                                  Table 4 (natural frequencies of the tests and the model),
%                                  the coupling for every load, the tuned parameters and the MAC matrix
%   accelerance.pdf                Fig. 12 accelerance at masses 1, 4 and 6 (test and model)
%   voltage_frf.pdf                Fig. 13 voltage FRFs at 1, 4 and 10 kOhm (test and model)
%   band_structure.pdf             Fig. 9  band structure of the tuned unit cell
%   mode_shapes.pdf                Fig. 10 global mode shapes: hammer tests and tuned model
%   mac.pdf                        Fig. 11 MAC between the measured and analytical mode shapes
%   random_power.pdf               Fig. 14 power spectral density under the random force (test and model)
%   tuned_parameters.mat           alpha, k, eta and theta (read by 4_design and 5_peak_factor)
% and prints the identified parameters and results in the Command Window.
%
% Measured data (shaker tests, MFC pair on beam 1, eight load resistances):
%   H<tag>.mat  [f, |A1|, phase A1, |A4|, phase A4, |A6|, phase A6, |V|, phase V]
%               accelerance (g/N) at masses 1, 4, 6 and voltage (V/N); phases in degrees
%   C<tag>.mat  coherences
%   X<tag>.mat  time records [t, F, acc1, acc4, acc6, V]
%   tags: 10, 500, 1k, 2k, 3k, 4k, 5k, 10k (load resistance in Ohm)
% Roving-hammer impact tests of the structure without the transducer:
%   hammer/<run>/H1xy_sv*.txt  FRFs (g/N) of four accelerometers (export of the
%               analyser, real and imaginary parts); Cxy_sv*.txt coherences.
%               The folder name of each of the 20 runs gives the masses of the
%               four accelerometers (channels 1-4 in increasing order of the
%               mass) and, in square brackets, the mass struck by the hammer,
%               e.g. 'BW_100_Lines_3200_Mass_1 3 5 7 [3]'.
% Natural frequencies, damping ratios and mode shapes of the structure without
% the transducer are identified from these runs by modal curve fitting
% (hammer_modal below).
%
% Analytical model (one DOF per resonator): k_eq = alpha 3EI/L^3,
% m_eq = tip blocks + 33/140 m_plate, coupling springs k, modal damping.
% alpha and k are tuned on the natural frequencies of the shaker tests with
% the MFC pair on beam 1; the piezoelectric efficiency eta is identified from
% the measured coupling theta. The tuned model without the transducer is
% compared with the hammer-test frequencies.

here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'common'));
dataDir = fullfile(here, 'data'); outDir = fullfile(here, 'output');
if ~exist(outDir, 'dir'), mkdir(outDir); end
close all;
set(groot, 'defaultTextInterpreter', 'latex', 'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');
S = style();

%% 1. Measured data and model-free identification
T = load_tests(dataDir); nT = numel(T);
FN = mean(reshape([T.fn], 10, [])', 1);                 % natural frequencies, mean over the loads
ZETA = mean(reshape([T.zeta], 10, [])', 1);             % damping ratios, mean over the loads
[THETA, THETA_SD, per] = identify_theta(T);
% modal parameters of the structure without the transducer (hammer tests):
% mean and standard deviation over the runs in which each mode is observed
HM = hammer_modal(fullfile(dataDir, 'hammer'), FN);
HAMMER = HM.fmean; HAMMER_SD = HM.fsd; ZH = HM.zmean; ZH_SD = HM.zsd; PHIH = HM.phi;
fprintf('hammer tests (%d runs):\n', numel(HM.hammer));
fprintf('  mode %2d: f = %6.2f +- %.3f Hz, zeta = %.2f +- %.2f %% (%d runs)\n', ...
        [1:10; HAMMER; HAMMER_SD; 100 * ZH; 100 * ZH_SD; HM.nobs]);
fprintf('theta = %.2f +- %.2f uN/V (loads >= 1 kOhm)\n', THETA * 1e6, THETA_SD * 1e6);

%% 2. Tuned analytical model
% alpha and k tuned together on the ten natural frequencies of the shaker
% tests with the MFC pair on beam 1 (mean over the eight loads)
res = @(p) prototype(p(1), p(2) * 1e3).fn' ./ FN - 1;
p = fminsearch(@(p) sum(res(p).^2), [0.66 6.3], optimset('TolX', 1e-10, 'TolFun', 1e-14, 'MaxFunEvals', 4000));
ALPHA = p(1); KC = p(2) * 1e3;
KNOM = 6300;                                             % nominal spring rate (N/m), alpha = 1
f1n = prototype(1, KNOM).fn';                            % nominal, MFC pair on beam 1
f1 = prototype(ALPHA, KC).fn';                           % tuned, MFC pair on beam 1
an0 = prototype(ALPHA, KC, 1, 10, 0.003, false);         % tuned parameters, transducer removed
f0 = an0.fn';
MAC = mac(PHIH, an0.phi);                                % measured (rows) and analytical (columns) mode shapes
ch1 = prototype(ALPHA, KC, 1); ETA = THETA / ch1.theta(1);   % piezoelectric efficiency
rmsf = @(e) sqrt(mean(e.^2));
fprintf('tuned: alpha = %.4f, k = %.3f kN/m, RMS error %.2f %% (nominal %.2f %%), eta = %.4f\n', ...
        ALPHA, KC / 1e3, rmsf(100 * (f1 ./ FN - 1)), rmsf(100 * (f1n ./ FN - 1)), ETA);
fprintf('hammer test - MFC test %s %%; tuned model without MFC vs hammer test, RMS error %.2f %%\n', ...
        sprintf('%.1f ', 100 * (HAMMER ./ FN - 1)), rmsf(100 * (f0 ./ HAMMER - 1)));
fprintf('MAC (diagonal) %s; largest off-diagonal %.2f\n', sprintf('%.3f ', diag(MAC)), max(MAC(~eye(10))));

%% 3. Tables of the paper (Excel): Table 2 (hammer and shaker tests), Table 4 (model frequencies)
e = @(fm, ft) round(100 * (fm ./ ft - 1), 1);
Mode = (1:10)';
xls = fullfile(outDir, 'natural_frequencies.xlsx');
if exist(xls, 'file'), delete(xls); end
Tab2 = table(Mode, round(HAMMER', 2), round(HAMMER_SD', 3), round(100 * ZH', 2), round(100 * ZH_SD', 2), HM.nobs', ...
             round(FN', 2), round(100 * ZETA', 2), ...
    'VariableNames', {'Mode', 'Hammer_f_mean_Hz', 'Hammer_f_std_Hz', 'Hammer_zeta_mean_pct', 'Hammer_zeta_std_pct', ...
                      'Hammer_runs', 'Shaker_f_Hz', 'Shaker_zeta_pct'});
writetable(Tab2, xls, 'Sheet', 'Table 2 tests');
Tab = table(Mode, round(FN', 2), round(f1n', 2), e(f1n, FN)', round(f1', 2), e(f1, FN)', ...
            round(HAMMER', 2), round(f0', 2), e(f0, HAMMER)', ...
    'VariableNames', {'Mode', 'Shaker_test_Hz', 'Nominal_with_MFC_Hz', 'Nominal_err_pct', 'Tuned_with_MFC_Hz', 'Tuned_err_pct', ...
                      'Hammer_test_Hz', 'Tuned_without_MFC_Hz', 'Tuned_without_MFC_err_pct'});
writetable(Tab, xls, 'Sheet', 'Table 4 model');
writetable(table({'RMS error (%)'}, rmsf(100 * (f1n ./ FN - 1)), rmsf(100 * (f1 ./ FN - 1)), rmsf(100 * (f0 ./ HAMMER - 1)), ...
                 'VariableNames', {'Quantity', 'Nominal_with_MFC', 'Tuned_with_MFC', 'Tuned_without_MFC'}), ...
           xls, 'Sheet', 'Table 4 model', 'Range', 'A14');
writetable(array2table(round(MAC, 3), 'VariableNames', compose('model_%d', 1:10), 'RowNames', compose('test_%d', 1:10)), ...
           xls, 'Sheet', 'MAC', 'WriteRowNames', true);
writetable(table(ALPHA, KC / 1e3, ETA, THETA * 1e6, THETA_SD * 1e6, ...
                 'VariableNames', {'alpha', 'k_kN_per_m', 'eta', 'theta_uN_per_V', 'theta_sd_uN_per_V'}), ...
           xls, 'Sheet', 'Tuned parameters');
writetable(table([T.R]' / 1e3, round(per(:, 1) * 1e6, 2), round(per(:, 2) * 1e6, 2), ...
                 'VariableNames', {'R_L_kOhm', 'theta_uN_per_V', 'theta_sd_uN_per_V'}), xls, 'Sheet', 'Coupling');
disp(Tab2); disp(Tab);
save(fullfile(outDir, 'tuned_parameters.mat'), 'ALPHA', 'KC', 'ETA', 'THETA');   % used by 4_design and 5_peak_factor

%% 4. Model responses and power for every load
fg = (1:0.01:100)';
M = struct('Xa', {}, 'Va', {}, 'fv', {}, 'Sexp', {}, 'San', {}, 'Pexp', {}, 'Pan', {}, 'Pband', {});
for i = 1:nT
    an = prototype(ALPHA, KC, ETA, 10, T(i).zeta);
    [Xa, Va] = frf(an, fg, T(i).R);
    fs = 1 / (T(i).t(2) - T(i).t(1));
    [fw, SF] = welch_psd(T(i).F, fs, 1024); [fv, SV] = welch_psd(T(i).v - mean(T(i).v), fs, 1024);
    Sg = interp1(fw, SF, fg);
    bv = @(lo, hi) fv >= lo & fv <= hi; bg = @(lo, hi) fg >= lo & fg <= hi;
    M(i).Xa = Xa; M(i).Va = Va; M(i).fv = fv; M(i).Sexp = SV / T(i).R; M(i).San = abs(Va).^2 .* Sg / T(i).R;
    M(i).Pexp = trapz(fv(bv(5, 40)), M(i).Sexp(bv(5, 40))) * 1e9;
    M(i).Pan = trapz(fg(bg(5, 40)), M(i).San(bg(5, 40))) * 1e9;
    M(i).Pband = [trapz(fv(bv(5, 40)), SV(bv(5, 40))), trapz(fv(bv(40, 100)), SV(bv(40, 100)))] / T(i).R * 1e9;
    fprintf('R = %6.0f Ohm: power 5-40 Hz test %.2f nW, model %.2f nW; 40-100 Hz test %.2f nW\n', ...
            T(i).R, M(i).Pexp, M(i).Pan, M(i).Pband(2));
end
tag = {T.tag}; Rv = [T.R]; i10 = find(strcmp(tag, '10k'));

% Table 3: harvesting tests (Excel)
Vr = zeros(nT, 1); P0 = Vr;
for i = 1:nT, v = T(i).v - mean(T(i).v); Vr(i) = sqrt(mean(v.^2)); P0(i) = mean(v.^2) / T(i).R; end
Tab3 = table(Rv' / 1e3, round(Vr * 1e3, 2), round([M.Pexp]', 3), round(P0 * 1e9, 2), ...
    'VariableNames', {'R_L_kOhm', 'V_rms_mV', 'P_5_40_nW', 'P_0_100_nW'});
writetable(Tab3, xls, 'Sheet', 'Table 3 harvesting');
disp(Tab3);

% band structure of the tuned unit cell (light-heavy cell, no transducer)
c2 = prototype(ALPHA, KC, 1, 2, 0.003, false);
m = diag(c2.M); Kg = diag(c2.K) - KC; q = linspace(0, pi, 151); fb = zeros(2, numel(q));
for j = 1:numel(q)
    Kq = [2 * KC + Kg(1), -KC * (1 + exp(-1i * q(j))); -KC * (1 + exp(1i * q(j))), 2 * KC + Kg(2)];
    fb(:, j) = sort(sqrt(real(eig(diag(m) \ Kq)))) / 2 / pi;
end
stopb = min(fb(1, :)); gap = [max(fb(1, :)), min(fb(2, :))];
HI = mean(reshape([T.hi], 4, 3, []), 3); FHI = HI(:, 1)';          % measured local beam modes
fprintf('stop band below %.2f Hz, band gap %.1f-%.1f Hz, top of the optical band %.1f Hz\n', ...
        stopb, gap(1), gap(2), max(fb(2, :)));

%% 5. Fig. 12: accelerance at masses 1, 4 and 6 (R_L = 10 kOhm); left: 1-100 Hz, right: global modes (5-40 Hz)
t = T(i10); acc = -(2 * pi * fg).^2 .* M(i10).Xa(:, [1 4 6]) / 9.81;
f = new_fig(S.W, 5.7); labm = {'Mass 1 (driving point)', 'Mass 4', 'Mass 6'};
XR = {[1 100], [5 40]}; XL = [0.6, 3.55]; WD = [2.65, 2.6];
for j = 1:3
    for c = 1:2
        ax = new_axes(f, XL(c), 0.5 + (3 - j) * 1.75, WD(c), 1.5); set(ax, 'YScale', 'log'); xlim(ax, XR{c}); ylim(ax, [1e-4 1e2]);
        shade(ax, gap, [0.85 0.90 1.00]);
        h = [plot(ax, t.f, abs(t.A(:, j)), 'Color', S.EXP, 'LineWidth', 0.6), plot(ax, fg, abs(acc(:, j)), 'Color', S.MOD, 'LineWidth', 0.9, 'LineStyle', '--')];
        text(ax, 0.98, 0.95, labm{j}, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 7.5, 'Interpreter', 'latex', 'BackgroundColor', 'w', 'Margin', 1);
        set(ax, 'YTick', 10.^(-4:2));
        if c == 1, ylabel(ax, 'Accelerance $|A/F|$ (g/N)', 'Interpreter', 'latex'); else, set(ax, 'YTickLabel', {}); end
        if j == 1 && c == 1
            lg = legend(ax, h, {'Experiment', 'Analytical model'}, 'Location', 'south', 'FontSize', 7, 'Interpreter', 'latex'); fit_legend(lg, 1.12);
        end
        if j < 3, set(ax, 'XTickLabel', {}); else, xlabel(ax, 'Frequency $f$ (Hz)', 'Interpreter', 'latex'); end
        panel(ax, char('a' + (c - 1) * 3 + j - 1), -0.1);
    end
end
save_pdf(f, fullfile(outDir, 'accelerance.pdf'));

%% 6. Fig. 13: voltage FRFs at 1, 4 and 10 kOhm; top: 5-100 Hz, bottom: global modes (5-40 Hz)
f = new_fig(S.W, 4.75); tags3 = {'1k', '4k', '10k'}; tl = {'1', '4', '10'};
for j = 1:3
    k3 = find(strcmp(tag, tags3{j})); t = T(k3);
    for r = 1:2
        ax = new_axes(f, 0.6 + (j - 1) * 1.95, 0.5 + (2 - r) * 2.15, 1.7, 1.75); set(ax, 'YScale', 'log'); ylim(ax, [1e-6 1]);
        if r == 1, xlim(ax, [5 100]); else, xlim(ax, [5 40]); end
        h = [plot(ax, t.f, abs(t.V), 'Color', S.EXP, 'LineWidth', 0.6), plot(ax, fg, abs(M(k3).Va), 'Color', S.MOD, 'LineWidth', 0.9, 'LineStyle', '--')];
        if r == 1, title(ax, ['$R_L = ' tl{j} '$\,k$\Omega$'], 'FontWeight', 'normal', 'Interpreter', 'latex'); end
        if r == 2, xlabel(ax, 'Frequency $f$ (Hz)', 'Interpreter', 'latex'); end
        set(ax, 'YTick', 10.^(-6:0));
        if j == 1
            ylabel(ax, 'Voltage $|V/F|$ (V/N)', 'Interpreter', 'latex');
            if r == 1, lg = legend(ax, h, {'Experiment', 'Analytical model'}, 'Location', 'southeast', 'FontSize', 6.5, 'Interpreter', 'latex'); fit_legend(lg, 1.12); end
        else
            set(ax, 'YTickLabel', {});
        end
        panel(ax, char('a' + (r - 1) * 3 + j - 1), -0.14);
    end
end
save_pdf(f, fullfile(outDir, 'voltage_frf.pdf'));

%% 7. Fig. 9: band structure of the tuned unit cell with the measured natural frequencies
f = new_fig(3.9, 2.9);
a = new_axes(f, 0.55, 0.5, 3.0, 2.25); xlim(a, [0 1.08]); ylim(a, [0 50]);
patch(a, [0 1 1 0], [gap(1) gap(1) gap(2) gap(2)], [0.80 0.87 1.00], 'EdgeColor', 'none');
patch(a, [0 1 1 0], [0 0 stopb stopb], [1.00 0.88 0.88], 'EdgeColor', 'none');
ha = plot(a, q / pi, fb(1, :), 'Color', S.BAND, 'LineWidth', 1.1); plot(a, q / pi, fb(2, :), 'Color', S.BAND, 'LineWidth', 1.1);
hm = plot(a, 1.04 * ones(1, 10), FN, '<', 'Color', S.EXP, 'MarkerFaceColor', S.EXP, 'MarkerSize', 4);
text(a, 0.03, mean(gap), 'Band gap', 'FontSize', 7.5, 'Interpreter', 'latex'); text(a, 0.03, stopb / 2, 'Stop band', 'FontSize', 7.5, 'Interpreter', 'latex');
lg = legend(a, [ha hm], {'Analytical unit cell', 'Measured (with MFC)'}, 'Location', 'north', 'FontSize', 7, 'Interpreter', 'latex'); fit_legend(lg, 1.12);
set(a, 'XTick', 0:0.25:1);
xlabel(a, 'Wavenumber $q/\pi$', 'Interpreter', 'latex'); ylabel(a, 'Frequency $f$ (Hz)', 'Interpreter', 'latex');
save_pdf(f, fullfile(outDir, 'band_structure.pdf'));

%% 8. Fig. 10: global mode shapes (hammer tests and tuned model without the transducer)
f = new_fig(S.W, 3.75); ii = 1:10;
for r = 1:10
    col = mod(r - 1, 5); row = 1 - floor((r - 1) / 5);
    ax = new_axes(f, 0.55 + col * 1.15, 0.45 + row * 1.6, 1.0, 1.0);
    ph = an0.phi(:, r) / max(abs(an0.phi(:, r))); if abs(ph(1)) > 1e-6, ph = ph * sign(ph(1)); end
    pe = PHIH(:, r) * sign(PHIH(:, r)' * ph);                % same sign as the model
    plot(ax, [0.5 10.5], [0 0], 'k:', 'LineWidth', 0.5);
    hm = plot(ax, ii, ph, '-', 'Color', S.BAND, 'LineWidth', 0.9);
    he = plot(ax, ii, pe, 'o', 'Color', S.EXP, 'MarkerFaceColor', 'none', 'MarkerSize', 3.5, 'LineWidth', 0.7);
    xlim(ax, [0.5 10.5]); ylim(ax, [-1.15 1.15]); set(ax, 'XTick', [1 5 10], 'YTick', -1:0.5:1);
    title(ax, sprintf('Mode %d', r), 'FontSize', 7.5, 'FontWeight', 'normal', 'Interpreter', 'latex');
    if row == 0, xlabel(ax, 'Resonator $i$', 'Interpreter', 'latex'); else, set(ax, 'XTickLabel', {}); end
    if col == 0, ylabel(ax, 'Normalised $x_i$', 'Interpreter', 'latex'); else, set(ax, 'YTickLabel', {}); end
    if r == 1
        lg = legend(ax, [he hm], {'Hammer tests', 'Analytical model'}, 'Orientation', 'horizontal', 'FontSize', 7.5, ...
                    'Interpreter', 'latex');
        set(lg, 'Units', 'inches', 'Position', [1.75 3.52 2.8 0.18]);
    end
end
save_pdf(f, fullfile(outDir, 'mode_shapes.pdf'));

%% 8b. Fig. 11: MAC between the mode shapes of the hammer tests and of the tuned model
f = new_fig(3.4, 3.1);
a = new_axes(f, 0.6, 0.5, 2.3, 2.3); xlim(a, [0.5 10.5]); ylim(a, [0.5 10.5]);
cmap = [linspace(1, 0, 64)', linspace(1, 0, 64)', ones(64, 1)];     % white to blue
for i = 1:10
    for j = 1:10
        c = cmap(1 + round(63 * MAC(i, j)), :);
        patch(a, j + [-0.5 0.5 0.5 -0.5], i + [-0.5 -0.5 0.5 0.5], c, 'EdgeColor', [0 0 0], 'LineWidth', 0.3);
        if MAC(i, j) >= 0.1
            if MAC(i, j) > 0.6, tc = [1 1 1]; else, tc = [0 0 0]; end
            text(a, j, i, sprintf('%.2f', MAC(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 5.5, ...
                 'Color', tc, 'Interpreter', 'latex');
        end
    end
end
set(a, 'XTick', 1:10, 'YTick', 1:10, 'YDir', 'reverse');
xlabel(a, 'Mode of the analytical model', 'Interpreter', 'latex'); ylabel(a, 'Mode of the hammer tests', 'Interpreter', 'latex');
save_pdf(f, fullfile(outDir, 'mac.pdf'));

%% 9. Fig. 14: power spectral density of the harvested power (R_L = 10 kOhm); (a) 1-100 Hz, (b) global modes (5-40 Hz)
% (the mean power in the 5-40 Hz band for every load is printed in Section 4)
f = new_fig(S.W, 2.9);
ytop = 10^ceil(log10(max([M(i10).Sexp(M(i10).fv <= 100); M(i10).San]) * 1e9 * 2));   % no clipped peaks
XR = {[1 100], [5 40]};
for c = 1:2
    a = new_axes(f, 0.6 + (c - 1) * 3.0, 0.5, 2.6, 2.1); set(a, 'YScale', 'log'); xlim(a, XR{c}); ylim(a, [1e-6 ytop]);
    if c == 1, shade(a, [5 40], [0.88 0.93 1.00]); end
    h = [plot(a, M(i10).fv, M(i10).Sexp * 1e9, 'Color', S.EXP, 'LineWidth', 0.8), plot(a, fg, M(i10).San * 1e9, 'Color', S.MOD, 'LineWidth', 0.9, 'LineStyle', '--')];
    set(a, 'YTick', 10.^(-6:log10(ytop)));
    if c == 1
        lg = legend(a, h, {'Experiment', 'Analytical model'}, 'Location', 'southeast', 'FontSize', 7, 'Interpreter', 'latex'); fit_legend(lg, 1.12);
        ylabel(a, 'Power spectral density (nW/Hz)', 'Interpreter', 'latex');
    else
        set(a, 'YTickLabel', {});
    end
    xlabel(a, 'Frequency $f$ (Hz)', 'Interpreter', 'latex'); panel(a, char('a' + c - 1), -0.1);
end
save_pdf(f, fullfile(outDir, 'random_power.pdf'));

%% 10. Further numbers quoted in Sections 5 and 6 (printed and written to output/section_numbers.txt)
hiR = Rv >= 1e3; ZT = reshape([T.zeta], 10, [])';                    % damping ratios (loads x modes)
Fr = zeros(nT, 1); Phi = zeros(nT, 1); P1e = Fr; P1a = Fr;
for i = 1:nT
    Fr(i) = std(T(i).F);                                                % RMS of the measured force record
    Phi(i) = M(i).Pband(2) / sum(M(i).Pband);                           % share of the power above 40 Hz
    b1 = M(i).fv >= 1 & M(i).fv <= 100; P1e(i) = trapz(M(i).fv(b1), M(i).Sexp(b1)) * 1e9;
    P1a(i) = trapz(fg, M(i).San) * 1e9;                                 % model, 1-100 Hz
end
% electrical damping of the loads: zeta_e,r = theta^2 phi_1r^2 R / (2 w_r (1 + (w_r R Cp)^2))
ze = 0;
for i = 1:nT
    an = prototype(ALPHA, KC, ETA, 10, T(i).zeta); wr = an.wr;
    ze = max([ze; an.theta(1)^2 * an.phi(1, :)'.^2 * T(i).R ./ (2 * wr .* (1 + (wr * T(i).R * an.Cp).^2))]);
end
% magnitude errors (dB) of the model against the measurement
dB = @(a, b) abs(20 * log10(abs(a) ./ abs(b)));
t = T(i10); Aan = interp1(fg, acc(:, 1), t.f); lo = t.f >= 1 & t.f <= 40; up = t.f > 40 & t.f <= 100;
eAlo = median(dB(Aan(lo), t.A(lo, 1))); eAhi = median(dB(Aan(up), t.A(up, 1)));
eVlo = []; eVhi = []; vpk = [];
for i = find(hiR)
    t = T(i); Van = interp1(fg, M(i).Va, t.f);
    lo = t.f >= 5 & t.f <= 40; mid = t.f > 40 & t.f <= 90;
    eVlo = [eVlo; dB(Van(lo), t.V(lo))]; eVhi = [eVhi; dB(Van(mid), t.V(mid))]; %#ok<AGROW>
    an = prototype(ALPHA, KC, ETA, 10, t.zeta); r = zeros(1, 10);
    for q = 1:10
        bm = abs(t.f - FN(q)) <= 0.3; ba = abs(fg - an.fn(q)) <= 0.3;
        r(q) = 20 * log10(max(abs(M(i).Va(ba))) / max(abs(t.V(bm))));
    end
    vpk = [vpk; r]; %#ok<AGROW>
end
ac = vpk(:, 1:5); op = vpk(:, 6:10);
ch1 = prototype(ALPHA, KC, ETA, 10, 0.003, true); kq = diag(ch1.K) - 2 * KC; kq([1 end]) = kq([1 end]) + KC;
txt = {sprintf('theta: %.2f +- %.2f uN/V, coefficient of variation %.1f %%', THETA * 1e6, THETA_SD * 1e6, 100 * THETA_SD / THETA), ...
       sprintf('damping ratios with the MFC (mean over loads): %.2f-%.2f %%; all loads: %.4f-%.4f; largest variation between loads (max-min)/mean %.0f %%, std/mean %.0f %%', ...
               100 * min(ZETA), 100 * max(ZETA), min(ZT(:)), max(ZT(:)), 100 * max((max(ZT) - min(ZT)) ./ mean(ZT)), 100 * max(std(ZT, 1) ./ mean(ZT))), ...
       sprintf('largest electrical damping ratio zeta_e,r: %.1e', ze), ...
       sprintf('RMS of the measured shaker force: %.2f N (median of the loads), %.2f-%.2f N', median(Fr), min(Fr), max(Fr)), ...
       sprintf('share of the measured power above 40 Hz: mean %.0f %% (all loads), %.0f %% (loads >= 1 kOhm)', 100 * mean(Phi), 100 * mean(Phi(hiR))), ...
       sprintf('measured local beam modes: %s Hz; highest global mode / lowest local mode %.2f', sprintf('%.1f ', FHI), FN(10) / min(FHI)), ...
       sprintf('tuned model: m = %.3f kg, M = %.3f kg, K_1 = %.3f kN/m (MFC), K = %.3f kN/m (bare)', ch1.M(1, 1), ch1.M(2, 2), kq(1) / 1e3, kq(3) / 1e3), ...
       sprintf('power 5-40 Hz, model/test (loads >= 1 kOhm): %.2f-%.2f', min([M(hiR).Pan] ./ [M(hiR).Pexp]), max([M(hiR).Pan] ./ [M(hiR).Pexp])), ...
       sprintf('power 1-100 Hz at 10 kOhm: test %.1f nW, model %.2f nW; test/model (loads >= 1 kOhm) %.1f-%.1f', ...
               P1e(i10), P1a(i10), min(P1e(hiR) ./ P1a(hiR)), max(P1e(hiR) ./ P1a(hiR))), ...
       sprintf('median magnitude error, accelerance at the driving point (10 kOhm): %.1f dB (1-40 Hz), %.1f dB (40-100 Hz)', eAlo, eAhi), ...
       sprintf('median magnitude error, voltage (loads >= 1 kOhm): %.1f dB (5-40 Hz), %.1f dB (40-90 Hz)', median(eVlo), median(eVhi)), ...
       sprintf('peak voltage model/test, acoustic modes 1-5 (loads >= 1 kOhm): %.1f to %.1f dB (median %.1f dB, power factor %.1f); optical modes 6-10 within %.1f dB', ...
               min(ac(:)), max(ac(:)), median(ac(:)), 10^(median(ac(:)) / 10), max(abs(op(:))))};
fprintf('%s\n', txt{:});
fid = fopen(fullfile(outDir, 'section_numbers.txt'), 'w'); fprintf(fid, '%s\n', txt{:}); fclose(fid);

set(groot, 'defaultTextInterpreter', 'remove', 'defaultAxesTickLabelInterpreter', 'remove', ...
           'defaultLegendInterpreter', 'remove');
end

%% ======================= Local functions ===============================

function S = style()
% colours, figure width (inches) and default fonts
S.MOD = [1 0 0];                 % analytical model (red, dashed lines)
S.EXP = [0 0 0];                 % measured data (black, solid lines)
S.BAND = [0 0 1];                % band structure and mode shapes (blue)
S.W = 6.3;                       % full text width (inches)
set(groot, 'DefaultAxesFontName', 'Times New Roman', 'DefaultTextFontName', 'Times New Roman', ...
           'DefaultAxesFontSize', 8, 'DefaultTextFontSize', 8, 'DefaultAxesTickDir', 'in', ...
           'DefaultAxesLineWidth', 0.5, 'DefaultLineLineWidth', 0.9, 'DefaultFigureColor', 'w');
end

function f = new_fig(w, h)
f = figure('Units', 'inches', 'Position', [1 1 w h], 'Color', 'w');
end

function ax = new_axes(f, x, y, w, h)
% axes at (x, y) with size w x h, all in inches
p = get(f, 'Position');
ax = axes('Parent', f, 'Units', 'normalized', 'Position', [x / p(3), y / p(4), w / p(3), h / p(4)]);
hold(ax, 'on'); box(ax, 'on'); set(ax, 'Layer', 'top', 'TickLabelInterpreter', 'latex');
end

function shade(ax, xr, col)
% shaded band from xr(1) to xr(2) behind the curves
yl = get(ax, 'YLim');
h = patch(ax, [xr(1) xr(2) xr(2) xr(1)], [yl(1) yl(1) yl(2) yl(2)], col, 'EdgeColor', 'none');
uistack(h, 'bottom'); set(ax, 'YLim', yl);
end

function panel(ax, letter, dx)
text(ax, dx, 1.03, ['(' letter ')'], 'Units', 'normalized', 'FontSize', 9, ...
     'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left', 'Interpreter', 'latex');
end

function save_pdf(f, file)
exportgraphics(f, file, 'ContentType', 'vector');
end

function HM = hammer_modal(hDir, fref)
% modal identification of the roving-hammer impact tests (structure without
% the transducer). Each folder in hDir holds one run: the FRFs (g/N) of four
% accelerometers for one position of the hammer. The folder name gives the
% masses of the four accelerometers (channels 1-4 are in increasing order of
% the mass number) and, in square brackets, the mass struck by the hammer.
% For every run, the ten global modes are located as the peaks of the sum of
% the normalised FRF magnitudes between 5 and 40 Hz that are closest to fref
% (natural frequencies of the shaker tests, matched in increasing order).
% Each mode is identified by a single-mode fit with a natural frequency and a
% damping ratio common to the four FRFs of the run and a modal constant and a
% residual term for each FRF (global_fit). The mode shapes are obtained from
% the modal constants of all runs (hammer_shapes). A mode is counted in the
% mean and standard deviation of a run only when it is observed in that run,
% i.e. when |phi_i phi_j| >= 0.1 (shapes normalised to a maximum of 1) for at
% least one accelerometer i and the struck mass j.
L = dir(hDir); L = L([L.isdir] & ~strncmp({L.name}, '.', 1));
nR = numel(L); m = numel(fref);
HM.name = {L.name}'; HM.hammer = zeros(nR, 1); HM.acc = zeros(nR, 4);
HM.fn = nan(nR, m); HM.zeta = HM.fn; HM.A = nan(nR, m, 4);
for k = 1:nR
    tok = regexp(L(k).name, 'Mass_(.*)\[(\d+)\]', 'tokens', 'once');
    HM.acc(k, :) = sort(sscanf(strrep(strrep(tok{1}, '(', ' '), ')', ' '), '%d'))';   % channels 1-4 in increasing order of the mass
    HM.hammer(k) = str2double(tok{2});
    F = dir(fullfile(hDir, L(k).name, 'H1xy*.txt'));
    [f, H] = read_frf(fullfile(hDir, L(k).name, F(1).name));
    sel = locate_modes(f, H, fref);
    for r = 1:m
        [HM.fn(k, r), HM.zeta(k, r), HM.A(k, r, :)] = global_fit(f, H, f(sel(r)));
    end
end
HM.phi = hammer_shapes(HM, 10);
HM.obs = false(nR, m);
for k = 1:nR
    for r = 1:m
        HM.obs(k, r) = max(abs(HM.phi(HM.acc(k, :), r) * HM.phi(HM.hammer(k), r))) >= 0.1;
    end
end
HM.nobs = sum(HM.obs, 1);
HM.fmean = zeros(1, m); HM.fsd = HM.fmean; HM.zmean = HM.fmean; HM.zsd = HM.fmean;
for r = 1:m
    x = HM.fn(HM.obs(:, r), r); z = HM.zeta(HM.obs(:, r), r);
    HM.fmean(r) = mean(x); HM.fsd(r) = std(x); HM.zmean(r) = mean(z); HM.zsd(r) = std(z);
end
end

function [f, H] = read_frf(file)
% FRFs exported by the analyser (real and imaginary parts of four channels)
fid = fopen(file, 'r'); s = fgetl(fid);
while ischar(s) && ~strncmp(s, 'Scaling', 7), s = fgetl(fid); end     % header lines
d = fscanf(fid, '%f', [9 Inf])'; fclose(fid);
f = d(:, 1); H = d(:, 2:2:8) + 1i * d(:, 3:2:9);
end

function sel = locate_modes(f, H, fref)
% indices of the peaks (local maxima over +-0.5 Hz of the sum of the
% normalised FRF magnitudes, 5-40 Hz) that are closest to fref, in increasing
% order (dynamic programming)
band = f >= 5 & f <= 40;
An = abs(H) ./ max(abs(H(band, :)), [], 1);
y = sum(An, 2);
w = round(0.5 / (f(2) - f(1)));
idx = find(band);
pk = idx(arrayfun(@(i) y(i) == max(y(max(i - w, 1):min(i + w, numel(y)))), idx));
fc = f(pk); n = numel(fc); m = numel(fref);
C = inf(n + 1, m + 1); C(:, 1) = 0; take = false(n + 1, m + 1);
for i = 1:n
    for j = 1:m
        c1 = C(i, j + 1); c2 = C(i, j) + abs(log(fc(i) / fref(j)));
        if c2 < c1, C(i + 1, j + 1) = c2; take(i + 1, j + 1) = true; else, C(i + 1, j + 1) = c1; end
    end
end
sel = zeros(1, m); i = n; j = m;
while j > 0
    if take(i + 1, j + 1), sel(j) = pk(i); j = j - 1; end
    i = i - 1;
end
end

function [fr, zr, A] = global_fit(f, H, fp)
% single-mode fit of all FRFs of a run within +-0.25 Hz of the peak fp:
%   H_c = A_c w^2 / (wr^2 - w^2 + 2i zeta wr w) + B_c,   c = 1..4,
% with wr and zeta common to the four FRFs; each FRF is weighted by the
% inverse of its largest magnitude in the band
r = abs(f - fp) <= 0.25;
w = 2 * pi * f(r); Hw = H(r, :); g = 1 ./ max(abs(Hw), [], 1);
cost = @(p) gfit_resid(p, w, Hw, g, fp);
best = Inf;
for fgr = linspace(fp - 0.1, fp + 0.1, 41)
    for lz = linspace(log(2e-4), log(0.05), 40)
        e = cost([fgr, lz]);
        if e < best, best = e; p = [fgr, lz]; end
    end
end
p = fminsearch(cost, p, optimset('TolX', 1e-10, 'TolFun', 1e-16, 'MaxFunEvals', 4000, 'MaxIter', 4000, 'Display', 'off'));
[~, c] = gfit_resid(p, w, Hw, g, fp);
fr = min(max(p(1), fp - 0.1), fp + 0.1); zr = min(max(exp(p(2)), 2e-4), 0.05); A = c(1, :);
end

function [e, c] = gfit_resid(p, w, Hw, g, fp)
fr = min(max(p(1), fp - 0.1), fp + 0.1); z = min(max(exp(p(2)), 2e-4), 0.05);
wr = 2 * pi * fr;
B = [w.^2 ./ (wr^2 - w.^2 + 2i * z * wr * w), ones(size(w))];
c = B \ Hw;
e = sum(sum(abs((B * c - Hw) .* g).^2));
end

function phi = hammer_shapes(HM, n)
% mode shapes from the modal constants of all runs. For a lightly damped
% structure, the modal constant of the FRF between the accelerometer at mass i
% and the hammer at mass j is A_ij = phi_i phi_j (reciprocity, A_ij = A_ji).
% The constants are made real by removing their common phase, and phi is the
% least-squares fit of phi_i phi_j to all measured A_ij (alternating least
% squares). The shapes are normalised to a maximum of 1.
m = size(HM.A, 2); phi = zeros(n, m);
for r = 1:m
    Ar = reshape(HM.A(:, r, :), [], 4);
    [~, j] = max(abs(Ar(:))); Ar = real(Ar * exp(-1i * angle(Ar(j))));
    s = zeros(n); cnt = zeros(n);
    for k = 1:size(Ar, 1)
        for c = 1:4
            i1 = HM.acc(k, c); i2 = HM.hammer(k);
            s(i1, i2) = s(i1, i2) + Ar(k, c); cnt(i1, i2) = cnt(i1, i2) + 1;
            if i1 ~= i2, s(i2, i1) = s(i2, i1) + Ar(k, c); cnt(i2, i1) = cnt(i2, i1) + 1; end
        end
    end
    obs = cnt > 0; a = zeros(n); a(obs) = s(obs) ./ cnt(obs);
    [~, i0] = max(abs(diag(a)));
    v = a(:, i0) / sqrt(abs(a(i0, i0)));
    d = sqrt(abs(diag(a))); v(~obs(:, i0)) = d(~obs(:, i0));   % start
    for it = 1:500
        for i = 1:n
            jj = obs(i, :);
            v(i) = sum(a(i, jj) .* v(jj)') / sum(v(jj).^2);
        end
    end
    v = v / max(abs(v)); if v(1) < 0, v = -v; end
    phi(:, r) = v;
end
end

function M = mac(p1, p2)
% modal assurance criterion between the columns of p1 and p2
M = abs(p1' * p2).^2 ./ (sum(p1.^2, 1)' * sum(p2.^2, 1));
end

function T = load_tests(dataDir)
% eight shaker tests and single-mode fits of the ten global modes (and of
% four local beam modes near 90 Hz) from the accelerance of mass 1
tags = {'10', '500', '1k', '2k', '3k', '4k', '5k', '10k'};
Rs = [10 500 1e3 2e3 3e3 4e3 5e3 1e4];
guess = [8.719 10.25 13.719 17.5 21.094 27.156 32.281 34.25 35.969 36.969];
hiPeaks = [88.22 93.78 95.94 99.2];
for i = 1:numel(tags)
    H = loadvar(dataDir, ['H' tags{i}]); C = loadvar(dataDir, ['C' tags{i}]); X = loadvar(dataDir, ['X' tags{i}]);
    H = H(all(~isnan(H), 2), :); X = X(all(~isnan(X), 2), :);
    f = H(:, 1);
    cp = @(c) H(:, c) .* exp(1i * deg2rad(H(:, c + 1)));
    A = [cp(2), cp(4), cp(6)]; V = cp(8);
    fn = zeros(1, 10); zt = fn;
    for r = 1:10, [fn(r), zt(r)] = sdof_fit(f, A(:, 1), guess(r)); end
    hi = zeros(4, 3);
    for r = 1:4, [hi(r, 1), hi(r, 2), hi(r, 3)] = sdof_fit(f, A(:, 1), hiPeaks(r), 0.25); end
    T(i) = struct('tag', tags{i}, 'R', Rs(i), 'f', f, 'A', A, 'V', V, 'coh', C(1:numel(f), 2:end), ...
                  'fn', fn, 'zeta', zt, 'hi', hi, 't', X(:, 1), 'F', X(:, 2), 'v', X(:, 6)); %#ok<AGROW>
end
end

function v = loadvar(d, name)
s = load(fullfile(d, [name '.mat'])); v = s.(name);
end

function [fr, zr, Ar] = sdof_fit(f, H, f0, half)
% complex single-mode fit near f0:  H = A w^2 / (wr^2 - w^2 + 2i z wr w) + B
if nargin < 4, half = 0.22; end
r = f > f0 - half & f < f0 + half;
ff = f(r); hh = H(r); w = 2 * pi * ff(:); hh = hh(:);
[~, j] = max(abs(hh)); fp = ff(j);
cost = @(p) fit_resid(p, w, hh, fp);
best = Inf;
for fgr = linspace(fp - 0.1, fp + 0.1, 41)
    for lz = linspace(log(1e-4), log(0.05), 40)
        e = cost([fgr, lz]);
        if e < best, best = e; p = [fgr, lz]; end
    end
end
p = fminsearch(cost, p, optimset('TolX', 1e-9, 'TolFun', 1e-14, 'MaxFunEvals', 2000, 'MaxIter', 2000, 'Display', 'off'));
[~, c] = fit_resid(p, w, hh, fp);
fr = min(max(p(1), fp - 0.1), fp + 0.1); zr = exp(p(2)); Ar = abs(c(1));
end

function [e, c] = fit_resid(p, w, hh, fp)
fr = min(max(p(1), fp - 0.1), fp + 0.1); z = min(max(exp(p(2)), 1e-4), 0.05);
wr = 2 * pi * fr;
B = [w.^2 ./ (wr^2 - w.^2 + 2i * z * wr * w), ones(size(w))];
c = B \ hh;
e = sum(abs(B * c - hh).^2);
end

function [theta, sd, per] = identify_theta(T)
% model-free electromechanical coupling from the measured voltage and the
% velocity of mass 1 in the mode-1 half-power band:
%   theta = |V/F| |1/R + i w Cp| / |x1'/F|   (mean over loads >= 1 kOhm)
Cp = 127e-9;
per = zeros(numel(T), 2);
for i = 1:numel(T)
    t = T(i); w = 2 * pi * t.f;
    band = abs(t.f - t.fn(1)) <= t.fn(1) * t.zeta(1) & t.coh(:, 4) > 0.8;
    if sum(band) < 2, band = abs(t.f - t.fn(1)) <= 0.04; end
    vel = abs(t.A(band, 1)) * 9.81 ./ w(band);
    th = abs(t.V(band)) .* abs(1 / t.R + 1i * w(band) * Cp) ./ vel;
    per(i, :) = [mean(th), std(th, 1)];
end
use = [T.R] >= 1e3;
theta = mean(per(use, 1)); sd = std(per(use, 1), 1);
end

function [f, S] = welch_psd(x, fs, nseg)
% one-sided Welch PSD (Hann window, 50 % overlap)
x = x(:) - mean(x); nseg = min(nseg, numel(x));
win = 0.5 - 0.5 * cos(2 * pi * (0:nseg - 1)' / nseg);
step = nseg / 2; K = floor((numel(x) - nseg) / step) + 1;
S = zeros(nseg, 1);
for k = 1:K
    seg = x((k - 1) * step + (1:nseg)) .* win;
    S = S + abs(fft(seg)).^2;
end
S = S / (K * fs * sum(win.^2));
nf = floor(nseg / 2) + 1;
S = S(1:nf); S(2:end - mod(nseg + 1, 2)) = 2 * S(2:end - mod(nseg + 1, 2));
f = (0:nf - 1)' * fs / nseg;
end

function ch = prototype(alpha, k, eta, n, zeta, patch)
% analytical model of the test structure: 300 x 50 x 3 mm steel beams,
% aluminium block 75 x 50 x 30 mm on every beam, steel block 38 x 38 x 27 mm
% below it on every second beam; MFC pair on beam 1 (patch = true)
if nargin < 3 || isempty(eta), eta = 1; end
if nargin < 4 || isempty(n), n = 10; end
if nargin < 5 || isempty(zeta), zeta = 0.003; end
if nargin < 6 || isempty(patch), patch = true; end
mA = 2700 * 0.075 * 0.050 * 0.030; mB = 7850 * 0.038 * 0.038 * 0.027;
m = zeros(n, 1); kq = zeros(n, 1); th = zeros(n, 1);
for i = 1:n
    blocks = mA + (mod(i, 2) == 0) * mB;
    r = resonator(0.300, 0.050, 0.003, blocks, alpha, patch && i == 1, eta);
    m(i) = r.m; kq(i) = r.k; th(i) = r.theta;
end
pz = mfc();
ch = chain(m, kq, k, th, pz.Cp, zeta);
end

function r = resonator(L, b, h, mblocks, alpha, patch, eta)
% simplified equivalent resonator of one beam + tip blocks (first bending mode):
%   K_eq  = alpha / int_0^L (L - z)^2 / EI(z) dz   (= alpha 3 EI / L^3, uniform beam)
%   m_eq  = tip blocks + 33/140 m_beam
%   theta = eta 2 e31 b_p h_pc psi'(L_p),   psi(z) = (3 L z^2 - z^3) / (2 L^3)
pz = mfc(); E = 200e9; rho = 7850;
EIs = E * b * h^3 / 12;
if patch
    Lp = min(pz.Lp, L);
    EIc = EIs + 2 * pz.Ep * pz.bp * (((h / 2 + pz.hp)^3 - (h / 2)^3) / 3);
    flex = (L^3 - (L - Lp)^3) / 3 / EIc + (L - Lp)^3 / 3 / EIs;
else
    flex = L^3 / 3 / EIs;
end
r.k = alpha / flex;
r.m = 33 / 140 * rho * b * h * L + mblocks;
r.theta = 0;
if patch
    e31 = pz.d31 * pz.Ep; hpc = (h + pz.hp) / 2;
    r.theta = abs(eta * 2 * e31 * pz.bp * hpc * 3 * Lp * (2 * L - Lp) / (2 * L^3));
end
end

function pz = mfc()
% MFC M8528-P2 (Smart Material Corp.): two patches on the two faces of the
% root of beam 1, connected in parallel
pz = struct('Lp', 0.085, 'bp', 0.028, 'hp', 0.3e-3, 'Ep', 15.857e9, 'd31', -170e-12, 'Cp', 127e-9);
end

function ch = chain(m, keq, k, theta, Cp, zeta)
% n-DOF chain: masses m_i, grounding springs K_i, coupling springs k, modal
% damping zeta, bimorph coupling theta_i (zero where there is no bimorph)
m = m(:); n = numel(m); keq = keq(:);
K = diag(keq + 2 * k); K(1, 1) = K(1, 1) - k; K(n, n) = K(n, n) - k;
for i = 1:n - 1, K(i, i + 1) = -k; K(i + 1, i) = -k; end
M = diag(m);
[phi, W2] = eig(K, M); [w2, o] = sort(real(diag(W2))); phi = phi(:, o);
phi = phi ./ sqrt(diag(phi' * M * phi))';
zeta = zeta(:); if numel(zeta) < n, zeta = [zeta; repmat(zeta(end), n - numel(zeta), 1)]; end
ch = struct('M', M, 'K', K, 'n', n, 'theta', theta(:), 'Cp', Cp, 'wr', sqrt(abs(w2)), ...
            'phi', phi, 'zeta', zeta(1:n));
ch.fn = ch.wr / 2 / pi;
end

function [X, V] = frf(ch, f, R)
% receptance X/F (nf x n) and voltage V/F (nf x 1) of the chain for a unit
% harmonic force on DOF 1, with modal damping and the bimorph on beam 1:
%   (K - w^2 M + i w C) x - theta V e1 = e1 F,   (1/R + i w Cp) V + i w theta x1 = 0
C = ch.M * ch.phi * diag(2 * ch.zeta .* ch.wr) * ch.phi' * ch.M;
th = ch.theta; e1 = zeros(ch.n, 1); e1(1) = 1;
X = zeros(numel(f), ch.n); V = zeros(numel(f), 1);
for j = 1:numel(f)
    w = 2 * pi * f(j); Y = 1 / R + 1i * w * ch.Cp;
    Z = ch.K - w^2 * ch.M + 1i * w * C + (1i * w / Y) * (th * th');
    x = Z \ e1;
    X(j, :) = x.'; V(j) = -1i * w * (th' * x) / Y;
end
end
