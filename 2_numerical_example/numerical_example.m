function numerical_example()
%% Numerical example of Section 4: ten-resonator light-heavy chain
% Chain of n = 10 resonators with the dimensions of the test structure of
% Section 5 (steel beams 300 x 50 x 3 mm, aluminium block 75 x 50 x 30 mm on
% every beam, steel block 38 x 38 x 27 mm on every second beam, light
% resonator at the impact face, coupling springs 6.3 kN/m), beam stiffness
% factor alpha = 0.66, an MFC pair on every beam with the coupling identified
% in Section 6 (23.5 uN/V), the same load R_L = 1/(omega_1 C_p) on every
% bimorph and 0.3 % modal damping. Three loads with the same RMS force act on
% resonator 1:
%   (i)   the PROVERBS breaking-wave impact train (broadband, Section 3)
%   (ii)  a narrow-band force with a flat spectrum in the acoustic pass band
%   (iii) the same narrow-band force in the band gap
% Resonator 1 alone (n = 1) is also computed under the impact train.
% Mean power and RMS displacements from the spectral formulas (up to 500 Hz).
%
% Output (current folder): example_bands.pdf, example_forces.pdf,
% example_power.pdf, example_displacement.pdf and the results printed in the
% Command Window. Uses the functions in ../common.

here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'common'));
close all; S = fig_style();
props = {'defaultTextInterpreter', 'defaultAxesTickLabelInterpreter', 'defaultLegendInterpreter'};
for i = 1:3, set(groot, props{i}, 'latex'); end
w = wave_params(); FMAX = 500;

%% 1. Parameters
E = 200e9; rho_s = 7850; rho_a = 2700; L = 0.300; b = 0.050; h = 0.003;
mA = rho_a * 0.075 * 0.050 * 0.030; mB = rho_s * 0.038 * 0.038 * 0.027;
mb = 33 / 140 * rho_s * b * h * L;
m = mA + mb; M = mA + mB + mb;                 % light and heavy resonators
alpha = 0.66; K = alpha * 3 * E * (b * h^3 / 12) / L^3;
k = 6.3e3; theta = 23.5e-6; Cp = 127e-9; zeta = 0.003; n = 10;
Frms = 1.26;                                   % RMS force of the impact train over 0-100 Hz (N)
NB = [13 18; 23.5 26];                         % narrow bands: pass band and band gap (Hz)

%% 2. Band structure of the infinite chain
kap = K + 2 * k; q = linspace(0, pi, 300);
s = sqrt(kap^2 * (M - m)^2 + 8 * k^2 * m * M * (1 + cos(q)));
fa = sqrt((kap * (m + M) - s) / (2 * m * M)) / 2 / pi;      % acoustic branch
fo = sqrt((kap * (m + M) + s) / (2 * m * M)) / 2 / pi;      % optical branch
fprintf('m = %.3f kg, M = %.3f kg, K = %.0f N/m, k = %.0f N/m\n', m, M, K, k);
fprintf('stop band below %.2f Hz, acoustic band %.2f-%.2f Hz, band gap %.2f-%.2f Hz, optical band %.2f-%.2f Hz\n', ...
        fa(1), fa(1), fa(end), fa(end), fo(end), fo(end), fo(1));

%% 3. Chain and loads
ms = repmat(m, n, 1); ms(2:2:end) = M;         % light resonator at the impact face
ch = chain_build(ms, K, k, repmat(theta, n, 1), Cp, zeta);
R = 1 / (ch.wr(1) * Cp);
fprintf('natural frequencies %s Hz, R_L = %.0f kOhm\n', mat2str(ch.fn', 4), R / 1e3);
f = unique([logspace(log10(0.2), log10(FMAX), 20000)'; linspace(5, 50, 30000)']);
G = cell(1, 3); G{1} = wave_psd(f, w);
for c = 2:3, G{c} = Frms^2 / diff(NB(c - 1, :)) * (f >= NB(c - 1, 1) & f <= NB(c - 1, 2)); end
inb = @(lo, hi) f >= lo & f <= hi; e5 = trapz(f(inb(5, FMAX)), G{1}(inb(5, FMAX)));
share = (trapz(f(inb(fa(1), fa(end))), G{1}(inb(fa(1), fa(end)))) + trapz(f(inb(fo(end), fo(1))), G{1}(inb(fo(end), fo(1))))) / e5;
fprintf('RMS force over 0-100 Hz of the impact train %.2f N; pass bands hold %.0f %% of its spectrum above 5 Hz\n', ...
        sqrt(trapz(f(f <= 100), G{1}(f <= 100))), 100 * share);
[X, V] = ch.frf(f, R);
lab = {'impact train', sprintf('narrow band %g--%g Hz (pass band)', NB(1, :)), sprintf('narrow band %g--%g Hz (band gap)', NB(2, :))};
Pb = zeros(3, n); U = Pb;
for c = 1:3
    Pb(c, :) = trapz(f, abs(V).^2 .* G{c}, 1) / R * 1e9;
    U(c, :) = sqrt(trapz(f, abs(X).^2 .* G{c}, 1)) * 1e3;
    fprintf('%-34s P = %8.1f nW | bimorphs 1 and 10: %7.2f %8.3g nW | RMS x_1 %.3f mm, x_10 %.4f mm\n', ...
            strrep(lab{c}, '--', '-'), sum(Pb(c, :)), Pb(c, 1), Pb(c, n), U(c, 1), U(c, n));
end
fprintf('pass band / band gap: total power ratio %.0f; bimorph 1 / bimorph 10 in the band gap %.0f\n', ...
        sum(Pb(2, :)) / sum(Pb(3, :)), Pb(3, 1) / Pb(3, n));
% resonator 1 alone under the impact train
c1 = chain_build(m, K, k, theta, Cp, zeta); R1 = 1 / (c1.wr(1) * Cp);
[X1, V1] = c1.frf(f, R1);
P1 = trapz(f, abs(V1).^2 .* G{1}) / R1 * 1e9; U1 = sqrt(trapz(f, abs(X1).^2 .* G{1})) * 1e3;
fprintf('resonator 1 alone: f = %.2f Hz, P = %.1f nW, RMS x_1 = %.3f mm; chain/single: P %.1f, x_1 %.2f, P/x_1^2 %.1f\n', ...
        c1.fn, P1, U1, sum(Pb(1, :)) / P1, U(1, 1) / U1, (sum(Pb(1, :)) / U(1, 1)^2) / (P1 / U1^2));

%% 4. Figures (one file per panel)
col = {[0 0 0], [0 0.55 0], [0.85 0 0]}; ls = {'-', '-', '--'}; mk = {'o', 's', '^'};
GAP = [0.88 0.88 0.88]; dims = [3.2 2.6];
% (a) dispersion curves, band gap, narrow bands and natural frequencies
f1 = fig_new(dims(1), dims(2)); a = fig_axes(f1, 0.5, 0.42, 2.55, 2.05);
patch(a, [0 1 1 0], [fa(end) fa(end) fo(end) fo(end)], GAP, 'EdgeColor', 'none');
patch(a, [0 1 1 0], NB(1, [1 1 2 2]), [0.80 1.00 0.80], 'EdgeColor', 'none');
patch(a, [0 1 1 0], NB(2, [1 1 2 2]), [1.00 0.80 0.80], 'EdgeColor', 'none');
plot(a, q / pi, fa, 'b-', 'LineWidth', 1.2); plot(a, q / pi, fo, 'b-', 'LineWidth', 1.2);
plot(a, 1.05 * ones(n, 1), ch.fn, '<', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 3.5);
text(a, 0.04, 33, 'band gap', 'FontSize', 7.5);
xlim(a, [0 1.1]); ylim(a, [0 45]); set(a, 'XTick', 0:0.25:1, 'Layer', 'top');
xlabel(a, 'wavenumber $q/\pi$'); ylabel(a, 'frequency $f$ (Hz)');
exportgraphics(f1, fullfile(here, 'example_bands.pdf'), 'ContentType', 'vector'); close(f1);
% (b) force spectral densities
f2 = fig_new(dims(1), dims(2)); a = fig_axes(f2, 0.55, 0.42, 2.5, 2.05);
patch(a, [fa(end) fo(end) fo(end) fa(end)], [1e-4 1e-4 1 1], GAP, 'EdgeColor', 'none');
h = gobjects(1, 3);
for c = 1:3, h(c) = plot(a, f, max(G{c}, 1e-9), ls{c}, 'Color', col{c}, 'LineWidth', 1.0); end
set(a, 'YScale', 'log', 'Layer', 'top'); xlim(a, [0 45]); ylim(a, [1e-4 1]);
xlabel(a, 'frequency $f$ (Hz)'); ylabel(a, '$G_{FF}$ (N$^2$/Hz)');
legend(a, h, lab, 'Location', 'southwest', 'FontSize', 6.5);
exportgraphics(f2, fullfile(here, 'example_forces.pdf'), 'ContentType', 'vector'); close(f2);
% (c) power of each bimorph and (d) RMS displacement of each resonator
nm = {'example_power.pdf', 'example_displacement.pdf'};
yl = {'power of bimorph $i$ (nW)', 'RMS displacement $\delta_{x_i}$ (mm)'}; Y = {Pb, U};
for p = 1:2
    fp = fig_new(dims(1), dims(2)); a = fig_axes(fp, 0.55, 0.42, 2.5, 2.05);
    for c = 1:3
        plot(a, 1:n, Y{p}(c, :), [ls{c} mk{c}], 'Color', col{c}, 'MarkerFaceColor', col{c}, 'MarkerSize', 3, 'LineWidth', 0.9);
    end
    set(a, 'YScale', 'log', 'XTick', 1:n); xlim(a, [0.5 n + 0.5]);
    xlabel(a, 'resonator $i$'); ylabel(a, yl{p});
    exportgraphics(fp, fullfile(here, nm{p}), 'ContentType', 'vector'); close(fp);
end
for i = 1:3, set(groot, props{i}, 'remove'); end
end
