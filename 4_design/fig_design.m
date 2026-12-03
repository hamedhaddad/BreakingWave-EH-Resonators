function fig_design(resFile, outDir)
%FIG_DESIGN  Figures of the design study (Section 7) from the results of
%run_wave_design.m (design_results.mat):
%   Fig. 17  (number_of_resonators.pdf) stage 1: attainable power P*(n) and total
%            mass against n, and the normalised power-mass front with the selected n_opt
%   Fig. 18  (design_pareto.pdf) stage 2: Pareto front at n_opt, power against displacement
%   Fig. 19  (pareto_limits.pdf) use of the limits along the front
%   Fig. 20  (pareto_variables.pdf) design variables of the front
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'common'));
if nargin < 1, resFile = 'design_results.mat'; end
if nargin < 2, outDir = 'figures'; end
S = fig_style(); R = load(resFile);
% LaTeX interpreter for all text, tick labels and legends (restored at the end)
props = {'defaultTextInterpreter', 'defaultAxesTickLabelInterpreter', 'defaultLegendInterpreter'};
for i = 1:3, set(groot, props{i}, 'latex'); end
S.C1 = [0 0 0]; S.C2 = [1 0 0]; S.C3 = [0 0 1]; S.C7 = [0 0.6 0]; S.C8 = [0 0.6 0];   % black, red, blue, green
GMAP = jet(64);                   % colour scale of the MFC strain (blue low, red high)
P = R.front_P(:); U = R.front_U(:); sel = R.sel(:)';
% ---------------- Fig. 17: stage 1, number of resonators
n = R.BN(:, 1); Ps = R.BN(:, 8); M = R.BN(:, 12); ik = find(n == round(R.n_opt), 1);
pn = (Ps - Ps(1)) / (Ps(end) - Ps(1)); mn = (M - M(1)) / (M(end) - M(1));
f = fig_new(S.DOUBLE, 2.9);
a = fig_axes(f, 0.6, 0.5, 2.05, 2.15); set(a, 'XScale', 'log'); xlim(a, [0.8 130]); ylim(a, [0 max(Ps) * 1.1]);
h1 = plot(a, n, Ps, 'o-', 'Color', S.C1, 'MarkerFaceColor', S.C1, 'MarkerSize', 3, 'LineWidth', 1.0);
plot(a, R.n_opt * [1 1], [0 max(Ps) * 1.1], ':', 'Color', S.C1, 'LineWidth', 0.8);
text(a, R.n_opt * 1.08, max(Ps) * 0.05, sprintf('$n_{\\mathrm{opt}} = %d$', round(R.n_opt)), 'FontSize', 7, 'Interpreter', 'latex');
set(a, 'XTick', [1 10 100]);
xlabel(a, 'Number of resonators $n$', 'FontSize', S.FS, 'Interpreter', 'latex');
ylabel(a, 'Attainable power $\bar P^*$ (nW)', 'FontSize', S.FS, 'Interpreter', 'latex');
a2 = fig_twin(a); ylim(a2, [0 max(M) * 1.1]);
h2 = plot(a2, n, M, 's--', 'Color', S.C2, 'MarkerSize', 3.5, 'LineWidth', 1.0);
ylabel(a2, 'Total mass $M_{\mathrm{tot}}$ (kg)', 'FontSize', S.FST, 'Interpreter', 'latex'); set(a2, 'FontSize', 7);
h2d = plot(a, NaN, NaN, 's--', 'Color', S.C2, 'MarkerSize', 3.5, 'LineWidth', 1.0);   % legend sample of the mass curve
lg = fig_legend(a, [h1 h2d], {'Power $\bar P^*(n)$', 'Mass $M_{\mathrm{tot}}(n)$'}, 'northwest', 6.5, [0.04 0.72]); fit_legend(lg, 1.12);
fig_top(a); fig_panel(a, 'a', -0.2);
b = fig_axes(f, 3.75, 0.5, 2.3, 2.15); xlim(b, [0 1]); ylim(b, [0 1.08]);
plot(b, mn, pn, 'o-', 'Color', S.C3, 'MarkerFaceColor', S.C3, 'MarkerSize', 3, 'LineWidth', 1.0);
plot(b, [0 mn(ik)], [1 pn(ik)], '--', 'Color', S.C1, 'LineWidth', 0.8);      % distance from the ideal point
text(b, 0.02, 1.03, 'Ideal point', 'FontSize', 7, 'Interpreter', 'latex');
for j = 1:numel(n)
    if any(n(j) == [1 5 10 round(R.n_opt) 100])
        if j == numel(n), ha = 'right'; dx = -0.02; else, ha = 'left'; dx = 0.02; end
        if j == 1, dy = 0.045; else, dy = -0.045; end   % n = 1 above its marker, clear of the tick labels
        text(b, mn(j) + dx, pn(j) + dy, sprintf('$n = %d$', n(j)), 'FontSize', 6.5, 'HorizontalAlignment', ha, 'Interpreter', 'latex');
    end
end
xlabel(b, 'Normalised mass $r_M(n)$', 'FontSize', S.FS, 'Interpreter', 'latex');
ylabel(b, 'Normalised power $r_P(n)$', 'FontSize', S.FS, 'Interpreter', 'latex');
fig_panel(b, 'b', -0.2);
fig_save(f, 'number_of_resonators', outDir);

% ---------------- Fig. 18: Pareto front at n_opt
f = fig_new(4.6, 3.3);
a = fig_axes(f, 0.65, 0.5, 3.15, 2.65); set(a, 'XScale', 'log', 'YScale', 'log');
fig_cscatter(a, U, P, R.front_Ep(:) / R.lim_eps, GMAP, 3);
plot(a, R.ref_u1, R.ref_P, 'o', 'Color', S.C1, 'MarkerFaceColor', S.C1, 'MarkerSize', 4);
text(a, R.ref_u1 * 0.85, R.ref_P, {'Test', 'structure'}, 'FontSize', 7.5, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Interpreter', 'latex');
for j = 1:3   % selected designs ringed and labelled next to their markers
    plot(a, U(sel(j)), P(sel(j)), 'o', 'Color', 'k', 'MarkerSize', 6, 'LineWidth', 0.8);
    text(a, U(sel(j)) * 1.12, P(sel(j)), sprintf('D%d', j), 'FontSize', 7.5, 'VerticalAlignment', 'middle', 'Interpreter', 'latex');
end
xl = [min([U; R.ref_u1]) * 0.5, max([U; R.ref_u1]) * 2]; xlim(a, xl);
ylim(a, [min([P; R.ref_P]) * 0.5, max([P; R.ref_P]) * 2]);   % all designs, D2 and the test structure visible
xlabel(a, 'RMS displacement $\delta_{x_1}$ (mm)', 'FontSize', S.FS, 'Interpreter', 'latex'); ylabel(a, 'Mean power $\bar P$ (nW)', 'FontSize', S.FS, 'Interpreter', 'latex');
fig_colorbar(f, a, GMAP, [0 1], '$\varepsilon_p / \varepsilon_p^{\mathrm{lim}}$');
fig_save(f, 'design_pareto', outDir);
% ---------------- Fig. 19: use of the limits along the front
f = fig_new(4.6, 3.1);
b = fig_axes(f, 0.6, 0.5, 3.8, 2.45); set(b, 'XScale', 'log'); ylim(b, [0 1.4]); xlim(b, [min(U) * 0.8, max(U) * 1.25]);
[~, o] = sort(U);
hb = [plot(b, U(o), R.front_Ep(o) / R.lim_eps, '-', 'Color', S.C1, 'LineWidth', 1.0), ...
      plot(b, U(o), R.front_S(o) / R.lim_sig, '--', 'Color', S.C2, 'LineWidth', 1.0), ...
      plot(b, U(o), R.front_dmax(o) / R.lim_dmax, ':', 'Color', S.C3, 'LineWidth', 1.2)];
set(b, 'XTick', [0.02 0.03 0.05 0.1 0.2 0.3 0.5]); xl = get(b, 'XLim'); hb(4) = plot(b, xl, [1 1], '--', 'Color', S.C8, 'LineWidth', 0.9); xlim(b, xl);
lg = fig_legend(b, hb, {'MFC strain $\varepsilon_p$', 'Root stress $\sigma_{\mathrm{tot}}$\quad', 'Peak deflection', 'Allowable limit'}, 'north', 7.5); lg.NumColumns = 2; fit_legend(lg, 1.08);   % two columns above the limit line
xlabel(b, 'RMS displacement $\delta_{x_1}$ (mm)', 'FontSize', S.FS, 'Interpreter', 'latex'); ylabel(b, 'Value / limit along the front', 'FontSize', S.FS, 'Interpreter', 'latex'); fig_save(f, 'pareto_limits', outDir);
% ---------------- Fig. 20: design variables of the front
f = fig_new(4.6, 3.1);
c = fig_axes(f, 0.6, 0.5, 3.8, 2.45); xlim(c, [0.7 6.3]); ylim(c, [-0.05 1.3]);
Xn = (R.front_X - R.lb(:)') ./ (R.ub(:)' - R.lb(:)'); Xn = Xn(:, 2:7);
for i = 1:size(Xn, 1), plot(c, 1:6, Xn(i, :), 'Color', S.GREY, 'LineWidth', 0.4); end
cs = {S.C1, S.C2, S.C3}; hc = zeros(1, 3);
lsd = {'-', '--', ':'};
for j = 1:3, hc(j) = plot(c, 1:6, Xn(sel(j), :), lsd{j}, 'Color', cs{j}, 'LineWidth', 1.2); end
set(c, 'XTick', 1:6, 'XTickLabel', {'$k$', '$a_{m1}$', '$a_{m2}$', '$a_{m3}$', '$b_{m3}$', '$L$'});
for j = 1:3   % compact legend above the curves
    x0 = 1.3 + (j - 1) * 1.6; plot(c, x0 + [0 0.55], [1.2 1.2], lsd{j}, 'Color', cs{j}, 'LineWidth', 1.2);
    text(c, x0 + 0.65, 1.2, sprintf('D%d', j), 'FontSize', 7.5, 'VerticalAlignment', 'middle', 'Interpreter', 'latex');
end
ylabel(c, 'Normalised value', 'FontSize', S.FS, 'Interpreter', 'latex'); 
fig_save(f, 'pareto_variables', outDir);
for i = 1:3, set(groot, props{i}, 'remove'); end
end
