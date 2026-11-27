function three_resonator_example()
%% Three-resonator example (numerical example of the paper)
% Light-heavy-light chain (m-M-m) under the PROVERBS breaking-wave impact train.
%   Design A: pass bands above the impulsive range (100 x stiffer K and k,
%             theta x 10, so that theta^2/(K Cp) is the same as for design B)
%   Design B: pass bands within the impulsive range
%   Single resonator: resonator 1 of design B alone (n = 1)
%   Equal masses: three equal masses with the same total mass as design B
% Mean power and RMS displacement of the impact face from the spectral
% formulas (up to 500 Hz) and the modal estimate of the power.
%
% Output: results printed in the Command Window and, in the current folder,
%   force_spectrum.pdf          force spectrum, pass bands and natural frequencies
%   dispersion_curves.pdf       dispersion curves of the infinite chains
%   receptance_impact_face.pdf  receptance of the impact face
%   power_spectral_density.pdf  power spectral density
%   power_and_displacement.pdf  mean power and RMS displacement of the impact face
%   mode_shapes_design_B.pdf    mode shapes of design B
%
% Uses the functions in ../common (wave_params, wave_psd, chain_build, harvest).

here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'common'));
close all;
% LaTeX interpreter for all text, tick labels and legends (restored at the end)
props = {'defaultTextInterpreter', 'defaultAxesTickLabelInterpreter', 'defaultLegendInterpreter'};
for i = 1:3, set(groot, props{i}, 'latex'); end
w = wave_params();
FMAX = 500;                                    % upper frequency of the integrals (Hz)

%% 1. Parameters of the two designs
B = struct('m', 0.20, 'M', 0.40, 'K', 1.6e3, 'k', 4.0e3, 'theta', 30e-6, 'Cp', 127e-9, 'zeta', 0.003);
A = B; A.K = 100 * B.K; A.k = 100 * B.k; A.theta = 10 * B.theta;
D = {A, B}; names = {'A', 'B'};

%% 2. Responses, modal estimate and pass bands
res = cell(2, 3); band = cell(1, 2);
fG = logspace(log10(0.2), log10(FMAX), 20000)'; GG = wave_psd(fG, w);
be = @(lo, hi) trapz(fG(fG >= lo & fG <= hi), GG(fG >= lo & fG <= hi));   % spectral energy in a band
for j = 1:2
    p = D{j};
    for n = [3 1]
        ms = repmat(p.m, n, 1); ms(2:2:end) = p.M;           % m-M-m
        th = repmat(p.theta, n, 1);
        ch = chain_build(ms, p.K, p.k, th, p.Cp, p.zeta);    % chain with modal damping
        R0 = 1 / (ch.wr(1) * p.Cp);                          % single-mode load at f_1 (starting value)
        h0 = harvest(ch, R0, w, 0.2, FMAX);                  % power with this common load
        R  = opt_loads(ch, R0, w, FMAX);                     % optimal load of each bimorph
        h  = harvest(ch, R, w, 0.2, FMAX);                   % mean power and RMS displacements
        % modal estimate of the power, Eq. (modalpower)
        ze = zeros(n, 1);
        for r = 1:n
            ze(r) = sum(th.^2 .* ch.phi(:, r).^2 .* R ./ (1 + (ch.wr(r) * R * p.Cp).^2)) / (2 * ch.wr(r));
        end
        Pm = sum(ch.phi(1, :)'.^2 .* wave_psd(ch.fn, w) / 4 .* ze ./ (p.zeta + ze));
        h.R = R; h.ch = ch; h.Pm = Pm; res{j, n} = h;
        fprintf('design %s, n = %d: f = %s Hz, R = %s kOhm, P = %.1f nW (modal %.1f nW, common R = 1/(w1 Cp): %.1f nW), delta_1 = %.3f mm\n', ...
                names{j}, n, mat2str(ch.fn', 4), mat2str(R' / 1e3, 4), h.P * 1e9, Pm * 1e9, h0.P * 1e9, h.u1 * 1e3);
        if n == 3, fprintf('   power of each beam: %s nW\n', mat2str(h.Pbeam(:)' * 1e9, 4)); end
    end
    % pass bands of the infinite light-heavy chain (dispersion relation)
    kap = p.K + 2 * p.k; q = linspace(0, pi, 200);
    s  = sqrt(kap^2 * (p.M - p.m)^2 + 8 * p.k^2 * p.m * p.M * (1 + cos(q)));
    fm = sqrt((kap * (p.m + p.M) - s) / (2 * p.m * p.M)) / 2 / pi;     % acoustic branch
    fp = sqrt((kap * (p.m + p.M) + s) / (2 * p.m * p.M)) / 2 / pi;     % optical branch
    band{j} = struct('q', q, 'fm', fm, 'fp', fp);
    fprintf('design %s: pass bands %.1f-%.1f Hz and %.1f-%.1f Hz, holding %.1f %% of the force spectrum above 5 Hz\n', ...
            names{j}, fm(1), fm(end), fp(end), fp(1), 100 * (be(fm(1), fm(end)) + be(fp(end), fp(1))) / be(5, FMAX));
end
% equal masses with the same total mass, stiffnesses and transducers as design B
p = B; me = (2 * p.m + p.M) / 3;
ch = chain_build([me; me; me], p.K, p.k, repmat(p.theta, 3, 1), p.Cp, p.zeta);
R0 = 1 / (ch.wr(1) * p.Cp); h0 = harvest(ch, R0, w, 0.2, FMAX);
R = opt_loads(ch, R0, w, FMAX); h = harvest(ch, R, w, 0.2, FMAX);
fprintf('equal masses (%.3f kg each): R = %s kOhm, P = %.1f nW (common R = 1/(w1 Cp): %.1f nW), delta_1 = %.3f mm\n', ...
        me, mat2str(R' / 1e3, 4), h.P * 1e9, h0.P * 1e9, h.u1 * 1e3);

%% 3. Figures (one file per plot)
% blue = design A, red = design B, black = single resonator; the curves are
% also distinguished by line type, so that they can be read in black and white
CA = [0 0 1];                    % design A (blue)
CB = [1 0 0];                    % design B (red)
CS = [0 0 0];                    % single resonator (black)
LA = '-'; LB = '--'; LS = ':';   % line types
col = {CA, CB}; lst = {LA, LB};
SH = {[0.80 0.87 1.00], [1.00 0.85 0.85]};   % band shading (A light blue, B light red)
dims = [3.2, 2.6];               % figure size (inches)

% (a) force spectrum, pass bands and natural frequencies
fa = new_fig(dims); a = gca; hold(a, 'on');
yl = [1e-7 1]; hs = zeros(1, 2); hf = zeros(1, 2);
for j = 1:2
    bb = band{j};
    hs(j) = shade(a, bb.fm(1), bb.fm(end), yl, SH{j});
    shade(a, bb.fp(end), bb.fp(1), yl, SH{j});
end
fA = logspace(log10(0.2), log10(FMAX), 3000)';
hG = plot(a, fA, wave_psd(fA, w), 'k', 'LineWidth', 1.0);
for j = 1:2
    for fi = res{j, 3}.ch.fn', hf(j) = plot(a, [fi fi], yl, lst{j}, 'Color', col{j}, 'LineWidth', 1.0); end
end
set(a, 'XScale', 'log', 'YScale', 'log', 'Layer', 'top'); xlim(a, [0.2 FMAX]); ylim(a, yl); box(a, 'on');
legend(a, [hG, hs(1), hf(1), hs(2), hf(2)], {'$G_{FF}$', 'A: pass bands', 'A: natural freq.', ...
       'B: pass bands', 'B: natural freq.'}, 'Location', 'southwest', 'FontSize', 7, 'Interpreter', 'latex');
xlabel(a, 'frequency $f$ (Hz)', 'Interpreter', 'latex'); ylabel(a, '$G_{FF}$ (N$^2$/Hz)', 'Interpreter', 'latex');
latex_ticks(a); save_pdf(fa, 'force_spectrum.pdf', dims);

% (b) dispersion curves
fb = new_fig(dims); b = gca; hold(b, 'on');
hb = zeros(1, 2);
for j = 1:2
    bb = band{j};
    shade(b, 0, 1, [bb.fm(end) bb.fp(end)], SH{j});            % band gap
    hb(j) = plot(b, bb.q / pi, bb.fm, lst{j}, 'Color', col{j}, 'LineWidth', 1.2);
    plot(b, bb.q / pi, bb.fp, lst{j}, 'Color', col{j}, 'LineWidth', 1.2);
end
set(b, 'YScale', 'log', 'Layer', 'top'); xlim(b, [0 1]); ylim(b, [5 FMAX]); box(b, 'on');
lg = legend(b, hb, {'design A', 'design B'}, 'Interpreter', 'latex');
% place the legend in the empty gap between the bands of B and A (about 45-100 Hz)
ap = get(b, 'Position');
set(lg, 'Units', 'normalized', 'Position', [ap(1)+0.60*ap(3), ap(2)+0.50*ap(4), 0.36*ap(3), 0.14*ap(4)]);
xlabel(b, 'wavenumber $q/\pi$', 'Interpreter', 'latex'); ylabel(b, 'frequency $f$ (Hz)', 'Interpreter', 'latex');
latex_ticks(b); save_pdf(fb, 'dispersion_curves.pdf', dims);

% (c) receptance of the impact face
fc = new_fig(dims); c = gca; hold(c, 'on');
hc = [plot(c, res{1, 3}.f, abs(res{1, 3}.X(:, 1)), LA, 'Color', CA, 'LineWidth', 1.0), ...
      plot(c, res{2, 3}.f, abs(res{2, 3}.X(:, 1)), LB, 'Color', CB, 'LineWidth', 1.0), ...
      plot(c, res{2, 1}.f, abs(res{2, 1}.X(:, 1)), LS, 'Color', CS, 'LineWidth', 1.0)];
set(c, 'XScale', 'log', 'YScale', 'log'); xlim(c, [1 FMAX]); box(c, 'on');
legend(c, hc, {'A, $n=3$', 'B, $n=3$', 'B, $n=1$'}, 'Location', 'southwest', 'Interpreter', 'latex');
xlabel(c, 'frequency $f$ (Hz)', 'Interpreter', 'latex'); ylabel(c, '$|H_{x_1F}|$ (m/N)', 'Interpreter', 'latex');
latex_ticks(c); save_pdf(fc, 'receptance_impact_face.pdf', dims);

% (d) power spectral density
fd = new_fig(dims); d = gca; hold(d, 'on');
psdP = @(h) sum(abs(h.V).^2 ./ h.R(:)', 2) .* h.G * 1e9;                % nW/Hz
hd = [plot(d, res{1, 3}.f, psdP(res{1, 3}), LA, 'Color', CA, 'LineWidth', 1.0), ...
      plot(d, res{2, 3}.f, psdP(res{2, 3}), LB, 'Color', CB, 'LineWidth', 1.0), ...
      plot(d, res{2, 1}.f, psdP(res{2, 1}), LS, 'Color', CS, 'LineWidth', 1.0)];
set(d, 'XScale', 'log', 'YScale', 'log'); xlim(d, [1 FMAX]); ylim(d, [1e-9 1e5]); box(d, 'on');
legend(d, hd, {'A, $n=3$', 'B, $n=3$', 'B, $n=1$'}, 'Location', 'southwest', 'Interpreter', 'latex');
xlabel(d, 'frequency $f$ (Hz)', 'Interpreter', 'latex'); ylabel(d, 'power spectral density (nW/Hz)', 'Interpreter', 'latex');
latex_ticks(d); save_pdf(fd, 'power_spectral_density.pdf', dims);

% (e) mean power (filled bars) and RMS displacement of the impact face (open bars)
fe = new_fig(dims); e = gca; hold(e, 'on');
Pv = [res{2, 1}.P, res{1, 3}.P, res{2, 3}.P] * 1e9;                    % nW
Uv = [res{2, 1}.u1, res{1, 3}.u1, res{2, 3}.u1] * 1e3;                  % mm
cb = {CS, CA, CB};
set(e, 'Units', 'normalized', 'Position', [0.21 0.17 0.60 0.76]);              % room for the right-hand axis label
for i = 1:3, rect(e, i - 0.36, i, Pv(i), cb{i}, 'none'); end
xlim(e, [0.4 3.6]); ylim(e, [0 max(Pv) * 1.15]); box(e, 'off');
set(e, 'XTick', 1:3, 'XTickLabel', {'B, $n=1$', 'A, $n=3$', 'B, $n=3$'});
ylabel(e, 'mean power $\bar P$ (nW)', 'Interpreter', 'latex');
e2 = axes('Position', get(e, 'Position'), 'Color', 'none', 'YAxisLocation', 'right', 'XTick', [], 'Box', 'off');
hold(e2, 'on');
for i = 1:3, rect(e2, i, i + 0.36, Uv(i), [1 1 1], 'k'); end
xlim(e2, [0.4 3.6]); ylim(e2, [0 max(Uv) * 1.15]);
ylabel(e2, '$\delta_{x_1}$ (mm)', 'Interpreter', 'latex');
latex_ticks(e); latex_ticks(e2); save_pdf(fe, 'power_and_displacement.pdf', dims);

% (f) mode shapes of design B
ff = new_fig(dims); g = gca; hold(g, 'on');
ch = res{2, 3}.ch; cm = {[0 0 0], [1 0 0], [0 0 1]}; mk = {'-o', '--s', ':^'}; hg = zeros(1, 3); lab = cell(1, 3);
for r = 1:3
    ph = ch.phi(:, r) / max(abs(ch.phi(:, r))); ph = ph * sign(ph(1));
    hg(r) = plot(g, 1:3, ph, mk{r}, 'Color', cm{r}, 'MarkerFaceColor', cm{r}, 'MarkerSize', 5, 'LineWidth', 1.0);
    lab{r} = sprintf('mode %d, $f_%d = %.1f$ Hz', r, r, ch.fn(r));
end
plot(g, [0.9 3.1], [0 0], 'k:');
xlim(g, [0.9 3.1]); ylim(g, [-2.2 1.25]); box(g, 'on');
set(g, 'XTick', 1:3, 'XTickLabel', {'1 ($m$)', '2 ($M$)', '3 ($m$)'});
legend(g, hg, lab, 'Location', 'south', 'Interpreter', 'latex');
xlabel(g, 'resonator', 'Interpreter', 'latex'); ylabel(g, 'mode shape $\phi_{ir}$ (normalised)', 'Interpreter', 'latex');
latex_ticks(g); save_pdf(ff, 'mode_shapes_design_B.pdf', dims);
for i = 1:3, set(groot, props{i}, 'remove'); end
end

%% Local functions
function f = new_fig(dims)
f = figure('Color', 'w', 'Units', 'inches', 'Position', [1, 1, dims]);
end

function rect(ax, x1, x2, y, c, ec)
% bar drawn as a rectangle from x1 to x2 and from 0 to y
patch(ax, [x1 x2 x2 x1], [0 0 y y], c, 'EdgeColor', ec);
end

function R = opt_loads(ch, R0, w, FMAX)
% load resistance of each bimorph that maximises the total mean power (search in log R,
% starting from the single-mode value R0 = 1/(omega_1 Cp) on every bimorph)
np_ = max(1, numel(ch.patches));
negP = @(x) -harvest(ch, R0 * exp(x(:)'), w, 0.2, FMAX).P;
if np_ == 1
    x = fminbnd(negP, log(0.05), log(20));
else
    x = fminsearch(negP, zeros(1, np_), optimset('TolX', 1e-3, 'TolFun', 1e-15, 'MaxFunEvals', 600));
end
R = R0 * exp(x(:));
end

function h = shade(ax, x1, x2, yl, c)
% opaque rectangle from x1 to x2 over the y range yl (exports correctly to PDF)
h = patch(ax, [x1 x2 x2 x1], [yl(1) yl(1) yl(2) yl(2)], c, 'EdgeColor', 'none');
end

function latex_ticks(ax)
set(ax, 'TickLabelInterpreter', 'latex');
end

function save_pdf(fig, filename, dims)
set(fig, 'PaperUnits', 'inches', 'PaperSize', dims, 'PaperPosition', [0, 0, dims]);
print(fig, filename, '-dpdf');
end
