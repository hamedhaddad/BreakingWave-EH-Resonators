function proverbs_breaking_wave_loads()
%% Breaking Wave Force & Moment Histories (Oumeraci & Kortenhaus, 1994)
% Generates vector PDFs for LaTeX:
%   gwk_measured_loads.pdf
%   church_roof_comparison.pdf
%   froude_scaled_load.pdf
%   proverbs_impact_windows.pdf   (four 30 s windows of the impact train)
%   proverbs_force_spectrum.pdf   (force spectral density)
%
% Probabilistic impact train model based on PROVERBS (Kortenhaus et al., Vol. IIa, Chapter 5.1)

clearvars; clc; close all;
% LaTeX interpreter for all text (restored at the end)
set(groot, 'defaultTextInterpreter', 'latex', 'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');
rng(42, 'twister'); % reproducible random stream; 'twister' also resets MATLAB after legacy rand('seed') calls

%% 1. Digitized Experimental Data (GWK Test No. 040590-05: H = 0.85 m, T = 4.38 s, d_w = 2.97 m)
t_exp = [-0.20, -0.15, -0.10, -0.05, -0.02,  0.00,  0.02,  0.03, ...
          0.05,  0.10,  0.13,  0.16,  0.20,  0.30,  0.40,  0.50, ...
          0.60,  0.70,  0.80,  0.90,  1.00,  1.10,  1.20,  1.30, ...
          1.40,  1.50];

% Horizontal Force F_h(t) [kN] (Fig. 5a)
Fh_exp = [ 0.0,   4.0,  10.0,  20.0,  55.0, 118.0,  55.0,  68.0, ...
          42.0,  40.0,  45.0,  38.0,  33.0,  27.0,  24.0,  24.0, ...
          25.0,  27.0,  29.0,  27.0,  21.0,  14.0,   6.0,   0.0, ...
          -3.0,  -3.0];

% Uplift Force F_v(t) [kN] (Fig. 5b)
Fv_exp = [ 0.0,   5.0,  12.0,  25.0,  38.0,  52.0,  47.0,  46.0, ...
          33.0,  18.0,  26.0,  19.0,  21.0,  17.0,  16.0,  17.0, ...
          19.0,  22.0,  24.0,  25.0,  20.0,  13.0,   6.0,   0.0, ...
          -2.0,  -2.0];

% Total Overturning Moment M(t) [kNm] (Fig. 5c)
M_exp  = [ 0.0,   9.0,  22.0,  45.0,  95.0, 166.0,  98.0, 108.0, ...
          74.0,  55.0,  67.0,  56.0,  52.0,  43.0,  39.0,  40.0, ...
          42.0,  46.0,  49.0,  48.0,  37.0,  24.0,  10.0,   0.0, ...
          -5.0,  -5.0];

% High-resolution time vector for smooth plotting
t_smooth  = linspace(-0.20, 1.50, 2000);
Fh_smooth = interp1(t_exp, Fh_exp, t_smooth, 'pchip');
Fv_smooth = interp1(t_exp, Fv_exp, t_smooth, 'pchip');
M_smooth  = interp1(t_exp, M_exp,  t_smooth, 'pchip');

%% 2. Idealized Church-Roof Load Model (Prototype Scale - Fig. 15)
F_dyn_max = 120.0;              % Peak dynamic force [kN]
F_0       = 30.0;               % Quasi-static plateau force [kN]
t_A       = 0.04;               % Rise time [s]
t_D       = 0.11;               % Full triangular pulse duration [s]
t_E       = t_D - t_A;          % Full triangular decay time = 0.07 s

% Exact intersection of decay slope with the 30 kN plateau (0.0525 s post-peak)
t_intersect = t_E * (1 - F_0 / F_dyn_max);
tv_church   = [-t_A, 0, t_intersect, 0.97, 1.36]; % [-0.04, 0, 0.0525, 0.97, 1.36] s
Fv_church   = [0, F_dyn_max, F_0, F_0, 0];        % [0, 120, 30, 30, 0] kN
F_church    = interp1(tv_church, Fv_church, t_smooth, 'linear', 0);

%% 3. Figure: Measured Force & Moment Histories (Reproducing Fig. 5)
fig1 = figure('Name', 'Measured breaking wave loads', ...
              'Color', 'w', 'Units', 'inches', 'Position', [0.5, 0.5, 6.3, 6.2]);

subplot(3,1,1);
plot(t_smooth, Fh_smooth, 'k-', 'LineWidth', 1.2); hold on;
plot(t_exp, Fh_exp, 'ko', 'MarkerSize', 3.5, 'MarkerFaceColor', 'k');
plot([-0.2 1.5], [0 0], 'k--', 'LineWidth', 0.6);
ylabel('$F_h$ (kN)', 'Interpreter', 'latex');
xlim([-0.2 1.5]); ylim([-20 140]); box on;
legend('Fitted curve (PCHIP)', 'Digitized data', 'Location', 'northeast', 'FontSize', 7, 'Interpreter', 'latex');

subplot(3,1,2);
plot(t_smooth, Fv_smooth, 'b-', 'LineWidth', 1.2); hold on;
plot(t_exp, Fv_exp, 'bo', 'MarkerSize', 3.5, 'MarkerFaceColor', 'b');
plot([-0.2 1.5], [0 0], 'k--', 'LineWidth', 0.6);
ylabel('$F_v$ (kN)', 'Interpreter', 'latex');
xlim([-0.2 1.5]); ylim([-10 60]); box on;

subplot(3,1,3);
plot(t_smooth, M_smooth, 'r-', 'LineWidth', 1.2); hold on;
plot(t_exp, M_exp, 'ro', 'MarkerSize', 3.5, 'MarkerFaceColor', 'r');
plot([-0.2 1.5], [0 0], 'k--', 'LineWidth', 0.6);
xlabel('time $t$ (s)', 'Interpreter', 'latex');
ylabel('$M$ (kNm)', 'Interpreter', 'latex');
xlim([-0.2 1.5]); ylim([-50 200]); box on;

save_vector_pdf(fig1, 'gwk_measured_loads.pdf', [6.3, 6.2]);

%% 4. Figure: Measured Horizontal Force vs. Church-Roof Model (Fig. 15)
fig2 = figure('Name', 'Measured force and church-roof model', ...
              'Color', 'w', 'Units', 'inches', 'Position', [7.0, 4.0, 6.3, 3.0]);

plot(t_smooth, Fh_smooth, 'k-', 'LineWidth', 1.4); hold on;
plot(t_smooth, F_church, 'r-.', 'LineWidth', 1.3);
plot(tv_church, Fv_church, 'ro', 'MarkerSize', 3.5, 'MarkerFaceColor', 'r');
plot([-0.2 1.5], [0 0], 'k:', 'LineWidth', 0.6);

xlabel('time $t$ (s)', 'Interpreter', 'latex');
ylabel('$F_h$ (kN)', 'Interpreter', 'latex');
legend('Measured force (GWK Test 040590-05)', ...
       'Church-roof model ($F_{\mathrm{dyn,max}} = 120$ kN, $F_0 = 30$ kN, $t_A = 0.04$ s)', ...
       'Church-roof breakpoints', ...
       'Location', 'northeast', 'FontSize', 7, 'Interpreter', 'latex');
xlim([-0.2 1.5]); ylim([-20 140]); box on;

save_vector_pdf(fig2, 'church_roof_comparison.pdf', [6.3, 3.0]);

%% 5. Figure: Froude-Scaled Lab Model Load (Width 3.10 m -> 0.05 m, Peak = 10 N)
lambda = 3.10 / 0.05;           % Geometric scale factor = 62
s      = 1 / sqrt(lambda);      % Froude time scale factor = 1/7.874

tv_lab = (tv_church + t_A) * s; % [0, 5.08, 11.75, 128.3, 177.8] ms
pv     = [0, 1.0, 0.25, 0.25, 0];
F_lab  = @(t) 10.0 * interp1(tv_lab, pv, t, 'linear', 0);

t_lab_plot = linspace(-0.01, 0.20, 2000);

fig3 = figure('Name', 'Froude-scaled church-roof load', ...
              'Color', 'w', 'Units', 'inches', 'Position', [7.0, 0.5, 6.3, 2.5]);
plot(t_lab_plot * 1000, F_lab(t_lab_plot), 'r-', 'LineWidth', 1.4); hold on;
plot(tv_lab * 1000, pv * 10.0, 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
xlabel('time $t$ (ms)', 'Interpreter', 'latex');
ylabel('$F_{\mathrm{lab}}$ (N)', 'Interpreter', 'latex');
xlim([-10 200]); ylim([0 11.5]); box on;

save_vector_pdf(fig3, 'froude_scaled_load.pdf', [6.3, 2.5]);

%% 6. Probabilistic Model by PROVERBS (Kortenhaus et al., Vol. IIa, Chapter 5.1)
g       = 9.81;
Tp      = 4.38;                     % Prototype peak wave period [s] (GWK test 040590-05)
d       = 2.97;                     % Prototype water depth [m]
Tw_lab  = Tp * s;                   % Mean wave period at lab scale (0.556 s)
cov_T   = 0.25;                     % CoV of wave periods
Ti_mean = 2.0;                      % Target mean interval between impacts [s] (lab)
Pi      = Tw_lab / Ti_mean;         % Probability that a wave breaks as an impact
A_mean  = 10.0;                     % Mean peak force at lab scale [N]
rq      = F_0 / F_dyn_max;          % 0.25 (F0 / mean peak)
tp      = tv_lab(4);                % End of quasi-static plateau (~0.1283 s, lab)
tq      = tv_lab(5);                % End of load (~0.1778 s, lab)
T_sim   = 3600;                     % Record length [s] (1 h)
fs      = 4000;                     % Sampling rate [Hz]

% 6a. PROVERBS Statistical Distributions
% Eq. (14): GEV of relative horizontal force (GWK 1:50 parameters: alpha=3.97, beta=7.86, gamma=-0.32)
ga = 3.97; gb = 7.86; gg = -0.32;
gev = @(u) gb + (ga / gg) * (1 - (-log(u)).^gg);
% The GEV is truncated at a non-exceedance probability of 0.995 (about the largest value
% supported by the 260 large-scale tests); larger peaks would be extrapolation.
u_max = 0.995;
% Mean of the capped GEV, used to scale the mean peak force to A_mean
% (samples above u_max are set to the value at u_max, so this cap is included in the mean)
Fstar_mean = integral(@(u) max(gev(u), 0.5), 1e-12, u_max) + (1 - u_max) * max(gev(u_max), 0.5);

% Eqs. (50)-(53): Aeration reduction and rise-time lengthening from prototype impact rate
Ni   = Pi * 60 / Tp;                                        % Eq. (51)
Pa   = 2.0 + 5.3 * Ni;                                      % Eq. (50) [%]
k_fa = 7.726 / ((2.5 + Pa) * (97.5 - Pa))^0.372;            % Eq. (52)
k_ta = 1 / k_fa;                                            % Eq. (53)

% Eq. (21): t_r = k' * sqrt(d_eff/g) / F*, k' lognormal (mean 0.086, sd 0.084)
d_eff = d;
mk = 0.086; sk = 0.084;
sl = sqrt(log(1 + (sk / mk)^2));
ml = log(mk) - sl^2 / 2;

% Eq. (23): t_d = -c / ln(t_r) (t_r in s, prototype), c Gaussian (2.17, 1.08)
mc = 2.17; sc = 1.08;

sample = @(N_ev) sample_proverbs_events(N_ev, gev, u_max, Fstar_mean, A_mean, k_ta, ml, sl, d_eff, g, mc, sc, s);

% 6b. Impact Arrivals: Gamma-Distributed Wave Periods Thinned with Probability Pi
nW = ceil(1.3 * T_sim / Tw_lab);
tw = cumsum(gamma_rnd_local(1 / cov_T^2, Tw_lab * cov_T^2, nW, 1));
tw = tw(tw < T_sim - tq);
t0 = tw(rand(size(tw)) < Pi);
N  = numel(t0);
[Fp, tr, td] = sample(N);

% 6c. Time-Domain Impact Train
t = (0:round(T_sim * fs) - 1)' / fs;
F = zeros(size(t));
for j = 1:N
    i1  = floor(t0(j) * fs) + 1;
    i2  = min(ceil((t0(j) + max(tq, td(j))) * fs) + 1, numel(t));
    tau = t(i1:i2) - t0(j);
    F(i1:i2) = F(i1:i2) + union_event(tau, Fp(j), tr(j), td(j), rq * A_mean, tp, tq);
end

% 6c'. Figure: four 30 s windows of the impact train
win  = [0 30; 100 130; 250 280; 350 380];             % time windows (s)
labw = {'a', 'b', 'c', 'd'};
fig5 = figure('Name', 'PROVERBS impact train, four windows', ...
              'Color', 'w', 'Units', 'inches', 'Position', [1.0, 1.0, 6.3, 4.2]);
ymax = 0;
for k = 1:size(win, 1), ymax = max(ymax, max(F(t >= win(k, 1) & t <= win(k, 2)))); end
ymax = 5 * ceil(1.05 * ymax / 5);                      % same y-axis in all panels
for k = 1:size(win, 1)
    ax = subplot(2, 2, k);
    selk = t >= win(k, 1) & t <= win(k, 2);
    plot(ax, t(selk), F(selk), 'b-', 'LineWidth', 0.6);
    xlim(ax, win(k, :)); ylim(ax, [0 ymax]); box(ax, 'on');
    if k > 2, xlabel(ax, 'time $t$ (s)', 'Interpreter', 'latex'); end
    if mod(k, 2) == 1, ylabel(ax, '$F$ (N)', 'Interpreter', 'latex'); end
    text(-0.18, 1.04, ['(' labw{k} ')'], 'Units', 'normalized', 'Parent', ax, 'Interpreter', 'latex');
end
save_vector_pdf(fig5, 'proverbs_impact_windows.pdf', [6.3, 4.2]);

% 6d. Power Spectral Density: Welch Estimate vs. Shot-Noise Model G_FF = 2*nu*E[|P(f)|^2]
[fw, Gw] = welch_psd_local(F - mean(F), fs, 2^16);
nu   = N / T_sim;
NM   = 4000;
fsM  = 40000;
NFFT = 2^16;
[FpM, trM, tdM] = sample(NM);
fM = (0:NFFT / 2)' * fsM / NFFT;
S2 = zeros(size(fM));
for j = 1:NM
    tau = (0:ceil(max(tq, tdM(j)) * fsM))' / fsM;
    P   = fft(union_event(tau, FpM(j), trM(j), tdM(j), rq * A_mean, tp, tq), NFFT) / fsM;
    S2  = S2 + abs(P(1:NFFT / 2 + 1)).^2;
end
GM = 2 * nu * S2 / NM;

% Deterministic church-roof reference spectrum (tA = 0.04 s, tD = 0.11 s prototype, CoV = 0.4)
tau = (0:ceil(tq * fsM))' / fsM;
P0  = fft(union_event(tau, A_mean, t_A * s, t_D * s, rq * A_mean, tp, tq), NFFT) / fsM;
GC  = 2 * nu * (1 + 0.4^2) * abs(P0(1:NFFT / 2 + 1)).^2;

%% 7. Figure: Force Spectral Density
fig4 = figure('Name', 'Force spectral density', ...
              'Color', 'w', 'Units', 'inches', 'Position', [1.0, 1.0, 6.3, 3.0]);
b = axes(fig4);
hold(b, 'on');
yl = [1e-9 100];                                       % headroom at the top for the labels
plot(b, [5 5],     yl, 'k:', 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot(b, [100 100], yl, 'k:', 'LineWidth', 0.8, 'HandleVisibility', 'off');
selw = fw >= 0.2 & fw <= 500;
selm = fM >= 0.2 & fM <= 500;
h1 = plot(b, fw(selw), Gw(selw), 'b-', 'LineWidth', 0.5);
h2 = plot(b, fM(selm), GM(selm), 'k--', 'LineWidth', 1.0);
h3 = plot(b, fM(selm), GC(selm), 'r-.', 'LineWidth', 1.0);
set(b, 'XScale', 'log', 'YScale', 'log', 'XTick', [1 10 100], 'YTick', [1e-8 1e-6 1e-4 1e-2 1]);
xlim(b, [0.2 500]); ylim(b, yl); box(b, 'on'); grid(b, 'on');
text(b, 1.0, 20, 'quasi-static range', 'FontSize', 8, 'HorizontalAlignment', 'center', ...
     'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 1, 'Interpreter', 'latex');
text(b, 22, 20, 'impulsive range', 'FontSize', 8, 'HorizontalAlignment', 'center', ...
     'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 1, 'Interpreter', 'latex');
xlabel(b, 'frequency $f$ (Hz)', 'Interpreter', 'latex');
ylabel(b, '$G_{FF}$ (N$^2$/Hz)', 'Interpreter', 'latex');
legend(b, [h1 h2 h3], {'PROVERBS impact train (1 h)', 'PROVERBS shot-noise model', 'church-roof impacts (fixed shape)'}, ...
       'Location', 'southwest', 'FontSize', 8, 'Interpreter', 'latex');

save_vector_pdf(fig4, 'proverbs_force_spectrum.pdf', [6.3, 3.0]);

fprintf('Impacts: %d in %.0f s (mean interval %.2f s), Pi = %.3f, Pa = %.1f %%, k_ta = %.2f\n', ...
        N, T_sim, T_sim / N, Pi, Pa, k_ta);
fprintf('Peak force: mean %.2f N, CoV %.2f, max %.1f N\n', mean(Fp), std(Fp) / mean(Fp), max(Fp));
fprintf('Rise time (lab): median %.2f ms (5-95%%: %.2f-%.2f ms)\n', ...
        1e3 * median(tr), 1e3 * prctile_local(tr, 5), 1e3 * prctile_local(tr, 95));
fprintf('Impact duration (lab): median %.1f ms (5-95%%: %.1f-%.1f ms)\n', ...
        1e3 * median(td), 1e3 * prctile_local(td, 5), 1e3 * prctile_local(td, 95));
% numbers quoted in Section 3
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
fd = (0.2:0.01:100)'; Gd = wave_psd(fd, wave_params());            % shot-noise PSD of the design study
fprintf('RMS fluctuating force over 0-100 Hz: %.2f N (shot-noise PSD of the design study), %.2f N (1 h record)\n', ...
        sqrt(trapz(fd, Gd)), sqrt(trapz(fw(fw <= 100), Gw(fw <= 100))));
fprintf('PSD at 10 and 20 Hz: %.2e and %.2e N^2/Hz\n', interp1(fd, Gd, 10), interp1(fd, Gd, 20));
fprintf('random / fixed church-roof impacts at 10 Hz: %.1f\n', interp1(fM, GM, 10) / interp1(fM, GC, 10));
bnd = fw >= 5 & fw <= 100; GMw = interp1(fM, GM, fw(bnd)); Gw4 = Gw(bnd);
for k = 2:4                                            % three further one-hour records
    t0k = cumsum(gamma_rnd_local(1 / cov_T^2, Tw_lab * cov_T^2, nW, 1)); t0k = t0k(t0k < T_sim - tq);
    t0k = t0k(rand(size(t0k)) < Pi); [Fpk, trk, tdk] = sample(numel(t0k)); Fk = zeros(size(t));
    for j = 1:numel(t0k)
        i1 = floor(t0k(j) * fs) + 1; i2 = min(ceil((t0k(j) + max(tq, tdk(j))) * fs) + 1, numel(t));
        Fk(i1:i2) = Fk(i1:i2) + union_event(t(i1:i2) - t0k(j), Fpk(j), trk(j), tdk(j), rq * A_mean, tp, tq);
    end
    [~, Gk] = welch_psd_local(Fk - mean(Fk), fs, 2^16); Gw4 = Gw4 + Gk(bnd);
end
Gw4 = Gw4 / 4; oct = @(G) movmean(G, 41);              % smoothed over +-1 Hz
fprintf('1 h record vs shot-noise model, 5-100 Hz (smoothed over 2 Hz): max %.0f %% (one record), %.0f %% (mean of four records)\n', ...
        100 * max(abs(oct(Gw(bnd)) ./ oct(GMw) - 1)), 100 * max(abs(oct(Gw4) ./ oct(GMw) - 1)));

% restore MATLAB's default text interpreters
set(groot, 'defaultTextInterpreter', 'remove', 'defaultAxesTickLabelInterpreter', 'remove', ...
           'defaultLegendInterpreter', 'remove');
end

%% Local Helper Functions
function save_vector_pdf(fig, filename, dims_in)
    set(fig, 'PaperUnits', 'inches', 'PaperSize', dims_in, 'PaperPosition', [0, 0, dims_in]);
    print(fig, filename, '-dpdf');
end

function [Fp, tr, td] = sample_proverbs_events(N, gev, u_max, Fstar_mean, A_mean, k_ta, ml, sl, d_eff, g, mc, sc, s)
    u   = min(max(rand(N, 1), 1e-12), u_max);       % truncated at u_max (0.995)
    Fs  = max(gev(u), 0.5);                         % Relative force F*_h,max, Eq. (14)
    Fp  = A_mean * Fs / Fstar_mean;                 % Peak force [N], mean 10 N
    kp  = exp(ml + sl * randn(N, 1));               % k', lognormal
    trp = min(max(k_ta * kp * sqrt(d_eff / g) ./ Fs, 0.005), 0.5); % Rise time, Eqs. (21) & (53) [s]
    c   = max(mc + sc * randn(N, 1), 0.2);          % Eq. (23) parameter
    tdp = min(max(-c ./ log(min(trp, 0.9)), 2 * trp), 12); % Total duration, Eq. (23) [s]
    tr  = trp * s;
    td  = tdp * s;
end

function F = union_event(tau, Fp, tr, td, F0, tp, tq)
    tri  = Fp * min(tau / tr, (td - tau) / (td - tr));
    tri  = max(tri, 0);
    tri(tau < 0) = 0;
    trap = F0 * min(tau / tr, 1);                   % quasi-static load rises with the impact
    trap(tau > tp) = F0 * (tq - tau(tau > tp)) / (tq - tp);
    trap(tau < 0 | tau > tq) = 0;
    F = max(tri, trap);
end

function x = gamma_rnd_local(k, theta, m, n)
    x  = zeros(m, n);
    dd = k - 1 / 3;
    cc = 1 / sqrt(9 * dd);
    for i = 1:m * n
        while true
            z = randn;
            v = (1 + cc * z)^3;
            if v > 0 && log(rand) < z^2 / 2 + dd - dd * v + dd * log(v)
                x(i) = dd * v * theta;
                break;
            end
        end
    end
end

function [f, G] = welch_psd_local(x, fs, nw)
    w  = 0.5 - 0.5 * cos(2 * pi * (0:nw - 1)' / nw);
    U  = sum(w.^2);
    st = 1:nw / 2:numel(x) - nw + 1;
    G  = zeros(nw / 2 + 1, 1);
    for k = st
        X = fft(x(k:k + nw - 1) .* w);
        G = G + abs(X(1:nw / 2 + 1)).^2;
    end
    G = 2 * G / (fs * U * numel(st));
    G([1 end]) = G([1 end]) / 2;
    f = (0:nw / 2)' * fs / nw;
end

function p = prctile_local(x, q)
    x = sort(x(:));
    p = interp1(linspace(0, 100, numel(x)), x, q);
end
