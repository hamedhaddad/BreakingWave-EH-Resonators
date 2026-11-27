function [f_res_Hz, P_max_ss_nW, u1_ss_mm, out] = ...
    PEH_resonant_excitation_geom(n, k, a_m1, a_m2, a_m3, b_m3, L, opts)
%% =========================================================================
%  PIEZOELECTRIC VIBRATION ENERGY HARVESTER — RESONANT EXCITATION
%  GEOMETRY-PARAMETERISED VERSION (v4.0)
%  =========================================================================
%  Usage:
%    [f_res, P_max, u1_ss] = PEH_resonant_excitation_geom(n, k, a_m1, a_m2, a_m3, b_m3, L)
%    [f_res, P_max, u1_ss, out] = PEH_resonant_excitation_geom(..., opts)
%
%  Example (original geometry):
%    [f_res, P_max, u1] = PEH_resonant_excitation_geom(10, 6000, ...
%                                30e-3, 27e-3, 50e-3, 3e-3, 300e-3)
%
%  Inputs:
%    n    : number of mechanical DOFs (integer, n >= 1)
%    k    : inter-cell coupling stiffness between adjacent DOFs [N/m]
%    a_m1 : characteristic dimension of mass 1 (aluminium block) [m]
%           b_m1 = (5/3)*a_m1,   c_m1 = (75/30)*a_m1   (original 30 x 50 x 75 mm)
%    a_m2 : characteristic dimension of mass 2 (steel block) [m]
%           b_m2 = (38/27)*a_m2, c_m2 = (38/27)*a_m2   (original 27 x 38 x 38 mm)
%           a_m2 = 0 removes mass 2 (all DOFs then have equal mass)
%    a_m3 : width of the steel cantilever beam [m]        (original 50 mm)
%    b_m3 : thickness of the steel cantilever beam [m]    (original 3 mm)
%    L    : length of the steel cantilever beam [m]       (original 300 mm)
%    opts : (optional) struct with fields
%             .plot        true/false  plot time responses          (default false)
%             .log         true/false  append row to results file   (default false)
%             .verbose     true/false  print progress/summary       (default true)
%             .T_sine      sine duration [s]  (default: automatic, see Section 0)
%             .use_dampmat true/false  use Dampmat.mat if it matches n x n
%                                      (default false: a stored damping matrix
%                                      belongs to the original geometry)
%
%  Outputs:
%    f_res_Hz    : resonance frequency at R_opt (peak of total power FRF) [Hz]
%    P_max_ss_nW : maximum instantaneous total power in steady state [nW]
%    u1_ss_mm    : steady-state DOF 1 displacement amplitude [mm]
%    out         : struct with all results, including
%                  out.P_mean_ss_nW (steady-state MEAN power), out.R_opt_Ohm,
%                  out.u_max_ss_mm (largest steady-state amplitude of ANY
%                  DOF [mm]) and out.u_max_dof (which DOF),
%                  out.f_undamped_Hz (first undamped natural frequency; it is
%                  within ~0.1% of f_res for weakly coupled cases),
%                  voltages, geometry, masses, k_eq and time histories (out.sine)
%
%  Steps:
%    1. Builds the geometry, masses and coupled electromechanical model.
%    2. Calculates the undamped natural frequencies (to set the search band).
%    3. Finds the optimal load resistance R_opt and the resonance
%       frequency at R_opt (peak of the total power FRF).
%    4. Runs a time-domain simulation at R_opt with sinusoidal excitation
%       at f_res and extracts steady-state power and displacement.
%
%  State vector: q = [displacements; velocities; voltages]  (3n x 1)
%  Governing equation: q_dot = A(R_L)*q + b*F(t)
%
%  Version : 4.0  (geometry as inputs; based on PEH_resonant_excitation v3.3)
%
%  Note on "total voltage": each piezo drives its own load resistor, so
%  V_tot = sum_j V_j is the voltage that would be seen across a series
%  stack of the patches. The harvested power is sum_j V_j^2 / R_L.
% =========================================================================
if nargin < 7
    error('PEH:usage', ['Usage: PEH_resonant_excitation_geom(n, k, a_m1, a_m2, ' ...
                        'a_m3, b_m3, L[, opts])']);
end
if nargin < 8 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'plot'),        opts.plot        = false; end
if ~isfield(opts, 'log'),         opts.log         = false; end
if ~isfield(opts, 'verbose'),     opts.verbose     = true;  end
if ~isfield(opts, 'use_dampmat'), opts.use_dampmat = false; end

validateattributes(n,    {'numeric'}, {'scalar', 'integer', '>=', 1}, mfilename, 'n',    1);
validateattributes(k,    {'numeric'}, {'scalar', 'positive'},         mfilename, 'k',    2);
validateattributes(a_m1, {'numeric'}, {'scalar', 'positive'},         mfilename, 'a_m1', 3);
validateattributes(a_m2, {'numeric'}, {'scalar', 'nonnegative'},      mfilename, 'a_m2', 4);  % 0 = no mass 2
validateattributes(a_m3, {'numeric'}, {'scalar', 'positive'},         mfilename, 'a_m3', 5);
validateattributes(b_m3, {'numeric'}, {'scalar', 'positive'},         mfilename, 'b_m3', 6);
validateattributes(L,    {'numeric'}, {'scalar', 'positive'},         mfilename, 'L',    7);

%% =========================================================================
%  SECTION 0 — FIXED SETTINGS
%  =========================================================================
% --- Excitation settings ---
F0          = 1;      % Force amplitude [N]
force_dof   = 1;      % DOF at which the force is applied
pts_per_cyc = 40;     % Output samples per excitation cycle
T_sine_min  = 20;     % Minimum sine duration [s]
n_tau       = 10;     % Minimum sine duration in modal decay time constants

% --- Load resistance search range ---
RL_range = logspace(log10(0.5e3), log10(5e6), 50);   % [Ohm]

% --- Damping ---
% Rayleigh damping with this ratio on modes 1 and 2 (viscous for n = 1).
zeta_fallback = 0.01;

% --- Results log (one row appended per run when opts.log = true) ---
results_file = 'PEH_results_geom.mat';

%% =========================================================================
%  SECTION 1 — GEOMETRY AND MATERIAL PROPERTIES
%  =========================================================================
% Mass 1 (Aluminium block): aspect ratios fixed to the original 30 x 50 x 75 mm
roh_m1 = 2700;
b_m1   = (5/3)   * a_m1;
c_m1   = (75/30) * a_m1;

% Mass 2 (Steel block): aspect ratios fixed to the original 27 x 38 x 38 mm
roh_m2 = 7850;
b_m2   = (38/27) * a_m2;
c_m2   = (38/27) * a_m2;

% Mass 3 (Steel cantilever beam): width, thickness and length are independent
roh_m3 = 7850;
c_m3   = L;

m1 = roh_m1 * a_m1 * b_m1 * c_m1;   % [kg]
m2 = roh_m2 * a_m2 * b_m2 * c_m2;   % [kg]
m3 = roh_m3 * a_m3 * b_m3 * c_m3;   % [kg]

%% =========================================================================
%  SECTION 2 — STRUCTURAL MATRICES (Mass, Stiffness, Damping)
%  =========================================================================
% Cantilever tip stiffness with empirical correction factor (0.66)
E_beam = 200e9;                                   % [Pa]
I_beam = (a_m3 * b_m3^3) / 12;                    % [m^4]
k_eq   = 3 * E_beam * I_beam / (c_m3)^3 * 0.66;   % [N/m]

% Equivalent lumped masses (33/140 Rayleigh correction for cantilever)
M_eq = m1 + m2 + (33/140) * m3;   % even DOFs
m_eq = m1 +      (33/140) * m3;   % odd DOFs

% Mass matrix
m_vec = m_eq * ones(n, 1);
m_vec(2:2:n) = M_eq;
M = diag(m_vec);

% Stiffness matrix (tridiagonal + base stiffness k_eq)
if n == 1
    K = k_eq;                     % single cell: no coupling spring
else
    K = zeros(n);
    for i = 1:n-1
        K(i,   i  ) = K(i, i) + 2*k;
        K(i,   i+1) = -k;
        K(i+1, i  ) = -k;
    end
    for i = 1:n
        K(i, i) = K(i, i) + k_eq;
    end
    K(1, 1) = k_eq + k;
    K(n, n) = k_eq + k;
end

% Undamped natural frequencies
w_und = sqrt(sort(real(eig(K, M))));             % [rad/s]

% Damping matrix
C = [];
if opts.use_dampmat && exist('Dampmat.mat', 'file') == 2
    S_damp = load('Dampmat.mat');
    if isfield(S_damp, 'C') && isequal(size(S_damp.C), [n n])
        C = S_damp.C;
        damp_src = 'Dampmat.mat';
    end
end
if isempty(C)
    if n == 1
        C = 2 * zeta_fallback * w_und(1) * M;
        damp_src = sprintf('Viscous, zeta = %.3f', zeta_fallback);
    else
        ab = [1/(2*w_und(1)), w_und(1)/2; 1/(2*w_und(2)), w_und(2)/2] \ ...
             [zeta_fallback; zeta_fallback];
        C  = ab(1)*M + ab(2)*K;
        damp_src = sprintf('Rayleigh, zeta = %.3f on modes 1-2', zeta_fallback);
    end
end

%% =========================================================================
%  SECTION 3 — PIEZOELECTRIC COUPLING MATRICES
%  =========================================================================
hp  = 3e-4;  hs = 1e-3;  hpc = (hp + hs) / 2;  b_p = 0.014;
d31 = -170e-12;  E_p = 15.857e9;  e31 = d31 * E_p;  C_p = 127e-9;
corfactor1 = 1e-2;  corfactor2 = 2e-2;

if b_p > a_m3
    warning('PEH:patchWidth', ['Piezo patch width (%.1f mm) exceeds the beam ' ...
            'width a_m3 (%.1f mm).'], b_p*1e3, a_m3*1e3);
end

xp = 2 * e31 * b_p * hpc * corfactor1;   % mech -> elec coupling
kr =     e31 * b_p * hpc * corfactor2;   % elec -> mech coupling

THETAmat1 = 2 * xp * eye(n);
THETAmat2 = kr     * eye(n);
CPmat     = C_p    * eye(n);

% State matrix as a function of R_L
build_A = @(RL) [ zeros(n),  eye(n),             zeros(n)               ;
                 -M\K,      -M\C,                M\THETAmat1            ;
                  zeros(n), -CPmat\THETAmat2,   -CPmat\((1/RL)*eye(n)) ];

% Forcing vector (force of 1 N at force_dof, entering via M\F)
F_dof = zeros(n, 1);
F_dof(min(force_dof, n)) = 1;
b_in = zeros(3*n, 1);
b_in(n+1:2*n) = M \ F_dof;

%% =========================================================================
%  SECTION 4 — FIRST NATURAL FREQUENCY (UNDAMPED ESTIMATE)
%  =========================================================================
f_und = w_und / (2*pi);   % [Hz]
f_n1  = f_und(1);

% Search band for the first-mode peak: stops halfway to mode 2
if n >= 2
    f_n2 = f_und(2);
    gap  = f_n2 - f_n1;
    f_lo = max(f_n1 - 0.5*gap, 0.5*f_n1);
    f_hi = f_n1 + 0.5*gap;
else
    f_n2 = NaN;
    f_lo = 0.5 * f_n1;
    f_hi = 1.5 * f_n1;
end

%% =========================================================================
%  SECTION 5 — OPTIMAL LOAD RESISTANCE AND RESONANCE AT R_opt
%  =========================================================================
N_R    = numel(RL_range);
P_grid = zeros(1, N_R);   % peak power per F^2 [W/N^2]

if opts.verbose
    fprintf('[n = %2d, k = %6g, a1 = %.1f, a2 = %.1f, w = %.1f, t = %.2f, L = %.0f mm] ', ...
            n, k, a_m1*1e3, a_m2*1e3, a_m3*1e3, b_m3*1e3, L*1e3);
end
t_run = tic;
for qi = 1:N_R
    P_grid(qi) = peak_power(build_A(RL_range(qi)), b_in, n, RL_range(qi), f_lo, f_hi);
end

% Refine R_opt between neighbouring grid points
[~, idx] = max(P_grid);
if idx == 1 || idx == N_R
    warning('PEH:Ropt', ['R_opt lies at the edge of the search range (%.3g Ohm). ' ...
            'Consider widening RL_range.'], RL_range(idx));
end
logR_a = log10(RL_range(max(idx-1, 1)));
logR_b = log10(RL_range(min(idx+1, N_R)));
negP   = @(logR) -peak_power(build_A(10^logR), b_in, n, 10^logR, f_lo, f_hi);
logR_opt = fminbnd(negP, logR_a, logR_b, optimset('TolX', 1e-4));
R_opt    = 10^logR_opt;

% Resonance frequency at R_opt (exact peak of total power FRF)
A_opt = build_A(R_opt);
[P_res_per_N2, f_res] = peak_power(A_opt, b_in, n, R_opt, f_lo, f_hi);

% Voltage amplitudes at f_res predicted by the FRF (checks the time response)
H_res     = (1j*2*pi*f_res*eye(3*n) - A_opt) \ b_in;
V_frf_amp = abs(H_res(2*n+1:3*n)) * F0;   % n x 1 [V]

%% =========================================================================
%  SECTION 6 — TIME-DOMAIN SIMULATION AT R_opt (SINE AT f_res)
%  =========================================================================
% Simulation length: at least T_sine_min, and at least n_tau decay time
% constants of the first mode, so that steady state is reached for any
% geometry (lower f_res => slower decay).
if isfield(opts, 'T_sine') && ~isempty(opts.T_sine)
    T_sine = opts.T_sine;
else
    tau    = 1 / (zeta_fallback * 2*pi*f_res);    % first-mode decay time [s]
    T_sine = max(T_sine_min, n_tau * tau);
end

N_state = 3*n;
b_gain  = b_in * F0;
ode_opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-9, 'MaxStep', 1/(20*f_res));

sine_fn = @(t) sin(2*pi*f_res*t);
t_sine  = (0 : 1/(pts_per_cyc*f_res) : T_sine)';
[t_s, q_s] = ode45(@(t,q) A_opt*q + b_gain*sine_fn(t), t_sine, zeros(N_state,1), ode_opt);
u1_s = q_s(:, 1);                                   % DOF 1 displacement [m]
V_s  = q_s(:, 2*n+1:3*n);                           % piezo voltages across R_L [V]
V_tot_s = sum(V_s, 2);                              % total (series-equivalent) voltage [V]
P_s  = sum(V_s.^2, 2) / R_opt;                      % total power [W]

% Steady-state values from the last 25% of the sine record (whole cycles)
N_cyc = max(floor(0.25 * T_sine * f_res), 1);
ss    = t_s >= T_sine - N_cyc/f_res;
P_ss     = mean(P_s(ss));                           % steady-state MEAN power [W]
P_max_ss = max(P_s(ss));                            % steady-state MAXIMUM power [W]
u1_ss    = max(abs(u1_s(ss)));                      % steady-state DOF 1 amplitude [m]
% Largest steady-state amplitude over ALL DOFs (used for design limits:
% the force acts at DOF 1, but another cell may move more)
[u_max_ss, i_umax] = max(max(abs(q_s(ss, 1:n)), [], 1));   % [m]

% Steady-state voltage measures (one value per piezo)
V_amp = max(abs(V_s(ss, :)), [], 1).';        % n x 1 amplitude [V]
V_rms = sqrt(mean(V_s(ss, :).^2, 1)).';       % n x 1 RMS [V]
V_tot_rms = sqrt(sum(V_rms.^2));              % gives P_ss = V_tot_rms^2 / R_opt
[V_max_amp, i_Vmax] = max(V_amp);

% Total (summed / series-equivalent) voltage
V_sum_amp = max(abs(V_tot_s(ss)));            % amplitude [V]
V_sum_rms = sqrt(mean(V_tot_s(ss).^2));       % RMS [V]

if opts.verbose
    fprintf(['f_res = %.4f Hz, R_opt = %.1f kOhm, P_max = %.4f nW, ' ...
             'u1 = %.4f mm  (%.1f s)\n'], ...
            f_res, R_opt/1e3, P_max_ss*1e9, u1_ss*1e3, toc(t_run));
end

%% =========================================================================
%  SECTION 7 — PLOTS: POWER, DOF 1 DISPLACEMENT AND OUTPUT VOLTAGES
%  =========================================================================
if opts.plot
    figure('Name', sprintf('Sine at resonance (n = %d, k = %g)', n, k), 'Color', 'w');
    subplot(3,1,1);
    plot(t_s, P_s*1e9, 'm', 'LineWidth', 1);
    hold on;
    yline(P_ss*1e9, 'k--', sprintf('Steady-state mean = %.3f nW', P_ss*1e9), 'LineWidth', 1.2, 'Interpreter', 'latex');
    set(gca, 'TickLabelInterpreter', 'latex');
    ylabel('Total power (nW)', 'FontSize', 12, 'Interpreter', 'latex');
    title(sprintf('Sine at $f_{\\mathrm{res}} = %.4f$ Hz, $F_0 = %g$ N, $k = %g$ N/m, $n = %d$, $R_{\\mathrm{opt}} = %.1f$ k$\\Omega$', ...
          f_res, F0, k, n, R_opt/1e3), 'Interpreter', 'latex');
    grid on;
    subplot(3,1,2);
    plot(t_s, u1_s*1e3, 'b', 'LineWidth', 1);
    set(gca, 'TickLabelInterpreter', 'latex');
    ylabel('DOF 1 displacement (mm)', 'FontSize', 12, 'Interpreter', 'latex');
    grid on;
    subplot(3,1,3);
    if n > 1
        h_ind = plot(t_s, V_s, 'LineWidth', 0.5, 'Color', [0.7 0.7 0.7]);
        hold on;
    end
    h_tot = plot(t_s, V_tot_s, 'r', 'LineWidth', 1.2);
    set(gca, 'TickLabelInterpreter', 'latex');
    xlabel('Time (s)', 'FontSize', 12, 'Interpreter', 'latex');
    ylabel('Output voltage (V)', 'FontSize', 12, 'Interpreter', 'latex');
    if n > 1
        legend([h_tot, h_ind(1)], ...
               {sprintf('Total (amp = %.3f V)', V_sum_amp), 'Individual piezos'}, ...
               'Location', 'eastoutside', 'FontSize', 9, 'Interpreter', 'latex');
    else
        legend(h_tot, sprintf('$V_1$ (amp = %.3f V)', V_sum_amp), ...
               'Location', 'eastoutside', 'FontSize', 9, 'Interpreter', 'latex');
    end
    grid on;
end

%% =========================================================================
%  SECTION 8 — OUTPUTS, RESULTS LOG AND SUMMARY
%  =========================================================================
% Main outputs
f_res_Hz    = f_res;
P_max_ss_nW = P_max_ss * 1e9;
u1_ss_mm    = u1_ss * 1e3;

% Scalars only, so the run can be appended to the results table
res = struct( ...
    'n',                    n, ...
    'k_N_per_m',            k, ...
    'a_m1_m',               a_m1, ...
    'a_m2_m',               a_m2, ...
    'a_m3_m',               a_m3, ...
    'b_m3_m',               b_m3, ...
    'L_m',                  L, ...
    'm1_kg',                m1, ...
    'm2_kg',                m2, ...
    'm3_kg',                m3, ...
    'k_eq_N_per_m',         k_eq, ...
    'F0_N',                 F0, ...
    'damping',              damp_src, ...
    'f_undamped_Hz',        f_n1, ...
    'f_res_Hz',             f_res, ...
    'R_opt_Ohm',            R_opt, ...
    'P_FRF_peak_nW_per_N2', P_res_per_N2*1e9, ...
    'P_max_ss_nW',          P_max_ss*1e9, ...
    'P_mean_ss_nW',         P_ss*1e9, ...
    'u1_sine_ss_mm',        u1_ss*1e3, ...
    'u_max_ss_mm',          u_max_ss*1e3, ...
    'u_max_dof',            i_umax, ...
    'V1_amp_V',             V_amp(1), ...
    'V1_rms_V',             V_rms(1), ...
    'V_max_amp_V',          V_max_amp, ...
    'V_max_piezo',          i_Vmax, ...
    'V_sum_amp_V',          V_sum_amp, ...
    'V_sum_rms_V',          V_sum_rms, ...
    'V_total_rms_V',        V_tot_rms, ...
    'T_sine_s',             T_sine);

if opts.log
    row = struct2table(res);
    row.damping   = string(row.damping);
    row.timestamp = datetime('now');
    if exist(results_file, 'file') == 2
        S_res = load(results_file, 'T_results');
        T_results = [S_res.T_results; row];
    else
        T_results = row;
    end
    save(results_file, 'T_results');
end

if opts.verbose && opts.plot
    fprintf('============================================================\n');
    fprintf('  n = %d,  k = %g N/m,  damping: %s\n', n, k, damp_src);
    fprintf('  Mass 1 : %.1f x %.1f x %.1f mm  (%.4f kg)\n', a_m1*1e3, b_m1*1e3, c_m1*1e3, m1);
    fprintf('  Mass 2 : %.1f x %.1f x %.1f mm  (%.4f kg)\n', a_m2*1e3, b_m2*1e3, c_m2*1e3, m2);
    fprintf('  Beam   : %.1f x %.2f x %.1f mm  (%.4f kg), k_eq = %.1f N/m\n', ...
            a_m3*1e3, b_m3*1e3, L*1e3, m3, k_eq);
    fprintf('  First natural frequency (undamped): %.4f Hz\n', f_n1);
    fprintf('  Resonance frequency at R_opt      : %.4f Hz\n', f_res);
    fprintf('  Optimal load resistance R_opt     : %.2f kOhm\n', R_opt/1e3);
    fprintf('  Steady-state MAXIMUM power        : %.4f nW\n', P_max_ss*1e9);
    fprintf('  Steady-state MEAN power           : %.4f nW  (FRF check: %.4f nW)\n', ...
            P_ss*1e9, P_res_per_N2*F0^2*1e9);
    fprintf('  Steady-state DOF 1 amplitude      : %.4f mm\n', u1_ss*1e3);
    fprintf('  Total voltage amplitude (series)  : %.4f V\n', V_sum_amp);
    fprintf('============================================================\n');
end

out      = res;
out.f_n2 = f_n2;
% Vector quantities (kept out of res so the results table stays scalar)
out.V_amp_V     = V_amp;
out.V_rms_V     = V_rms;
out.V_frf_amp_V = V_frf_amp;
out.sine = struct('t', t_s, 'P', P_s, 'u1', u1_s, 'V', V_s, ...
                  'V_tot', V_tot_s, 'f', f_res);
end

%% =========================================================================
%  LOCAL FUNCTIONS
%  =========================================================================
function [P_pk, f_pk] = peak_power(A, b, n, RL, f_lo, f_hi)
% Peak total harvested power per F^2 [W/N^2] between f_lo and f_hi, and the
% frequency at which it occurs. Coarse grid via eigen-decomposition, then
% exact refinement of the peak with fminbnd.
    f_grid = linspace(f_lo, f_hi, 2001);
    [V, D] = eig(A);
    lam    = diag(D);
    c      = V \ b;
    Hv     = V(2*n+1:3*n, :) * (c ./ (1j*2*pi*f_grid - lam));   % n x Nf
    P      = sum(abs(Hv).^2, 1) / (2*RL);
    [~, i0] = max(P);
    fa = f_grid(max(i0-1, 1));
    fb = f_grid(min(i0+1, numel(f_grid)));
    Pfun = @(f) power_at(A, b, n, RL, f);
    f_pk = fminbnd(@(f) -Pfun(f), fa, fb, optimset('TolX', 1e-7));
    P_pk = Pfun(f_pk);
end

function P = power_at(A, b, n, RL, f)
% Total harvested power per F^2 [W/N^2] at a single frequency (direct solve)
    H = (1j*2*pi*f*eye(size(A)) - A) \ b;
    P = sum(abs(H(2*n+1:3*n)).^2) / (2*RL);
end
