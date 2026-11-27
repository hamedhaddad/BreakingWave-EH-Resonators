%% =========================================================================
%  LATIN HYPERCUBE SAMPLING OF PEH DESIGN AND GEOMETRY PARAMETERS
%  =========================================================================
%  Generates physically realistic Latin Hypercube samples of
%     n, k, a_m1, a_m2, a_m3, b_m3, L
%  screens them against beam-theory constraints, runs
%  PEH_resonant_excitation_geom for each candidate, rejects designs whose
%  response violates the design limits (displacement, stress, piezo
%  strain), and continues until N_samples ACCEPTED designs are obtained.
%  For each design it stores
%     f_res [Hz], P_max (steady state) [nW], u1_ss (steady state) [mm]
%  plus supporting quantities.
%
%  Mass 2 is sampled directly through its dimension a_m2, from 0 (no
%  mass 2) to 0.9 x the upper bound of a_m1. Its other dimensions follow
%  the fixed aspect ratios b_m2 = c_m2 = (38/27)*a_m2.
%
%  No Statistics Toolbox is required.
%  Requires PEH_resonant_excitation_geom.m on the MATLAB path
%  (the version that accepts a_m2 = 0 and returns out.u_max_ss_mm).
%
%  -------------------------------------------------------------------------
%  RATIONALE FOR THE PARAMETER BOUNDS
%  -------------------------------------------------------------------------
%  n, k       : same ranges as the existing CVAE dataset (n = 2..20,
%               k = 1-20 kN/m).
%  a_m1       : 15-40 mm. Aluminium block from 15 x 25 x 37.5 mm to
%               40 x 66.7 x 100 mm (fixed aspect ratios), i.e.
%               m1 = 0.04-0.72 kg.
%  a_m2       : 0-36 mm, i.e. from 0 (no mass 2) to 0.9 x the upper bound
%               of a_m1 (0.9 x 40 mm). Steel block up to 36 x 50.7 x 50.7 mm,
%               i.e. m2 = 0-0.73 kg. The original design (a_m2 = 27 mm)
%               lies inside this range.
%  a_m3       : 20-50 mm. Lower bound: wider than the 14 mm piezo patch.
%               Upper bound: w/L <= 0.25 for L >= 200 mm, so the
%               cantilever behaves as a beam rather than a plate.
%  b_m3       : 2-6 mm. Below ~2 mm the heaviest tip masses produce large
%               gravity sag on long beams (non-linear, large deflection).
%  L          : 200-400 mm, centred on the original 300 mm. L/t >= 33
%               everywhere within the bounds.
%
%  -------------------------------------------------------------------------
%  STAGE 1: CONSTRAINTS CHECKED BEFORE SIMULATION (geometry only)
%  -------------------------------------------------------------------------
%   - L/t >= 20         : Euler-Bernoulli theory valid (shear deformation
%                         and rotary inertia negligible).
%   - w/L <= 0.25       : beam, not plate, behaviour.
%   - static sag <= 5% L: gravity tip deflection under the heaviest lumped
%                         mass (M_eq*g/k_eq) stays in the linear,
%                         small-deflection range. This also limits how low
%                         f_res can go (about 3.5 Hz or more at L = 400 mm).
%   - static root stress <= 100 MPa : about one third of the yield strength
%                         of steel (250-350 MPa), leaving margin for the
%                         dynamic stress at resonance.
%  With the bounds below, about 96% of LHS candidates pass this stage.
%  Formulas (w = a_m3, t = b_m3, I = w*t^3/12, E = 200 GPa):
%     k_eq        = 0.66 * 3*E*I/L^3                (as in the model)
%     M_max       = m1 + m2 + (33/140)*m_beam      (heaviest lumped mass)
%     static sag  = M_max*g/k_eq
%     sigma_static= M_max*g*L*(t/2)/I              (root bending stress)
%
%  -------------------------------------------------------------------------
%  STAGE 2: DESIGN LIMITS CHECKED AFTER SIMULATION (response-based)
%  -------------------------------------------------------------------------
%  A design is REJECTED if any limit below is exceeded. All limits use the
%  largest steady-state amplitude over ALL cells, u_max (the force acts on
%  cell 1, but another cell may move more). Set a limit to Inf to disable it.
%   - u_max/L <= 5%     : linear (small-deflection) beam theory remains
%                         accurate; beyond ~10% geometric non-linearity
%                         becomes significant.
%   - u_max <= 10 mm    : practical amplitude / clearance limit for the
%                         device (casing, end stops, adjacent cells).
%   - root stress <= 150 MPa : static + dynamic bending stress at the
%                         beam root, sigma = sigma_static + 3*E*t*u/(2*L^2).
%                         150 MPa is below the fatigue (endurance) limit of
%                         typical structural steel (~200 MPa), as a
%                         harvester runs for millions of cycles.
%   - root strain <= 500 microstrain : surface strain under the piezo
%                         patch at the beam root. Piezoceramics (PZT) are
%                         brittle; 500 microstrain is a common working
%                         limit to avoid cracking and depolarisation over
%                         long-term cyclic use. For steel this corresponds
%                         to ~100 MPa, so it is usually the governing limit.
%   - f_res range (optional): e.g. [5 50] Hz to target a known ambient
%                         vibration band. Disabled by default ([0 Inf]).
%  Formulas (u = u_max in metres, t = b_m3, E = 200 GPa):
%     sigma_dyn   = 3*E*t*u/(2*L^2)   (cantilever with tip deflection u)
%     sigma_total = sigma_static + sigma_dyn
%     strain_root = sigma_total/E
%
%  HOW TO CHANGE THE LIMITS: edit the values in Section 3 (struct C).
%  Set any stage-2 limit to Inf to disable it. Every simulated design,
%  accepted or not, is saved in PEH_LHS_geometry_all_runs.csv together
%  with the reason for rejection, so the limits can also be re-applied
%  afterwards without re-running the simulations.
%
%  On a previous 200-sample run, these limits rejected about 19% of designs.
%  The pool of candidates is therefore larger than N_samples; the script
%  works through the pool in random order until N_samples designs are
%  accepted. Note that rejection removes the most compliant designs, so
%  the accepted set no longer has an exact LHS spread at that edge.
%
%  -------------------------------------------------------------------------
%  NOTES
%  -------------------------------------------------------------------------
%  - The piezo properties and coupling factors in the model are fixed;
%    they do not scale with the beam geometry.
%  - The empirical factors in the model (0.66 on k_eq, 33/140 on the beam
%    mass) were set for the original geometry.
%  - The model is linear: displacement scales with F0 and power with F0^2.
%    The response-based limits therefore depend on F0 (1 N in the model).
%  - Runtime is roughly 10-40 s per run (longer for large n). For large
%    N_samples, the main loop can be converted to parfor (run the whole
%    pool, then accept the first N_samples that pass) if the Parallel
%    Computing Toolbox is available.
%
%  Outputs:
%    PEH_LHS_geometry_results.csv     : ACCEPTED designs only (N_samples)
%    PEH_LHS_geometry_all_runs.csv    : every simulated design, with the
%                                       acceptance status and the reason
%                                       for any rejection
%    PEH_LHS_geometry_results.mat     : both tables (T, T_all), bounds and limits
%
% =========================================================================
clear; clc;

%% =========================================================================
%  1. SETTINGS
%  =========================================================================
N_samples   = 200;         % number of ACCEPTED designs required
pool_factor = 2;           % candidate pool = pool_factor x N_samples
seed        = 42;          % random seed (reproducible)
out_file    = 'PEH_LHS_geometry_results.mat';
csv_file    = 'PEH_LHS_geometry_results.csv';
csv_all     = 'PEH_LHS_geometry_all_runs.csv';
save_every  = 25;          % checkpoint frequency (runs)

%% =========================================================================
%  2. PARAMETER BOUNDS
%  =========================================================================
%  Name          Lower      Upper      Unit   Note
B.n    = [2,        20      ];   % [-]    integer number of cells (as CVAE dataset)
B.k    = [1e3,      20e3    ];   % [N/m]  inter-cell coupling stiffness (as CVAE dataset)
B.a_m1 = [15e-3,    40e-3   ];   % [m]    mass 1 (Al): 15x25x37.5 to 40x66.7x100 mm, m1 = 0.04-0.72 kg
B.a_m2 = [0,  0.9*B.a_m1(2) ];   % [m]    mass 2 (steel): 0 (no mass 2) to 0.9 x upper a_m1 = 36 mm
B.a_m3 = [20e-3,    50e-3   ];   % [m]    beam width: >= 14 mm piezo patch, w/L <= 0.25
B.b_m3 = [2e-3,     6e-3    ];   % [m]    beam thickness: >= 2 mm limits gravity sag
B.L    = [200e-3,   400e-3  ];   % [m]    beam length, centred on original 300 mm (L/t >= 33)

names = {'n', 'k', 'a_m1', 'a_m2', 'a_m3', 'b_m3', 'L'};
Nd    = numel(names);
lb    = cellfun(@(s) B.(s)(1), names);
ub    = cellfun(@(s) B.(s)(2), names);

%% =========================================================================
%  3. CONSTRAINTS AND DESIGN LIMITS
%  =========================================================================
% --- Stage 1: geometry, checked before simulation ---
C.min_L_over_t   = 20;        % L/t >= 20  (Euler-Bernoulli valid)
C.max_w_over_L   = 0.25;      % w/L <= 0.25 (beam rather than plate)
C.max_sag_over_L = 0.05;      % static gravity tip sag <= 5% of L
C.max_sigma_stat = 100e6;     % [Pa] static root stress

% --- Stage 2: response, checked after simulation (Inf = disabled) ---
C.max_u_over_L     = 0.05;    % u_max/L <= 5%  (small-deflection theory)
C.max_u_mm         = 10;      % [mm] absolute amplitude / clearance limit
C.max_sigma_total  = 150e6;   % [Pa] static + dynamic root stress (fatigue)
C.max_strain_piezo = 500e-6;  % [-]  root surface strain (PZT patch)
C.f_res_range      = [0 Inf]; % [Hz] optional target band, e.g. [5 50]

% Material and fixed geometry (must match PEH_resonant_excitation_geom)
rho1 = 2700;  rho2 = 7850;  rho3 = 7850;  E3 = 200e9;  g = 9.81;
ar1  = (5/3) * (75/30);     % b_m1*c_m1 / a_m1^2
ar2  = (38/27)^2;           % b_m2*c_m2 / a_m2^2

%% =========================================================================
%  4. LATIN HYPERCUBE SAMPLING WITH STAGE-1 SCREENING
%  =========================================================================
%  A large LHS design is generated and geometrically infeasible points are
%  removed. A pool of N_pool feasible points is then drawn in random order.
rng(seed, 'twister');
N_pool = ceil(pool_factor * N_samples);
N_cand = 10 * N_pool;
while true
    U = lhs_unit(N_cand, Nd);                 % N_cand x Nd in [0,1)
    X = lb + U .* (ub - lb);

    % Integer number of cells: equal-width strata over 2..20
    X(:,1) = floor(B.n(1) + U(:,1) * (B.n(2) - B.n(1) + 1));

    D = derived_quantities(X, rho1, rho2, rho3, E3, g, ar1, ar2);

    feasible = D.L_over_t   >= C.min_L_over_t   & ...
               D.w_over_L   <= C.max_w_over_L   & ...
               D.sag_over_L <= C.max_sag_over_L & ...
               D.sigma_stat <= C.max_sigma_stat;

    if nnz(feasible) >= N_pool, break; end
    N_cand = 2 * N_cand;
    fprintf('Only %d feasible of %d candidates; enlarging the design.\n', ...
            nnz(feasible), size(X,1));
end
fprintf('Stage 1: %d of %d candidates feasible (%.1f%%); pool of %d drawn.\n', ...
        nnz(feasible), N_cand, 100*nnz(feasible)/N_cand, N_pool);

idx_feas = find(feasible);
pick     = idx_feas(randperm(numel(idx_feas), N_pool));
X        = X(pick, :);
D        = structfun(@(v) v(pick), D, 'UniformOutput', false);

%% =========================================================================
%  5. RUN THE MODEL UNTIL N_samples DESIGNS ARE ACCEPTED
%  =========================================================================
f_res  = NaN(N_pool,1);   P_max  = NaN(N_pool,1);   P_mean = NaN(N_pool,1);
u1_ss  = NaN(N_pool,1);   u_max  = NaN(N_pool,1);   R_opt  = NaN(N_pool,1);
V_sum  = NaN(N_pool,1);   T_sim  = NaN(N_pool,1);
sig_tot = NaN(N_pool,1);  strain = NaN(N_pool,1);
ran      = false(N_pool,1);      % simulated
accepted = false(N_pool,1);      % passed all stage-2 limits
reason   = repmat({''}, N_pool, 1);

run_opts = struct('plot', false, 'log', false, 'verbose', false);
warning('off', 'PEH:patchWidth');

t0 = tic;
N_acc = 0;
for i = 1:N_pool
    if N_acc >= N_samples, break; end

    n    = X(i,1);   k    = X(i,2);   a_m1 = X(i,3);   a_m2 = X(i,4);
    a_m3 = X(i,5);   b_m3 = X(i,6);   L    = X(i,7);
    ran(i) = true;
    try
        [f_res(i), P_max(i), u1_ss(i), o] = PEH_resonant_excitation_geom( ...
            n, k, a_m1, a_m2, a_m3, b_m3, L, run_opts);
        P_mean(i) = o.P_mean_ss_nW;
        R_opt(i)  = o.R_opt_Ohm;
        V_sum(i)  = o.V_sum_amp_V;
        T_sim(i)  = o.T_sine_s;
        u_max(i)  = o.u_max_ss_mm;

        % Root stress (static + dynamic) and surface strain, classical
        % cantilever with tip deflection u_max: sigma_dyn = 3*E*t*u/(2*L^2)
        u_m        = u_max(i) * 1e-3;
        sig_tot(i) = D.sigma_stat(i) + 3 * E3 * b_m3 * u_m / (2 * L^2);
        strain(i)  = sig_tot(i) / E3;

        % Stage-2 checks
        why = {};
        if u_m / L      > C.max_u_over_L,     why{end+1} = 'u/L';       end
        if u_max(i)     > C.max_u_mm,         why{end+1} = 'u_max';     end
        if sig_tot(i)   > C.max_sigma_total,  why{end+1} = 'stress';    end
        if strain(i)    > C.max_strain_piezo, why{end+1} = 'strain';    end
        if f_res(i) < C.f_res_range(1) || f_res(i) > C.f_res_range(2)
            why{end+1} = 'f_res';
        end

        if isempty(why)
            accepted(i) = true;
            N_acc = N_acc + 1;
            status = sprintf('ACCEPTED %d/%d', N_acc, N_samples);
        else
            reason{i} = strjoin(why, ', ');
            status = ['rejected (' reason{i} ')'];
        end
        fprintf(['run %4d  n=%2d k=%6.0f a1=%4.1f a2=%4.1f w=%4.1f t=%.2f L=%5.1f mm | ' ...
                 'f_res=%7.3f Hz  P_max=%9.3f nW  u_max=%7.3f mm  sigma=%5.1f MPa | %s\n'], ...
                i, n, k, a_m1*1e3, a_m2*1e3, a_m3*1e3, b_m3*1e3, L*1e3, ...
                f_res(i), P_max(i), u_max(i), sig_tot(i)/1e6, status);
    catch err
        reason{i} = ['failed: ' err.message];
        fprintf('run %4d  FAILED: %s\n', i, err.message);
    end

    if mod(i, save_every) == 0
        [T, T_all] = build_tables(X, D, f_res, P_max, P_mean, u1_ss, u_max, ...
                                  sig_tot, strain, R_opt, V_sum, T_sim, ran, accepted, reason);
        save(out_file, 'T', 'T_all', 'B', 'C', 'seed');
    end
end
warning('on', 'PEH:patchWidth');

fprintf('\nSimulated %d designs in %.1f min: %d accepted, %d rejected or failed.\n', ...
        nnz(ran), toc(t0)/60, N_acc, nnz(ran) - N_acc);
if N_acc < N_samples
    warning('PEH:pool', ['Only %d of %d designs accepted. Increase pool_factor ' ...
            'or relax the stage-2 limits.'], N_acc, N_samples);
end

%% =========================================================================
%  6. SAVE RESULTS
%  =========================================================================
[T, T_all] = build_tables(X, D, f_res, P_max, P_mean, u1_ss, u_max, ...
                          sig_tot, strain, R_opt, V_sum, T_sim, ran, accepted, reason);
save(out_file, 'T', 'T_all', 'B', 'C', 'seed');
writetable(T, csv_file);
writetable(T_all, csv_all);
fprintf('Accepted designs saved to %s; all runs saved to %s.\n', csv_file, csv_all);

% Summary of rejection reasons
rej = T_all.reason(~T_all.accepted);
if ~isempty(rej)
    fprintf('Rejection reasons (a design can fail more than one limit):\n');
    tags = {'u/L', 'u_max', 'stress', 'strain', 'f_res', 'failed'};
    for j = 1:numel(tags)
        fprintf('  %-7s : %d\n', tags{j}, sum(contains(rej, tags{j})));
    end
end

%% =========================================================================
%  LOCAL FUNCTIONS
%  =========================================================================
function U = lhs_unit(N, d)
% Latin Hypercube design on [0,1)^d: one random point per stratum in each
% dimension, with strata randomly permuted between dimensions.
    U = zeros(N, d);
    for j = 1:d
        U(:, j) = (randperm(N)' - 1 + rand(N, 1)) / N;
    end
end

function D = derived_quantities(X, rho1, rho2, rho3, E3, g, ar1, ar2)
% Masses, beam stiffness and stage-1 constraint measures for each sample.
    a_m1 = X(:,3);  a_m2 = X(:,4);  w = X(:,5);  t = X(:,6);  L = X(:,7);

    D.m1   = rho1 * ar1 * a_m1.^3;                    % [kg]
    D.m2   = rho2 * ar2 * a_m2.^3;                    % [kg]  (0 if a_m2 = 0)
    D.m3   = rho3 * w .* t .* L;                      % [kg]

    I      = w .* t.^3 / 12;                          % [m^4]
    D.k_eq = 3 * E3 * I ./ L.^3 * 0.66;               % [N/m] (as in the model)
    M_max  = D.m1 + D.m2 + (33/140) * D.m3;           % heaviest lumped mass [kg]

    D.L_over_t   = L ./ t;
    D.w_over_L   = w ./ L;
    D.sag_over_L = (M_max * g ./ D.k_eq) ./ L;        % static tip sag / L
    D.sigma_stat = M_max * g .* L .* (t/2) ./ I;      % static root stress [Pa]
end

function [T, T_all] = build_tables(X, D, f_res, P_max, P_mean, u1_ss, u_max, ...
                                   sig_tot, strain, R_opt, V_sum, T_sim, ran, accepted, reason)
% All simulated runs (T_all) and accepted designs only (T).
    T_all = table((1:size(X,1))', X(:,1), X(:,2), X(:,3), X(:,4), X(:,5), X(:,6), X(:,7), ...
              D.m1, D.m2, D.m3, D.m2 ./ D.m1, D.k_eq, D.L_over_t, D.w_over_L, ...
              D.sag_over_L, D.sigma_stat/1e6, f_res, P_max, P_mean, u1_ss, u_max, ...
              u_max*1e-3 ./ X(:,7), sig_tot/1e6, strain*1e6, R_opt, V_sum, T_sim, ...
              accepted, reason, ...
              'VariableNames', {'run', 'n', 'k_N_per_m', 'a_m1_m', 'a_m2_m', 'a_m3_m', ...
              'b_m3_m', 'L_m', 'm1_kg', 'm2_kg', 'm3_kg', 'r2_m2_over_m1', ...
              'k_eq_N_per_m', 'L_over_t', 'w_over_L', 'sag_over_L', ...
              'sigma_static_MPa', 'f_res_Hz', 'P_max_ss_nW', 'P_mean_ss_nW', ...
              'u1_ss_mm', 'u_max_ss_mm', 'u_max_over_L', 'sigma_total_MPa', ...
              'strain_root_microstrain', 'R_opt_Ohm', 'V_sum_amp_V', 'T_sim_s', ...
              'accepted', 'reason'});
    T_all = T_all(ran, :);
    T     = T_all(T_all.accepted, :);
end
