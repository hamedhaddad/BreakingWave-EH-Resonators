% RUN_WAVE_DESIGN  Two-stage design for breaking-wave excitation (Section 7).
% The impacts act on the impact plate in front of mass 1, whose area is the
% same for every design, so the mean peak force (10 N) does not depend on the
% design variables.  Design variables x = [n, k, a_m1, a_m2, a_m3, b_m3, L]
% (design_bounds.m; tip-mass proportions of chain_cell_geometry.m); every beam
% carries an MFC pair with its own load.  Constraints: validity of the
% simplified model, f_n/f_loc <= 0.5, and the stress, strain, deflection and
% geometry limits of design_limits.m (after PEH_LHS_geometry_sampling.m).
% Stage 1, number of resonators: for each n in n_list (1 to 100), the largest
% power P*(n) with delta_1 not above that of the test geometry and all limits
% (genetic algorithm, best_for_n.m, seeded with the optima of the other n and
% with the same designs without the steel block; a second sweep over n, seeded
% with all optima of the first sweep, keeps the better optimum),
% and the total mass M(n) of its beams, tip blocks and MFCs.  With
% p(n) = (P*(n) - P*(1)) / (P*(n_max) - P*(1)) and m(n) = (M(n) - M(1)) /
% (M(n_max) - M(1)), the selected length n_opt is closest to the ideal point
% (p, m) = (1, 0): full power without added mass.  D* = optimum P*(n_opt).
% Stage 2, multi-objective design at n = n_opt: maximum mean power P of all
% bimorphs and minimum RMS displacement delta_1 of the impact face (DOF 1),
% multi-objective genetic algorithm (pareto_ga.m: gamultiobj, or nsga2.m
% without the toolbox) on the analytical model, with the Stage 1 optima (D*
% first) in the initial population; selected designs are re-evaluated on the
% full grid. Set reuse_stage1 = true to read Stage 1 from design_results.mat.
% Computing time: wall-clock time (tic/toc) and CPU time (cputime) of each
% chain length of Stage 1, of Stage 1, Stage 2 and the whole run, and the number
% of evaluations of design_objectives.m; printed, saved in design_results.mat
% (structure CT) and written to computing_time.txt.
% Searches use a coarser resonance grid (global CHAIN_GRID_FAST, chain_grid.m).
% Outputs: stage1_number_of_resonators.csv (P*(n), mass, r_P, r_M),
% deterministic_optimum.csv (D*), pareto_designs.csv and selected_designs.csv
% (design variables, P, delta_1, peak root stress, MFC strain and mass).
% kr below holds the stiffness factor alpha of the simplified beam model
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'common'));
tp = fullfile(here, '..', '3_experiments_and_model', 'output', 'tuned_parameters.mat');
if exist(tp, 'file'), load(tp, 'ALPHA', 'ETA', 'KC'); kr = ALPHA; eta = ETA; K_REF = KC;
else, kr = 0.6536; eta = 0.03877; K_REF = 6384.6; end   % tuned values of the test structure (Section 5)
if ~exist('pop', 'var'), pop = 100; end
if ~exist('gens', 'var'), gens = 120; end
if ~exist('ga_gens', 'var'), ga_gens = 50; end
if ~exist('mono', 'var'), mono = false; end
if ~exist('n_list', 'var'), n_list = [1 2 3 4 5 7 10 15 20 25 30 40 50 60 70 85 100]; end
global CHAIN_GRID_FAST DESIGN_EVALS
DESIGN_EVALS = 0; t_all = tic; c_all = cputime;
ZD = 0.003; w = wave_params();
[lb, ub] = design_bounds();
if exist('mono', 'var') && mono, lb(4) = 0; ub(4) = 1e-9; end   % equal masses: no steel block (a_m2 = 0)
fun = @(x) design_objectives(x, kr, eta, ZD, w);
% reference: the test geometry with an MFC pair on every beam
x_test = [10, K_REF, 0.030, 0.027, 0.050, 0.003, 0.300];
[~, G_REF, dr] = fun(x_test);
P_REF = dr.P * 1e9; U_REF = dr.u1 * 1e3;
fprintf('test geometry: P = %.2f nW, RMS x1 = %.3f mm, root stress %.0f MPa, MFC strain %.0f ue\n', ...
        P_REF, U_REF, dr.lim.sigma_tot / 1e6, dr.lim.eps_p * 1e6);
names = {'n', 'k_N_per_m', 'a_m1_m', 'a_m2_m', 'a_m3_m', 'b_m3_m', 'L_m', 'P_nW', 'delta1_rms_mm', ...
         'sigma_root_MPa', 'strain_MFC_ue', 'mass_kg'};
% ---- stage 1: number of resonators
CHAIN_GRID_FAST = true; rng(5, 'twister'); BN = []; seeds = [];
best_n = @(n, seeds) best_for_n(n, seeds, lb, ub, kr, eta, ZD, w, U_REF, ga_gens);
t1 = tic; c1 = cputime; e1 = DESIGN_EVALS;
if ~exist('reuse_stage1', 'var'), reuse_stage1 = false; end   % true: Stage 1 read from design_results.mat
if reuse_stage1
    S1 = load('design_results.mat', 'BN', 'CT'); BN = S1.BN; T_n = S1.CT.per_n;
    tgain = S1.CT.stage1_wall_s; cgain = S1.CT.stage1_cpu_s; egain = S1.CT.stage1_evals;
    DESIGN_EVALS = DESIGN_EVALS + egain;
    fprintf('Stage 1 read from design_results.mat (%d chain lengths)\n', size(BN, 1));
else
T_n = zeros(numel(n_list), 4);          % n, wall-clock time (s), CPU time (s), evaluations
for j = 1:numel(n_list)
    n = n_list(j); tn = tic; cn = cputime; en = DESIGN_EVALS;
    [row, yb] = best_n(n, seeds); BN = [BN; row]; seeds = [yb; seeds]; %#ok<AGROW>
    T_n(j, :) = [n, toc(tn), cputime - cn, DESIGN_EVALS - en];
    fprintf('n = %3d: P* = %7.2f nW with RMS x1 = %.3f mm (%.1f s, CPU %.1f s, %d evaluations)\n', n, row(8), row(9), T_n(j, 2:4));
end
% second sweep: every n again, seeded with the optima of all chain lengths from
% the first sweep (own optimum first); the better of the two optima is kept
Y1 = BN(:, 2:7);
for j = 1:numel(n_list)
    n = n_list(j); tn = tic; cn = cputime; en = DESIGN_EVALS;
    row = best_n(n, Y1([j, setdiff(1:size(Y1, 1), j)], :));
    T_n(j, 2:4) = T_n(j, 2:4) + [toc(tn), cputime - cn, DESIGN_EVALS - en];
    p1 = BN(j, 8); if row(8) > p1, BN(j, :) = row; end
    fprintf('n = %3d (second sweep): P* = %7.2f nW (first sweep %7.2f nW) with RMS x1 = %.3f mm\n', n, BN(j, 8), p1, BN(j, 9));
end
tgain = toc(t1); cgain = cputime - c1; egain = DESIGN_EVALS - e1;
end
% final sweep (full problem only): every n again, seeded with its own optimum, the
% optimum of the same n without the steel block (stage1_without_steel_block.csv,
% from a run with mono = true) and the optima of the other n of both runs
if ~exist('final_sweep', 'var'), final_sweep = true; end   % false: skip it (e.g. Stage 2 only with reuse_stage1)
if final_sweep && ~mono && exist('stage1_without_steel_block.csv', 'file')
    t3 = tic; c3 = cputime; e3 = DESIGN_EVALS;
    YM = readmatrix('stage1_without_steel_block.csv'); YM = YM(:, 1:8);
    for j = 1:numel(n_list)
        n = n_list(j); im = find(YM(:, 1) == n, 1); tn = tic; cn = cputime; en = DESIGN_EVALS;
        oth = setdiff(1:size(BN, 1), j); othm = setdiff(1:size(YM, 1), im);
        row = best_n(n, [BN(j, 2:7); YM(im, 2:7); BN(oth, 2:7); YM(othm, 2:7)]);
        T_n(j, 2:4) = T_n(j, 2:4) + [toc(tn), cputime - cn, DESIGN_EVALS - en];
        p1 = BN(j, 8); if row(8) > p1, BN(j, :) = row; end
        fprintf('n = %3d (final sweep): P* = %7.2f nW (before %7.2f nW, without steel block %7.2f nW)\n', n, BN(j, 8), p1, YM(im, 8));
    end
    tgain = tgain + toc(t3); cgain = cgain + cputime - c3; egain = egain + DESIGN_EVALS - e3;
end
P1 = BN(1, 8); P_INF = BN(end, 8); MS = BN(:, 12);
pn = (BN(:, 8) - P1) / (P_INF - P1); mn = (MS - MS(1)) / (MS(end) - MS(1));
dU = sqrt((1 - pn).^2 + mn.^2);                     % distance to the ideal point
[~, ik] = min(dU); n_opt = BN(ik, 1);
x_dstar = BN(ik, 1:7);
fprintf('P*(1) = %.1f nW, P*(%d) = %.1f nW; selected n_opt = %d: P* = %.1f nW (%.0f %% of P*(%d)) with %.1f kg (%.0f %% of the mass) (%.0f s)\n', ...
        P1, BN(end, 1), P_INF, n_opt, BN(ik, 8), 100 * BN(ik, 8) / P_INF, BN(end, 1), MS(ik), 100 * MS(ik) / MS(end), tgain);
fid = fopen('stage1_number_of_resonators.csv', 'w'); fprintf(fid, '%s,', names{:});
fprintf(fid, 'r_P,r_M,distance_to_ideal\n');
fprintf(fid, [repmat('%.6g,', 1, 14) '%.6g\n'], [BN, pn, mn, dU]'); fclose(fid);
fid = fopen('deterministic_optimum.csv', 'w'); fprintf(fid, '%s,', names{1:6}); fprintf(fid, '%s\n', names{7});
fprintf(fid, [repmat('%.6g,', 1, 6) '%.6g\n'], x_dstar); fclose(fid);
% ---- stage 2: multi-objective design at n = n_opt
lbn = lb; ubn = ub; lbn(1) = n_opt; ubn(1) = n_opt;
t2 = tic; c2 = cputime; e2 = DESIGN_EVALS;
% initial population: D* first, then the Stage 1 optima of the other chain lengths
% (their geometry at n = n_opt); the rest of the population is random
X0 = BN([ik, setdiff(1:size(BN, 1), ik)], 1:7); X0(:, 1) = n_opt;
[X, F, G] = pareto_ga(fun, lbn, ubn, pop, gens, logical([1 0 0 0 0 0 0]), 1, X0);
topt = toc(t2); copt = cputime - c2; eopt = DESIGN_EVALS - e2;
CHAIN_GRID_FAST = false;
ok = all(G <= 0, 2); X = X(ok, :);
% archive: the initial designs (D* and the Stage 1 optima at n_opt) that satisfy all
% limits on the full grid are added, and only the non-dominated designs are kept
for i = 1:size(X0, 1)
    [~, Gi] = fun(X0(i, :)); if all(Gi <= 0), X = [X; X0(i, :)]; end %#ok<AGROW>
end
P = zeros(size(X, 1), 1); U = P; S = P; Ep = P; Dm = P; Ms = P;
for i = 1:size(X, 1)
    [Fi, ~, d] = fun(X(i, :)); P(i) = -Fi(1); U(i) = Fi(2); S(i) = d.lim.sigma_tot / 1e6; Ep(i) = d.lim.eps_p * 1e6;
    Dm(i) = d.lim.delta_max * 1e3; Ms(i) = d.mass;
end
nd = true(size(P));
for i = 1:numel(P), nd(i) = ~any((P >= P(i) & U <= U(i)) & (P > P(i) | U < U(i))); end
[~, iu] = unique(round([P U], 6), 'rows', 'stable'); keep = false(size(P)); keep(iu) = true; nd = nd & keep;
X = X(nd, :); P = P(nd); U = U(nd); S = S(nd); Ep = Ep(nd); Dm = Dm(nd); Ms = Ms(nd);
fprintf('GA at n = %d: %.0f s, %d Pareto designs\n', n_opt, topt, size(X, 1));
fid = fopen('pareto_designs.csv', 'w'); fprintf(fid, '%s,', names{1:end - 1}); fprintf(fid, '%s\n', names{end});
fprintf(fid, [repmat('%.6g,', 1, 11) '%.6g\n'], [X, P, U, S, Ep, Ms]'); fclose(fid);
% selected designs
nrm = @(v) (v - min(v)) / (max(v) - min(v) + eps);
PR = 100 * (nrm(log(P)) + (1 - nrm(log(U)))) / 2;
[~, i1] = max(P); [~, i2] = min(U); [~, i3] = max(PR);
idx = [i1 i2 i3]; lab = {'D1 max power', 'D2 min displacement', 'D3 balanced (PR)'};
fid = fopen('selected_designs.csv', 'w');
fprintf(fid, 'design,%s\n', strjoin(names, ','));
fprintf('%-22s %3s %8s %7s %7s %7s %7s %7s | %9s %8s %7s %6s | %s\n', 'design', 'n', 'k', 'a_m1', 'a_m2', 'a_m3', 'b_m3', 'L', ...
        'P (nW)', 'd1 (mm)', 'sig MPa', 'eps ue', 'mass kg');
for j = 1:numel(idx)
    x = X(idx(j), :);
    [~, ~, d] = fun(x); g = chain_cell_geometry(x);
    fprintf('%-22s %3d %8.0f %7.4f %7.4f %7.4f %7.4f %7.4f | %9.2f %8.3f %7.0f %6.0f | %.2f\n', lab{j}, x(1), x(2), x(3:7), ...
            d.P * 1e9, d.u1 * 1e3, d.lim.sigma_tot / 1e6, d.lim.eps_p * 1e6, d.mass);
    fprintf(fid, '%s,%s\n', lab{j}, strjoin(arrayfun(@(v) sprintf('%.6g', v), [x, d.P * 1e9, d.u1 * 1e3, d.lim.sigma_tot / 1e6, d.lim.eps_p * 1e6, d.mass], 'UniformOutput', false), ','));
end
fclose(fid);
% results for the figures (fig_design.m): design_results.mat (design_results_equal_masses.mat)
front_X = X; front_P = P; front_U = U; front_S = S; front_Ep = Ep; front_dmax = Dm; front_M = Ms; sel = idx;
ref_P = P_REF; ref_u1 = U_REF; P_inf = P_INF;
lim_eps = 500; lim_sig = 150; lim_dmax = 10;   % limits of design_limits.m (ue, MPa, mm)
% computing time
ttot = toc(t_all); ctot = cputime - c_all;
if reuse_stage1, ttot = ttot + tgain; ctot = ctot + cgain; end   % include the time of the saved Stage 1
CT = struct('stage1_wall_s', tgain, 'stage1_cpu_s', cgain, 'stage1_evals', egain, 'per_n', T_n, ...
            'stage2_wall_s', topt, 'stage2_cpu_s', copt, 'stage2_evals', eopt, ...
            'total_wall_s', ttot, 'total_cpu_s', ctot, 'total_evals', DESIGN_EVALS, ...
            'computer', computer, 'threads', maxNumCompThreads, 'matlab_version', version);
txt = {sprintf('System: %s, %d computational threads, MATLAB %s', CT.computer, CT.threads, CT.matlab_version), ...
       sprintf('Stage 1 (%d chain lengths): wall-clock %.1f s, CPU %.1f s, %d evaluations (%.2f ms per evaluation)', ...
               numel(n_list), tgain, cgain, egain, 1e3 * tgain / max(egain, 1)), ...
       sprintf('Stage 2 (n = %d, population %d, %d generations): wall-clock %.1f s, CPU %.1f s, %d evaluations (%.2f ms per evaluation)', ...
               n_opt, pop, gens, topt, copt, eopt, 1e3 * topt / max(eopt, 1)), ...
       sprintf('Total: wall-clock %.1f s (%.1f min), CPU %.1f s, %d evaluations', ttot, ttot / 60, ctot, DESIGN_EVALS)};
fprintf('\nComputing time\n'); fprintf('%s\n', txt{:});
fid = fopen('computing_time.txt', 'w'); fprintf(fid, '%s\n', txt{:});
fprintf(fid, '\nStage 1, each chain length:\nn, wall-clock (s), CPU (s), evaluations\n'); fprintf(fid, '%d, %.2f, %.2f, %d\n', T_n'); fclose(fid);
resname = 'design_results'; if mono, resname = 'design_results_equal_masses'; end
save([resname '.mat'], 'front_X', 'front_P', 'front_U', 'front_S', 'front_Ep', 'front_dmax', 'front_M', ...
     'sel', 'ref_P', 'ref_u1', 'BN', 'P1', 'P_inf', 'n_opt', 'lim_eps', 'lim_sig', ...
     'lim_dmax', 'lb', 'ub', 'CT');
if can_plot()
    figure; scatter(U, P, 12, Ep / 500, 'filled'); set(gca, 'XScale', 'log', 'YScale', 'log', 'TickLabelInterpreter', 'latex');
    xlabel('RMS displacement of the impact face $\delta_{x_1}$ (mm)', 'Interpreter', 'latex'); ylabel('$\bar P$ (nW)', 'Interpreter', 'latex');
    c = colorbar; set(c, 'TickLabelInterpreter', 'latex'); ylabel(c, '$\varepsilon_p$ / limit', 'Interpreter', 'latex');
    figure; plot(MS, BN(:, 8), 'o-'); hold on; plot(MS(ik), BN(ik, 8), 's'); set(gca, 'TickLabelInterpreter', 'latex');
    xlabel('total mass $M_{\mathrm{tot}}$ (kg)', 'Interpreter', 'latex'); ylabel('$\bar P^*(n)$ (nW)', 'Interpreter', 'latex');
end
