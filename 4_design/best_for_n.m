function [row, yb] = best_for_n(n, seeds, lb, ub, kr, eta, ZD, w, U_REF, gens)
%BEST_FOR_N  Largest power P*(n) of a chain of n resonators with the RMS
%displacement of the impact face not above U_REF (mm) and all design limits.
%Genetic algorithm over the six continuous variables (population 48, seeded
%with the rows of seeds and with the same rows without the steel block): MATLAB's ga when the Global Optimization Toolbox is
%installed, otherwise ga_opt.m (no toolbox), followed by a Nelder-Mead
%refinement (fminsearch) of the best design in scaled variables.
%row = [x, P (nW), delta_1 (mm), root stress (MPa), MFC strain (ue), mass (kg)].
cost = @(y) bn_cost([n y], kr, eta, ZD, w, U_REF);
X0 = lb(2:7) + rand(48, 6) .* (ub(2:7) - lb(2:7));
% seeds: each seed design and the same design without the steel block (a_m2 = 0)
if ~isempty(seeds)
    s0 = seeds; s0(:, 3) = lb(4); S = reshape([seeds, s0]', 6, [])';
    k = min(24, size(S, 1)); X0(1:k, :) = S(1:k, :);
end
if has_gatoolbox()
    opts = optimoptions('ga', 'PopulationSize', 48, 'MaxGenerations', gens, ...
                        'InitialPopulationMatrix', X0, 'EliteCount', 2, 'Display', 'off');
    yb = ga(cost, 6, [], [], [], [], lb(2:7), ub(2:7), [], opts);
else
    yb = ga_opt(cost, lb(2:7), ub(2:7), X0, gens);
end
l = lb(2:7); u = ub(2:7); sc = u - l;
cz = @(z) cost(min(max(l + z .* sc, l), u));
z = fminsearch(cz, (yb - l) ./ sc, optimset('MaxFunEvals', 600, 'MaxIter', 600, 'TolX', 1e-4, 'TolFun', 1e-6));
yb = min(max(l + z .* sc, l), u);
global CHAIN_GRID_FAST
fast = CHAIN_GRID_FAST; CHAIN_GRID_FAST = false;
[~, ~, d] = design_objectives([n yb], kr, eta, ZD, w);
CHAIN_GRID_FAST = fast;
row = [n, yb, d.P * 1e9, d.u1 * 1e3, d.lim.sigma_tot / 1e6, d.lim.eps_p * 1e6, d.mass];
end
