function [X, F, G] = pareto_ga(fun, lb, ub, pop, gens, intVars, seed, X0)
%PARETO_GA  Multi-objective genetic algorithm for the Pareto front: MATLAB's
%gamultiobj (a controlled elitist variant of NSGA-II) when the Global
%Optimization Toolbox is installed, otherwise nsga2.m (NSGA-II, no toolbox).
%   [F, G] = fun(x): objectives (minimised) and constraints g <= 0.
%Variables with lb == ub (e.g. a fixed chain length n) are held fixed.
%X0 (optional): designs (full rows x) placed in the initial population, e.g.
%the Stage 1 optima; the rest of the population is random.
if nargin < 8, X0 = []; end
if ~isempty(X0), X0 = min(max(X0, lb(:)'), ub(:)'); X0 = X0(1:min(pop, size(X0, 1)), :); end
if ~has_gatoolbox()
    [X, F, G] = nsga2(fun, lb, ub, pop, gens, intVars, seed, X0);
    return
end
rng(seed, 'twister');
fr = lb < ub; x0 = lb;
fullx = @(y) put(x0, fr, y);
obj = @(y) objpart(fun, fullx(y));
con = @(y) deal(conpart(fun, fullx(y)), []);
opts = optimoptions('gamultiobj', 'PopulationSize', pop, 'MaxGenerations', gens, 'Display', 'off');
if ~isempty(X0), opts = optimoptions(opts, 'InitialPopulationMatrix', X0(:, fr)); end
Y = gamultiobj(obj, nnz(fr), [], [], [], [], lb(fr), ub(fr), con, opts);
X = zeros(size(Y, 1), numel(lb)); F = []; G = [];
for i = 1:size(Y, 1)
    X(i, :) = fullx(Y(i, :)); [Fi, Gi] = fun(X(i, :)); F = [F; Fi]; G = [G; Gi]; %#ok<AGROW>
end
end

function x = put(x0, fr, y), x = x0; x(fr) = y; end
function F = objpart(fun, x), [F, ~] = fun(x); end
function G = conpart(fun, x), [~, G] = fun(x); end
