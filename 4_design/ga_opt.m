function [xb, fb, nfev] = ga_opt(fun, lb, ub, X0, gens, pc, etaC, etaM)
%GA_OPT  Real-coded genetic algorithm for minimising fun(x) within the bounds
%lb, ub (no toolbox): binary tournament selection, simulated binary crossover
%(SBX), polynomial mutation and elitism (the best two designs are kept).
%This is the toolbox-free equivalent of MATLAB's ga (Global Optimization
%Toolbox), which run_wave_design uses instead when it is installed.
%   X0: initial population (rows), e.g. random points plus good seeds.
if nargin < 6, pc = 0.9; end
if nargin < 7, etaC = 15; end
if nargin < 8, etaM = 20; end
[np, nv] = size(X0); lb = lb(:)'; ub = ub(:)';
X = min(max(X0, lb), ub); f = zeros(np, 1);
for i = 1:np, f(i) = fun(X(i, :)); end
nfev = np; pm = 1 / nv;
for g = 1:gens
    [~, o] = sort(f); E = X(o(1:2), :); fE = f(o(1:2));
    Q = zeros(np - 2, nv);
    for i = 1:2:np - 2
        p1 = X(tourn(f), :); p2 = X(tourn(f), :);
        if rand < pc, [c1, c2] = sbx(p1, p2, lb, ub, etaC); else, c1 = p1; c2 = p2; end
        Q(i, :) = pmut(c1, lb, ub, etaM, pm);
        if i + 1 <= np - 2, Q(i + 1, :) = pmut(c2, lb, ub, etaM, pm); end
    end
    fQ = zeros(np - 2, 1);
    for i = 1:np - 2, fQ(i) = fun(Q(i, :)); end
    nfev = nfev + np - 2;
    X = [E; Q]; f = [fE; fQ];
end
[fb, i] = min(f); xb = X(i, :);
end

function i = tourn(f)
c = randi(numel(f), 1, 2);
if f(c(1)) <= f(c(2)), i = c(1); else, i = c(2); end
end

function [c1, c2] = sbx(p1, p2, lb, ub, eta)
u = rand(size(p1)); b = zeros(size(u));
b(u <= 0.5) = (2 * u(u <= 0.5)).^(1 / (eta + 1));
b(u > 0.5) = (1 ./ (2 * (1 - u(u > 0.5)))).^(1 / (eta + 1));
c1 = 0.5 * ((1 + b) .* p1 + (1 - b) .* p2); c2 = 0.5 * ((1 - b) .* p1 + (1 + b) .* p2);
s = rand(size(p1)) < 0.5; t = c1(s); c1(s) = c2(s); c2(s) = t;
c1 = min(max(c1, lb), ub); c2 = min(max(c2, lb), ub);
end

function y = pmut(x, lb, ub, eta, pm)
y = x;
for j = 1:numel(x)
    if rand < pm
        u = rand; d = ub(j) - lb(j);
        if u < 0.5, dq = (2 * u)^(1 / (eta + 1)) - 1; else, dq = 1 - (2 * (1 - u))^(1 / (eta + 1)); end
        y(j) = min(max(x(j) + dq * d, lb(j)), ub(j));
    end
end
end
