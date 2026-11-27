function [X, F, G, A] = nsga2(fun, lb, ub, pop, gens, intVars, seed, X0)
%NSGA2  Constrained multi-objective genetic algorithm (Deb et al. 2002) with
%SBX crossover, polynomial mutation and constrained domination; no toolbox.
%   [F, G] = fun(x): objective row vector (all minimised) and constraint
%   g <= 0.  intVars: logical mask of integer variables (rounded).
%   Returns the final non-dominated set (X, F, G) and the archive A of all
%   evaluated designs [x, F, G].
if nargin < 6 || isempty(intVars), intVars = false(size(lb)); end
if nargin >= 7, rng(seed, 'twister'); end
nv = numel(lb); lb = lb(:)'; ub = ub(:)';
P = lb + rand(pop, nv) .* (ub - lb);
if nargin >= 8 && ~isempty(X0)        % designs given for the initial population
    k = min(pop, size(X0, 1)); P(1:k, :) = min(max(X0(1:k, :), lb), ub);
end
P(:, intVars) = round(P(:, intVars));
[FP, GP] = evalpop(fun, P); A = [P, FP, GP];
for g = 1:gens
    [rk, cd] = rank_crowd(FP, GP);
    Q = zeros(pop, nv);
    for i = 1:2:pop
        p1 = P(tourn(rk, cd), :); p2 = P(tourn(rk, cd), :);
        [c1, c2] = sbx(p1, p2, lb, ub, 15);
        Q(i, :) = pmut(c1, lb, ub, 20); if i + 1 <= pop, Q(i + 1, :) = pmut(c2, lb, ub, 20); end
    end
    Q(:, intVars) = round(Q(:, intVars));
    [FQ, GQ] = evalpop(fun, Q); A = [A; Q, FQ, GQ]; %#ok<AGROW>
    R = [P; Q]; FR = [FP; FQ]; GR = [GP; GQ];
    [rk, cd] = rank_crowd(FR, GR);
    [~, o] = sortrows([rk, -cd]); o = o(1:pop);
    P = R(o, :); FP = FR(o, :); GP = GR(o, :);
end
[rk, ~] = rank_crowd(FP, GP);
X = P(rk == 1, :); F = FP(rk == 1, :); G = GP(rk == 1, :);
end

function [F, G] = evalpop(fun, P)
[f1, g1] = fun(P(1, :)); F = zeros(size(P, 1), numel(f1)); G = zeros(size(P, 1), numel(g1));
F(1, :) = f1; G(1, :) = g1;
for i = 2:size(P, 1), [F(i, :), G(i, :)] = fun(P(i, :)); end
end

function [rk, cd] = rank_crowd(F, G)
n = size(F, 1); viol = sum(max(G, 0), 2);
dom = false(n);
for i = 1:n
    for j = 1:n
        if i == j, continue; end
        if viol(i) < viol(j)
            dom(i, j) = viol(j) > 0;
        elseif viol(i) == 0 && viol(j) == 0
            dom(i, j) = all(F(i, :) <= F(j, :)) && any(F(i, :) < F(j, :));
        elseif viol(i) > 0 && viol(i) == viol(j)
            dom(i, j) = false;
        end
    end
end
rk = zeros(n, 1); cnt = sum(dom, 1)'; front = find(cnt == 0); r = 1; left = true(n, 1);
while ~isempty(front)
    rk(front) = r; left(front) = false;
    cnt = cnt - sum(dom(front, :), 1)';
    cnt(~left) = Inf; front = find(cnt == 0); r = r + 1;
end
cd = zeros(n, 1);
for r = unique(rk)'
    idx = find(rk == r);
    if numel(idx) <= 2, cd(idx) = Inf; continue; end
    for m = 1:size(F, 2)
        [v, o] = sort(F(idx, m)); rng = v(end) - v(1) + eps;
        cd(idx(o([1 end]))) = Inf;
        cd(idx(o(2:end - 1))) = cd(idx(o(2:end - 1))) + (v(3:end) - v(1:end - 2)) / rng;
    end
end
end

function i = tourn(rk, cd)
a = randi(numel(rk)); b = randi(numel(rk));
if rk(a) < rk(b) || (rk(a) == rk(b) && cd(a) > cd(b)), i = a; else, i = b; end
end

function [c1, c2] = sbx(p1, p2, lb, ub, eta)
u = rand(size(p1)); b = zeros(size(u));
b(u <= 0.5) = (2 * u(u <= 0.5)).^(1 / (eta + 1));
b(u > 0.5) = (1 ./ (2 * (1 - u(u > 0.5)))).^(1 / (eta + 1));
sw = rand(size(p1)) < 0.5;                        % exchange half of the variables
c1 = 0.5 * ((1 + b) .* p1 + (1 - b) .* p2); c2 = 0.5 * ((1 - b) .* p1 + (1 + b) .* p2);
t = c1(sw); c1(sw) = c2(sw); c2(sw) = t;
c1 = min(max(c1, lb), ub); c2 = min(max(c2, lb), ub);
end

function c = pmut(c, lb, ub, eta)
pm = 1 / numel(c);
for j = 1:numel(c)
    if rand < pm
        u = rand; d = ub(j) - lb(j);
        if u < 0.5, dq = (2 * u)^(1 / (eta + 1)) - 1; else, dq = 1 - (2 * (1 - u))^(1 / (eta + 1)); end
        c(j) = min(max(c(j) + dq * d, lb(j)), ub(j));
    end
end
end
