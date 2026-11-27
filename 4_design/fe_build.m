function S = fe_build(p)
%FE_BUILD  Electromechanical beam FE model of the diatomic piezoelectric
%metastructure.
%
%   S = fe_build(p) assembles mass, stiffness and coupling matrices.  p is a
%   struct; any field left out takes the nominal value below.  Updated values
%   identified from the tests: kr = 817 N m/rad, k = 6521 N/m, ds = 0.0145 m,
%   z2 = 0.0258 m.
%
%   Plates: two-node Euler-Bernoulli (Hermite cubic) beam elements, DOFs
%   (w, phi) per node, consistent mass (Petyt 2010, ch. 3).  Root: rotational
%   spring kr, w = 0.  Tip masses: rigid bodies (mass, rotary inertia about
%   the centroid, centroid offset below the tip).  Coupling springs, force and
%   accelerometers act at a point ds below the tip: x = w_tip + ds*phi_tip.
%   MFC bimorph (parallel connection) on plate(s) p.patches over 0 <= z <= Lp:
%   composite EI and rhoA, and coupling vector
%       Theta = eta * 2 e31 bp hpc [phi(Lp) - phi(0)]
%   (Erturk & Inman 2011, ch. 3 and 5; De Marqui Junior et al. 2009).
%
%   Returns S with fields K, M (reduced, root translations removed), obs
%   (n x ndof attachment-point operator), Theta (npatch x ndof), Cp, k, and
%   bookkeeping (offs, nn, keep, z, blocks).

d = struct('n', 10, 'ne', 12, 'patches', 1, 'kr', 1e9, 'k', 6300, 'ds', 0.015, ...
    'eta', 1, 'L', 0.300, 'b', 0.050, 'h', 0.003, 'E', 200e9, 'rho', 7850, ...
    'm1', [0.075 0.050 0.030 2700], 'm2', [0.038 0.038 0.027 7850], 'z2', NaN, ...
    'Lp', 0.085, 'bp', 0.028, 'hp', 0.3e-3, 'Ep', 15.857e9, 'rho_p', 5440, ...
    'd31', -170e-12, 'Cp', 127e-9, 'kt_drive', 0);
if nargin < 1, p = struct(); end
f = fieldnames(p);
for i = 1:numel(f), d.(f{i}) = p.(f{i}); end
g = d;
if isnan(g.z2), g.z2 = g.m1(3) + g.m2(3) / 2; end

% ---- plate matrices (with and without patch)
[Kp0, Mp0, ~, z] = plate(g, false);
[Kp1, Mp1, th1] = plate(g, true);
nn = numel(z); nd = 2 * nn;
ndof = g.n * nd;
K = zeros(ndof); M = zeros(ndof);
offs = (0:g.n-1) * nd;                       % zero-based offsets
for i = 1:g.n
    s = offs(i) + (1:nd);
    if any(g.patches == i)
        K(s, s) = K(s, s) + Kp1; M(s, s) = M(s, s) + Mp1;
    else
        K(s, s) = K(s, s) + Kp0; M(s, s) = M(s, s) + Mp0;
    end
    K(offs(i) + 2, offs(i) + 2) = K(offs(i) + 2, offs(i) + 2) + g.kr;   % root rotational spring
end

% ---- rigid tip bodies
[mA, JA, cA] = blockp(g.m1); [mB, JB] = blockp(g.m2);
blocks = zeros(g.n, 3);
tip = offs + 2 * (nn - 1) + 1;               % w of the tip node (1-based)
for i = 1:g.n
    if mod(i, 2) == 0                        % heavy cell: Al + steel block
        mm = [mA mB]; JJ = [JA JB]; zz = [cA / 2, g.z2];
    else
        mm = mA; JJ = JA; zz = cA / 2;
    end
    m = sum(mm); dc = sum(mm .* zz) / m; J = sum(JJ + mm .* (zz - dc).^2);
    blocks(i, :) = [m J dc];
    T = zeros(2, ndof); T(1, tip(i)) = 1; T(1, tip(i) + 1) = dc; T(2, tip(i) + 1) = 1;
    M = M + T' * diag([m J]) * T;
end

% ---- coupling springs between attachment points
obs = zeros(g.n, ndof);
for i = 1:g.n
    obs(i, tip(i)) = 1; obs(i, tip(i) + 1) = g.ds;
end
for i = 1:g.n - 1
    dd = obs(i, :) - obs(i + 1, :);
    K = K + g.k * (dd' * dd);
end
K(tip(1) + 1, tip(1) + 1) = K(tip(1) + 1, tip(1) + 1) + g.kt_drive;

% ---- piezoelectric coupling
Theta = zeros(numel(g.patches), ndof);
for j = 1:numel(g.patches)
    i = g.patches(j);
    Theta(j, offs(i) + (1:nd)) = g.eta * th1(:)';
end

% ---- remove root translations
keep = setdiff(1:ndof, offs + 1);
S = struct('K', K(keep, keep), 'M', M(keep, keep), 'obs', obs(:, keep), ...
    'Theta', Theta(:, keep), 'Cp', g.Cp, 'k', g.k, 'n', g.n, 'offs', offs, ...
    'nn', nn, 'keep', keep, 'ndof_full', ndof, 'z', z, 'blocks', blocks, 'p', g);
end

% -------------------------------------------------------------------------
function [K, M, theta, z] = plate(g, has_patch)
EI_s = g.E * g.b * g.h^3 / 12;  rhoA_s = g.rho * g.b * g.h;
EI_p = EI_s + 2 * g.Ep * g.bp * (((g.h / 2 + g.hp)^3 - (g.h / 2)^3) / 3);
rhoA_p = rhoA_s + 2 * g.rho_p * g.bp * g.hp;
n_p = max(2, round(g.ne * g.Lp / g.L));
z = unique([linspace(0, g.Lp, n_p + 1), linspace(g.Lp, g.L, g.ne - n_p + 1)]);
nn = numel(z);
K = zeros(2 * nn); M = K; theta = zeros(2 * nn, 1);
e31 = g.d31 * g.Ep; hpc = (g.h + g.hp) / 2;
for e = 1:nn - 1
    le = z(e + 1) - z(e);
    covered = has_patch && z(e + 1) <= g.Lp + 1e-12;
    if covered, [ke, me] = beam_el(EI_p, rhoA_p, le); else, [ke, me] = beam_el(EI_s, rhoA_s, le); end
    idx = 2 * e - 1 + (0:3);
    K(idx, idx) = K(idx, idx) + ke; M(idx, idx) = M(idx, idx) + me;
    if covered
        theta(2 * e) = theta(2 * e) - 2 * e31 * g.bp * hpc;
        theta(2 * e + 2) = theta(2 * e + 2) + 2 * e31 * g.bp * hpc;
    end
end
end

function [k, m] = beam_el(EI, rhoA, l)
k = EI / l^3 * [12 6*l -12 6*l; 6*l 4*l^2 -6*l 2*l^2; -12 -6*l 12 -6*l; 6*l 2*l^2 -6*l 4*l^2];
m = rhoA * l / 420 * [156 22*l 54 -13*l; 22*l 4*l^2 13*l -3*l^2; 54 13*l 156 -22*l; -13*l -3*l^2 -22*l 4*l^2];
end

function [m, J, c] = blockp(dm)
m = prod(dm(1:3)) * dm(4); J = m * (dm(1)^2 + dm(3)^2) / 12; c = dm(3);
end
