function ch = chain_design(x, alpha, eta, zeta, patches)
%   alpha: stiffness factor of the simplified beam model (chain_resonator).
%CHAIN_DESIGN  Analytical model of a design x = [n, k, a_m1, a_m2, a_m3, b_m3, L]:
%   n resonators; coupling springs k (N/m); tip masses of chain_cell_geometry
%   (aluminium block of height a_m1 on every plate, steel block of height a_m2
%   below it on every second plate); steel plates of width a_m3, thickness
%   b_m3 and length L (m).  patches = 'all' (default): an MFC pair with its own
%   load on every beam; 'first': on beam 1 only (as tested).
%   ch.mass: total weight (kg) of plates, tip masses and MFCs; ch.curv0: root
%   curvature of each resonator per unit attachment-point displacement (1/m);
%   ch.m_tip: tip mass of the light and heavy resonators (kg).
if nargin < 4 || isempty(zeta), zeta = 0.003; end
if nargin < 5 || isempty(patches), patches = 'all'; end
allp = strcmp(patches, 'all');
n = round(x(1)); k = x(2); b = x(5); h = x(6); L = x(7);
g = chain_cell_geometry(x);
A = chain_block(g.m1(1), g.m1(2), g.m1(3), g.m1(4), g.m1(3) / 2);
if x(4) > 0, B = [A; chain_block(g.m2(1), g.m2(2), g.m2(3), g.m2(4), g.z2)]; else, B = A; end
pl = chain_resonator(L, b, h, A, alpha, g.ds, true, eta);
ph = chain_resonator(L, b, h, B, alpha, g.ds, true, eta);
rl = chain_resonator(L, b, h, A, alpha, g.ds);
rh = chain_resonator(L, b, h, B, alpha, g.ds);
m = zeros(n, 1); kq = zeros(n, 1); th = zeros(n, 1); c0 = zeros(n, 1); mass = 0;
for i = 1:n
    heavy = mod(i, 2) == 0;
    if allp || i == 1
        if heavy, r = ph; else, r = pl; end
    else
        if heavy, r = rh; else, r = rl; end
    end
    m(i) = r.m; kq(i) = r.k; th(i) = r.theta; c0(i) = abs(r.ddpsi0); mass = mass + r.mass;
end
pz = mfc_params();
ch = chain_build(m, kq, k, th, pz.Cp, zeta);
ch.mass = mass + nnz(th) * 2 * pz.rho_p * pz.L_total * pz.b_total * pz.hp;
ch.curv0 = c0; ch.Kg = kq; ch.m_tip = [A(1), sum(B(:, 1))]; ch.geom = g;
end
