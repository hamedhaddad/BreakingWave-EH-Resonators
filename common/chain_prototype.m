function ch = chain_prototype(alpha, k, ds, eta, n, zeta, z2, patch, patches)
%   alpha: stiffness factor of the simplified beam model (chain_resonator).
%CHAIN_PROTOTYPE  Analytical model of the test structure: 300x50x3 mm steel
%plates, Al block 75x50x30 mm on every plate, steel block 38x38x27 mm below
%it on every second plate; MFC pair on beam 1 (patches = 'first', as tested),
%on every beam (patches = 'all'), or none (patch = false).
if nargin < 3 || isempty(ds), ds = 0.015; end
if nargin < 4 || isempty(eta), eta = 1; end
if nargin < 5 || isempty(n), n = 10; end
if nargin < 6 || isempty(zeta), zeta = 0.003; end
if nargin < 7 || isempty(z2), z2 = 0.030 + 0.027 / 2; end
if nargin < 8 || isempty(patch), patch = true; end
if nargin < 9 || isempty(patches), patches = 'first'; end
A = chain_block(0.075, 0.050, 0.030, 2700, 0.015);
B = chain_block(0.038, 0.038, 0.027, 7850, z2);
m = zeros(n, 1); kq = zeros(n, 1); th = zeros(n, 1); mass = 0;
for i = 1:n
    if mod(i, 2) == 0, bl = [A; B]; else, bl = A; end
    r = chain_resonator(0.300, 0.050, 0.003, bl, alpha, ds, patch && (i == 1 || strcmp(patches, 'all')), eta);
    m(i) = r.m; kq(i) = r.k; th(i) = r.theta; mass = mass + r.mass;
end
pz = mfc_params();
ch = chain_build(m, kq, k, th, pz.Cp, zeta);
ch.mass = mass + nnz(th) * 2 * pz.rho_p * pz.L_total * pz.b_total * pz.hp;
end
