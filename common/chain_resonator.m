function r = chain_resonator(L, b, h, blocks, alpha, ds, patch, eta)
%CHAIN_RESONATOR  Simplified equivalent resonator of one plate + tip blocks:
%a cantilever in its first bending mode, as in PEH_resonant_excitation_geom.m.
%   K_eq  = alpha / int_0^L (L - z)^2 / EI(z) dz   (= alpha 3 EI / L^3, uniform plate)
%   m_eq  = sum of the tip blocks + 33/140 m_plate
%   theta = eta 2 e31 b_p h_pc psi'(L_p),   psi(z) = (3 L z^2 - z^3) / (2 L^3)
%   blocks: rows [m, J, zc] of the tip blocks (only m is used); alpha: stiffness
%   factor tuned on the measured frequencies (1 = ideal clamp); ds: unused
%   (kept for compatibility); patch: true if the beam carries an MFC pair,
%   whose composite EI is used over its length; eta: piezoelectric efficiency.
%   Root curvature per unit tip displacement: 3 / L^2.
if nargin < 5 || isempty(alpha), alpha = 1; end
if nargin < 7 || isempty(patch), patch = false; end
if nargin < 8 || isempty(eta), eta = 1; end
pz = mfc_params(); E = 200e9; rho = 7850;
EIs = E * b * h^3 / 12;
if patch
    Lp = min(pz.Lp, L);
    EIc = EIs + 2 * pz.Ep * pz.bp * (((h / 2 + pz.hp)^3 - (h / 2)^3) / 3);
    flex = (L^3 - (L - Lp)^3) / 3 / EIc + (L - Lp)^3 / 3 / EIs;
else
    flex = L^3 / 3 / EIs;
end
keq = alpha / flex;
mplate = rho * b * h * L;
meq = 33 / 140 * mplate + sum(blocks(:, 1));
mass = mplate + sum(blocks(:, 1));
theta = 0;
if patch
    e31 = pz.d31 * pz.Ep; hpc = (h + pz.hp) / 2;
    theta = abs(eta * 2 * e31 * pz.bp * hpc * 3 * Lp * (2 * L - Lp) / (2 * L^3));
end
z = linspace(0, L, 101)'; psi = (3 * L * z.^2 - z.^3) / (2 * L^3);
r = struct('m', meq, 'k', keq, 'theta', theta, 'mass', mass, 'z', z, 'psi', psi, 'ddpsi0', 3 / L^2);
end
