function [g, c] = design_limits(ch, x, h)
%DESIGN_LIMITS  Stress, strain, deflection and geometry limits of a design
%(after PEH_LHS_geometry_sampling.m), as normalised constraints g <= 0.
%   ch: chain_design model; x: design vector; h: harvest result (h.un: RMS
%   displacement of every resonator).  c returns the measures:
%   stage 1 (geometry): L/t >= 20, w/L <= 0.25, static gravity sag
%     M_max g / K <= 5 % of L (horizontal installation, conservative) and
%     static root stress M_max g L (t/2) / I <= 100 MPa, M_max = m1 + m2 +
%     (33/140) m_plate;
%   stage 2 (response): design peak displacements delta_i = gp x RMS
%     (gp = 20, from 300 s time-domain records), delta_max / L <= 5 %,
%     delta_max <= 10 mm, root stress sigma_st + E (t/2) |psi''(0)| delta_i
%     <= 150 MPa and strain at the MFC surface <= 500 microstrain.
gp = 20; grav = 9.81; E = 200e9; pz = mfc_params();
w = x(5); t = x(6); L = x(7);
I = w * t^3 / 12; mp = 7850 * w * t * L;
Mmax = ch.m_tip(2) + 33 / 140 * mp;
c.L_over_t = L / t; c.w_over_L = w / L;
c.sag_over_L = Mmax * grav / min(ch.Kg) / L;
c.sigma_st = Mmax * grav * L * (t / 2) / I;
d = gp * h.un(:);
c.delta_max = max(d); c.delta_over_L = c.delta_max / L;
c.sigma_tot = c.sigma_st + max(E * (t / 2) * ch.curv0(:) .* d);
c.eps_p = c.sigma_tot / E * (t / 2 + pz.hp) / (t / 2);
g = [1 - c.L_over_t / 20, c.w_over_L / 0.25 - 1, c.sag_over_L / 0.05 - 1, c.sigma_st / 100e6 - 1, ...
     c.delta_over_L / 0.05 - 1, c.delta_max / 10e-3 - 1, c.sigma_tot / 150e6 - 1, c.eps_p / 500e-6 - 1];
end
