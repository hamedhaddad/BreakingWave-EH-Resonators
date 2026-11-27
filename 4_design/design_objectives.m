function [F, G, d] = design_objectives(x, alpha, eta, zeta, w)
%DESIGN_OBJECTIVES  Objectives and constraints of a design
%x = [n, k, a_m1, a_m2, a_m3, b_m3, L] under the breaking-wave load, for nsga2.
%   The impacts act on the wall (impact plate) in front of mass 1, whose area
%   does not change with the design: the mean peak force w.A_mean (10 N) is the
%   same for every design.
%   F = [-P (nW), delta_1 (mm)] (minimised): P mean power of all bimorphs at
%   the matched load R = 1/(w_1 Cp), delta_1 RMS displacement of the impact face.
%   G (<= 0): f_n / f_loc <= 0.5, f_n <= f_max = 100 Hz (all global modes inside the
%   integration range of the power and displacement) and the limits of design_limits.m.
%   d returns all intermediate quantities (power, displacements, limits, total
%   mass of beams, tip blocks and MFCs).
%   alpha: stiffness factor of the simplified beam model (chain_resonator);
%   f_loc is computed for a rigid clamp.
if nargin < 5 || isempty(w), w = wave_params(); end
global DESIGN_EVALS
if ~isempty(DESIGN_EVALS), DESIGN_EVALS = DESIGN_EVALS + 1; end   % evaluation counter (run_wave_design.m)
x(1) = round(x(1));
g = chain_cell_geometry(x);
ch = chain_design(x, alpha, eta, zeta);
R = 1 / (2 * pi * ch.fn(1) * ch.Cp);
h = harvest(ch, R, w);
p = struct('kr', 1e9, 'ds', g.ds, 'L', x(7), 'b', x(5), 'h', x(6), 'm1', g.m1, 'm2', g.m2, 'z2', g.z2);
fl = fe_local_mode(p);
[gl, c] = design_limits(ch, x, h);
G = [ch.fn(end) / fl / 0.5 - 1, ch.fn(end) / 100 - 1, gl];   % validity, highest global mode below f_max = 100 Hz, limits
d = struct('A_mean', w.A_mean, 'mass', ch.mass, 'P', h.P, 'u1', h.u1, 'f1', ch.fn(1), 'fn', ch.fn(end), ...
           'floc', fl, 'R', R, 'Vrms', h.Vrms, 'lim', c, 'G', G);
d.Pbeam = h.Pbeam(:) * 1e9;       % power of each bimorph (nW)
F = [-h.P * 1e9, h.u1 * 1e3];
end
