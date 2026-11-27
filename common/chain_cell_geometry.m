function g = chain_cell_geometry(x)
%CHAIN_CELL_GEOMETRY  Tip bodies of a design x = [n, k, a_m1, a_m2, a_m3, b_m3, L]
%with the proportions of the test structure (PEH_resonant_excitation_geom.m):
%   mass 1, aluminium block on every plate: height a_m1 (along the plate),
%     width b_m1 = (5/3) a_m1, length c_m1 = (75/30) a_m1 along the chain;
%   mass 2, steel block below it on every second plate: height a_m2,
%     b_m2 = c_m2 = (38/27) a_m2 (a_m2 = 0 removes it).
%   Springs at mid-height of mass 1 (ds = a_m1/2).
%   g.m1, g.m2: [x-length, width, height, rho] (fe_build format), g.z2: centroid
%   of mass 2 below the plate tip.
a1 = x(3); a2 = x(4);
g.m1 = [2.5 * a1, 5 / 3 * a1, a1, 2700];
g.m2 = [38 / 27 * a2, 38 / 27 * a2, a2, 7850];
g.z2 = a1 + a2 / 2; g.ds = a1 / 2;
end
