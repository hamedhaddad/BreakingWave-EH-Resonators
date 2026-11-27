function [lb, ub, names] = design_bounds()
%DESIGN_BOUNDS  Bounds of the design variables x = [n, k, a_m1, a_m2, a_m3, b_m3, L]
%(as PEH_LHS_geometry_sampling.m, except the lower bound of the beam width,
%which is the overall width of the MFC M8528-P2 patch, 31 mm).
lb = [2, 1.0e3, 0.015, 0.0, 0.031, 0.002, 0.20];
ub = [20, 20.0e3, 0.040, 0.036, 0.050, 0.006, 0.40];
names = {'n', 'k', 'a_m1', 'a_m2', 'a_m3', 'b_m3', 'L'};
end
