function c = bn_cost(x, kr, eta, zeta, w, uLim)
%BN_COST  Penalised cost for the best power of a chain of fixed n with the RMS
%displacement of the impact face not above uLim (mm) and all design limits.
[F, G] = design_objectives(x, kr, eta, zeta, w);
c = -log(-F(1)) + 100 * (max(0, F(2) / uLim - 1) + sum(max(0, G)));
end
