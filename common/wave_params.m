function w = wave_params()
%WAVE_PARAMS  Breaking-wave impact model at laboratory scale.
%Shape of each impact: the "church-roof" load of Oumeraci and Kortenhaus (1994):
%a triangular impulsive peak followed by a quasi-static load F0 = 0.25 A_mean,
%held to tp and falling linearly to zero at tq (Fig. 15 of the reference, Froude
%time scale 1/sqrt(62)).  Statistics of the impacts: PROVERBS probabilistic
%model (Kortenhaus et al., Vol. IIa, Ch. 5.1):
%  - waves of mean period Tw (gamma intervals, CoV cvT); each breaks as an
%    impact with probability Pi (mean interval between impacts Tw / Pi = 2 s)
%  - relative peak force F* from the GEV of Eq. (14) (alpha 3.97, beta 7.86,
%    gamma -0.32), truncated at non-exceedance probability u_max; the peak
%    force is A_mean F* / E[F*] (mean peak A_mean)
%  - rise time Eq. (21) with lognormal k' (mean 0.086, sd 0.084) and the
%    aeration factor k_ta of Eqs. (50)-(53); duration Eq. (23), c ~ N(2.17, 1.08)
%   The mean peak force A_mean = 10 N acts on the wall in front of mass 1; the
%   wall area is the same for every design, so the force does not depend on
%   the design variables.
lam = 3.10 / 0.050; ts = 1 / sqrt(lam);
Tp = 4.38; Tw = Tp * ts; Pi = Tw / 2.0;
Ni = Pi * 60 / Tp; Pa = 2.0 + 5.3 * Ni;                    % Eqs (50)-(51)
k_ta = ((2.5 + Pa) * (97.5 - Pa))^0.372 / 7.726;            % Eqs (52)-(53)
w = struct('ts', ts, 'Tw', Tw, 'cvT', 0.25, 'Pi', Pi, 'A_mean', 10.0, ...
           'ga', 3.97, 'gb', 7.86, 'gg', -0.32, 'u_max', 0.995, ...
           'k_mean', 0.086, 'k_sd', 0.084, 'k_ta', k_ta, 'd_eff', 2.97, ...
           'c_mean', 2.17, 'c_sd', 1.08, 'rq', 30 / 120, ...
           'tp', 1.01 * ts, 'tq', 1.40 * ts);
end
