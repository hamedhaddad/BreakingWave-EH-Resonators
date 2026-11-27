function [Fp, tr, td] = proverbs_sample(N, w)
%PROVERBS_SAMPLE  N random impacts (peak force Fp in N, rise time tr and
%duration td in s at laboratory scale) of the PROVERBS model (wave_params.m).
if nargin < 2, w = wave_params(); end
g = 9.81;
gev = @(u) w.gb + (w.ga / w.gg) * (1 - (-log(u)).^w.gg);          % Eq. (14)
persistent Fm key
k = [w.ga w.gb w.gg w.u_max];
if isempty(Fm) || ~isequal(key, k)
    u = linspace(0, w.u_max, 200001); u(1) = 1e-12;
    Fm = trapz(u, max(gev(u), 0.5)) + (1 - w.u_max) * max(gev(w.u_max), 0.5); key = k; % E[F*], F* capped at u_max
end
u   = min(max(rand(N, 1), 1e-12), w.u_max);
Fs  = max(gev(u), 0.5);
Fp  = w.A_mean * Fs / Fm;
sl  = sqrt(log(1 + (w.k_sd / w.k_mean)^2)); ml = log(w.k_mean) - sl^2 / 2;
kp  = exp(ml + sl * randn(N, 1));
trp = min(max(w.k_ta * kp * sqrt(w.d_eff / g) ./ Fs, 0.005), 0.5); % Eqs (21), (53), prototype s
c   = max(w.c_mean + w.c_sd * randn(N, 1), 0.2);
tdp = min(max(-c ./ log(min(trp, 0.9)), 2 * trp), 12);            % Eq. (23)
tr  = trp * w.ts; td = tdp * w.ts;
end
