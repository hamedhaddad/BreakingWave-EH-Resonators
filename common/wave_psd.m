function G = wave_psd(f, w)
%WAVE_PSD  One-sided PSD (N^2/Hz) of the PROVERBS impact train (shot noise,
%Rice 1944): G = 2 nu E[|P(f)|^2], nu = Pi / Tw the mean impact rate and P the
%Fourier transform of one random impact (proverbs_event.m).  E[|P|^2] is
%evaluated once by Monte Carlo (proverbs_psd_table.m) for A_mean = 10 N on a
%logarithmic grid, stored in proverbs_psd_data.m and interpolated; G scales with A_mean^2 (peak and quasi-static force
%are both proportional to A_mean).
if nargin < 2, w = wave_params(); end
persistent fg Gg
if isempty(fg), [fg, Gg] = proverbs_psd_data(); end   % tabulated PSD (no data file needed)
G = (w.A_mean / 10)^2 * exp(interp1(log(fg), log(Gg), log(max(f, fg(1))), 'linear', 'extrap'));
end
