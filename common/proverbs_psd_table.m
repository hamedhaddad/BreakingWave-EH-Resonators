function [fg, Gg] = proverbs_psd_table(NMC)
%PROVERBS_PSD_TABLE  Shot-noise PSD of the PROVERBS impact train for A_mean = 10 N
%(see wave_psd.m), from NMC Monte Carlo impacts with a fixed random stream.
%The result is stored as text in proverbs_psd_data.m: called without output
%arguments, the function rewrites that file.
if nargin < 1, NMC = 20000; end
w = wave_params(); w.A_mean = 10;
s0 = rng; rng(7, 'twister');
[Fp, tr, td] = proverbs_sample(NMC, w);
rng(s0);
fg = logspace(-3, log10(3000), 1500)'; S2 = zeros(size(fg));
for j = 1:NMC
    [tv, fv] = proverbs_event(Fp(j), tr(j), td(j), w);
    S2 = S2 + abs(wave_pulse_ft(fg, tv, fv)).^2;
end
Gg = 2 * (w.Pi / w.Tw) * S2 / NMC;
if nargout == 0
    fid = fopen(fullfile(fileparts(mfilename('fullpath')), 'proverbs_psd_data.m'), 'w');
    fprintf(fid, 'function [fg, Gg] = proverbs_psd_data()\n');
    fprintf(fid, '%%PROVERBS_PSD_DATA  Tabulated shot-noise PSD of the PROVERBS impact train for a mean\n');
    fprintf(fid, '%%peak force of 10 N (proverbs_psd_table.m, %d Monte Carlo impacts): fg\n', NMC);
    fprintf(fid, '%%frequency (Hz), Gg one-sided PSD (N^2/Hz).  Used by wave_psd.m.\nT = [\n');
    fprintf(fid, '%.8e %.8e\n', [fg, Gg]');
    fprintf(fid, '];\nfg = T(:, 1); Gg = T(:, 2);\nend\n');
    fclose(fid);
    clear fg Gg
end
end
