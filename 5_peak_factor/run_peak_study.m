% RUN_PEAK_STUDY  Time-domain check of the spectral results, Eq. (power), and
% of the peak factor g_p (Section 6.2).  For the test geometry and nd-1 random
% designs (n = 1..40), irregular impact trains of trec seconds are applied to
% the impact face; the displacements and voltages are obtained by FFT
% convolution with the impulse responses of the coupled chain (from its FRF).
% Reported per design: peak factor g = max_i (max_t |x_i| - |mean_i|) / std_i,
% and the errors of the time-domain RMS displacement of the impact face and
% mean power against harvest.m.  Output: peak_study.csv
if ~exist('nd', 'var'), nd = 10; end
if ~exist('trec', 'var'), trec = 300; end
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'common')); addpath(fullfile(here, '..', '4_design'));
tp = fullfile(here, '..', '3_experiments_and_model', 'output', 'tuned_parameters.mat');
if exist(tp, 'file'), load(tp, 'ALPHA', 'ETA', 'KC'); kr = ALPHA; eta = ETA; K_REF = KC;
else, kr = 0.6536; eta = 0.03877; K_REF = 6384.6; end   % tuned values of the test structure (Section 5)
w = wave_params(); [lb, ub] = design_bounds(); FS = 2000; NIR = 2^17;
rng(2026, 'twister');
X = [10, K_REF, 0.030, 0.027, 0.050, 0.003, 0.300];
while size(X, 1) < nd
    x = lb + rand(1, 7) .* (ub - lb); x(1) = randi(40); X = [X; x]; %#ok<AGROW>
end
res = zeros(nd, 8); tim = zeros(nd, 4);   % wall-clock and CPU time (s): spectral, time domain
for j = 1:nd
    x = X(j, :); x(1) = round(x(1));
    ch = chain_design(x, kr, eta, 0.003); wj = w;   % same 10 N mean peak force for every design
    R = 1 / (2 * pi * ch.fn(1) * ch.Cp);
    t0 = tic; c0 = cputime; for q = 1:20, h = harvest(ch, R, wj); end; tim(j, 1:2) = [toc(t0), cputime - c0] / 20;
    t0 = tic; c0 = cputime;
    f = (0:NIR / 2)' * FS / NIR; f(1) = 1e-6;
    [Xf, Vf] = ch.frf(f, R);
    irx = real(ifft([Xf; conj(Xf(end - 1:-1:2, :))])) * FS;      % impulse responses (m/(N s))
    irv = real(ifft([Vf; conj(Vf(end - 1:-1:2, :))])) * FS;      % (V/(N s))
    rng(100 + j, 'twister');
    [~, F, tk, Ak] = wave_train(trec + 70, FS, wj);
    % mean-square peak force and impact rate of this record relative to the model
    sel = tk >= 70 - 1; cr = (sum(Ak(sel).^2) / trec) / ((wj.Pi / wj.Tw) * proverbs_msq(wj));
    N = 2^nextpow2(numel(F) + NIR); FF = fft(F, N); k0 = round(70 * FS);
    gi = zeros(1, ch.n); sd1 = 0;
    for i = 1:ch.n
        xi = real(ifft(FF .* fft(irx(:, i), N))) / FS; xi = xi(k0 + 1:numel(F));
        gi(i) = (max(abs(xi)) - abs(mean(xi))) / std(xi);
        if i == 1, sd1 = std(xi); end
    end
    Ptd = 0;
    for i = 1:size(Vf, 2)
        vi = real(ifft(FF .* fft(irv(:, i), N))) / FS; vi = vi(k0 + 1:numel(F));
        Ptd = Ptd + var(vi) / R;
    end
    tim(j, 3:4) = [toc(t0), cputime - c0];
    res(j, :) = [x(1), max(gi), 100 * (sd1 / h.u1 - 1), 100 * (Ptd / h.P - 1), ch.fn(end), h.P * 1e9, ...
                 100 * (sd1 / (h.u1 * sqrt(cr)) - 1), 100 * (Ptd / (h.P * cr) - 1)];
    fprintf('design %2d, n = %2d: g_max = %.2f, error of delta_1 %.1f %%, error of P %.1f %% (f_n = %.0f Hz); for the record''s own mean-square peak: %.1f %%, %.1f %%\n', ...
            j, res(j, [1:5 7 8]));
end
fid = fopen('peak_study.csv', 'w'); fprintf(fid, 'n,g_max,err_delta1_pct,err_P_pct,fn_Hz,P_nW,err_delta1_rec_pct,err_P_rec_pct\n');
fprintf(fid, '%d,%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,%.4g\n', res'); fclose(fid);
fprintf('peak factor g_max: %.1f to %.1f\n', min(res(:, 2)), max(res(:, 2)));
fprintf('computing time per design (median): spectral %.3f s (CPU %.3f s), time domain (%d s record) %.1f s (CPU %.1f s), ratio %.0f (CPU %.0f)\n', ...
        median(tim(:, 1)), median(tim(:, 2)), trec, median(tim(:, 3)), median(tim(:, 4)), median(tim(:, 3) ./ tim(:, 1)), median(tim(:, 4) ./ max(tim(:, 2), 1e-3)));
fid = fopen('computing_time.txt', 'w'); fprintf(fid, 'System: %s, %d computational threads, MATLAB %s\n', computer, maxNumCompThreads, version);
fprintf(fid, 'design, n, spectral wall-clock (s), spectral CPU (s), time-domain wall-clock (s), time-domain CPU (s)\n');
fprintf(fid, '%d, %d, %.4f, %.4f, %.2f, %.2f\n', [(1:nd)', res(:, 1), tim]'); fclose(fid);
