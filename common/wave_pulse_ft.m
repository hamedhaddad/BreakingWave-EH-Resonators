function P = wave_pulse_ft(f, tv, fv)
%WAVE_PULSE_FT  Fourier transform (N s) of a piecewise-linear load through
%the vertices (tv, fv), in closed form (sum over the linear segments).
om = 2 * pi * max(f(:), 1e-9); P = zeros(size(om));
for i = 1:numel(tv) - 1
    t1 = tv(i); t2 = tv(i + 1); if t2 <= t1, continue; end
    be = (fv(i + 1) - fv(i)) / (t2 - t1); al = fv(i) - be * t1;
    F = @(t) exp(-1i * om * t) .* ((al + be * t) ./ (-1i * om) + be ./ om.^2);
    P = P + F(t2) - F(t1);
end
end
