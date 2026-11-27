function [tv, fv] = proverbs_event(Fp, tr, td, w)
%PROVERBS_EVENT  Vertices of one impact: the larger of the triangular impulsive
%peak (0 at t = 0, Fp at tr, 0 at td) and the quasi-static load (rising with
%the impact to F0 = rq A_mean at tr, held to tp, zero at tq).  Both are
%piecewise linear, so their maximum is piecewise linear through these vertices.
F0 = w.rq * w.A_mean;
tri = @(t) max(Fp * min(t / tr, (td - t) / (td - tr)), 0);
trap = @(t) F0 * min(min(t / tr, 1), max((w.tq - t) / (w.tq - w.tp), 0) + (t <= w.tp) * 1e9);
tri = @(t) tri(t) .* (t >= 0); trap = @(t) min(trap(t), F0) .* (t >= 0 & t <= w.tq);
b = unique([0, tr, td, w.tp, w.tq]);
d = @(t) tri(t) - trap(t);
x = b;
for i = 1:numel(b) - 1
    d1 = d(b(i)); d2 = d(b(i + 1));
    if d1 * d2 < 0, x(end + 1) = b(i) + (b(i + 1) - b(i)) * d1 / (d1 - d2); end %#ok<AGROW>
end
tv = sort(x); fv = max(tri(tv), trap(tv));
end
