function [X, V] = chain_frf(ch, f, R, drive)
%CHAIN_FRF  Receptance X/F (nf x n) and bimorph voltages V/F (nf x npatch) of
%a chain for a unit harmonic force on DOF `drive` (default 1).  R: one load
%for every bimorph (scalar) or one load per bimorph (vector).
%   One bimorph on DOF 1: modal solution with the rank-one electrical
%   coupling solved exactly (Sherman-Morrison).  Several bimorphs: complex
%   modes of the coupled state-space model (chain_state_space.m),
%   H(w) = Co T diag(1/(i w - lambda)) T^-1 B.
if nargin < 4, drive = 1; end
w = 2 * pi * f(:);
if numel(ch.patches) <= 1 && (isempty(ch.patches) || ch.patches(1) == 1)
    R = R(1);                                        % one bimorph: one load
    if isfinite(R), Y = 1 / R + 1i * w * ch.Cp; else, Y = 1i * w * ch.Cp; end
    wr = ch.wr(:)'; z = ch.zeta(:)';
    D = wr.^2 - w.^2 + 2i * z .* wr .* w;
    Fm = ch.phi(drive, :); t = ch.theta * ch.phi(1, :);
    c = 1i * w ./ Y;
    a = Fm ./ D; bv = t ./ D;
    ta = sum(a .* t, 2); tb = sum(bv .* t, 2);
    q = a - bv .* (c .* ta ./ (1 + c .* tb));
    X = q * ch.phi.';
    V = -1i * w .* sum(q .* t, 2) ./ Y;
    return
end
[A, B, Co] = chain_state_space(ch, R, drive);
[T, L] = eig(A); lam = diag(L).';
TiB = (T \ B).';
H = (TiB ./ (1i * w - lam)) * (Co * T).';
X = H(:, 1:ch.n); V = H(:, ch.n + 1:end);
end
