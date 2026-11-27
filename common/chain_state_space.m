function [A, B, Co] = chain_state_space(ch, R, drive)
%CHAIN_STATE_SPACE  State-space form z' = A z + B F of the coupled chain,
%z = [x; x'; V_p] (V_p: voltages of the bimorphs; R scalar = same load on
%every bimorph, or one load per bimorph),
%outputs y = Co z = [x; V_p].
if nargin < 3, drive = 1; end
n = ch.n; p = ch.patches(:); np_ = numel(p);
C = ch.M * ch.phi * diag(2 * ch.zeta .* ch.wr) * ch.phi' * ch.M;
Mi = diag(1 ./ diag(ch.M));
N = 2 * n + np_;
A = zeros(N);
A(1:n, n + 1:2 * n) = eye(n);
A(n + 1:2 * n, 1:n) = -Mi * ch.K;
A(n + 1:2 * n, n + 1:2 * n) = -Mi * C;
E = zeros(n, np_); for j = 1:np_, E(p(j), j) = ch.thetas(p(j)); end
A(n + 1:2 * n, 2 * n + 1:end) = Mi * E;
A(2 * n + 1:end, n + 1:2 * n) = -E' / ch.Cp;
R = R(:) .* ones(np_, 1); R(~isfinite(R)) = 1e30;
A(2 * n + 1:end, 2 * n + 1:end) = -diag(1 ./ (R * ch.Cp));
B = zeros(N, 1); B(n + drive) = 1 / ch.M(drive, drive);
Co = zeros(n + np_, N); Co(1:n, 1:n) = eye(n); Co(n + 1:end, 2 * n + 1:end) = eye(np_);
end
