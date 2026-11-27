function ch = chain_build(m, keq, k, theta, Cp, zeta)
%CHAIN_BUILD  n-DOF periodic mass-spring chain: masses m_i, grounding springs
%K_i (keq), coupling springs k, modal damping zeta; resonator i carries a
%bimorph of coupling theta_i with its own load R (theta scalar: bimorph on
%DOF 1 only; vector of length n: zero where there is no bimorph):
%   M x'' + C x' + K x - sum_i theta_i e_i V_i = e_1 F
%   Cp V_i' + V_i / R + theta_i e_i' x' = 0
m = m(:); n = numel(m);
keq = keq(:); if numel(keq) == 1, keq = repmat(keq, n, 1); end
K = diag(keq + 2 * k); K(1, 1) = K(1, 1) - k; K(n, n) = K(n, n) - k;
for i = 1:n - 1, K(i, i + 1) = -k; K(i + 1, i) = -k; end
M = diag(m);
[phi, W2] = eig(K, M); [w2, o] = sort(real(diag(W2))); phi = phi(:, o);
phi = phi ./ sqrt(diag(phi' * M * phi))';
zeta = zeta(:); if numel(zeta) < n, zeta = [zeta; repmat(zeta(end), n - numel(zeta), 1)]; end
th = zeros(n, 1); if numel(theta) == 1, th(1) = theta; else, th(:) = theta(:); end
ch = struct('M', M, 'K', K, 'n', n, 'theta', th(1), 'thetas', th, 'patches', find(th ~= 0), 'Cp', Cp, ...
            'wr', sqrt(abs(w2)), 'phi', phi, 'zeta', zeta(1:n), 'k', k);
ch.fn = ch.wr / 2 / pi;
ch.frf = @(f, R) chain_frf(ch, f, R);
end
