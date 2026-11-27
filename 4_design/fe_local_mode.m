function fl = fe_local_mode(p)
%FE_LOCAL_MODE  Lowest local (plate) mode (Hz): first natural frequency of a
%light and a heavy resonator with their spring attachment points held fixed.
p.n = 2; p.patches = []; p.k = 0;
S = fe_build(p);
K = S.K + 1e12 * (S.obs' * S.obs);
fl = sqrt(min(real(eig(K, S.M)))) / 2 / pi;
end
