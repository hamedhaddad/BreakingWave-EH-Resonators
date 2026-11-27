function m2 = proverbs_msq(w)
%PROVERBS_MSQ  Mean-square peak force E[F_dyn,max^2] (N^2) of the PROVERBS model.
persistent v key
if isempty(v) || ~isequal(key, w.A_mean)
    s0 = rng; rng(11, 'twister');
    A = proverbs_sample(1e6, w); v = mean(A.^2); key = w.A_mean;
    rng(s0);
end
m2 = v;
end
