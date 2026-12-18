function [Z, F] = fixedR_data(c, st, tau)
%FIXEDR_DATA  One data set of setting st from the global random stream, as in SCED_SIM.
Z = randn(st.n, st.p) * st.Rchol;
[X, Delta, Iota] = gen_cr_data(Z, st.Beta, st.Beta2, c.model, c.p0, tau);
F = fg_prepare(X, Delta, Iota);
end
