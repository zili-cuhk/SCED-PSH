function [Z, F] = fixedR_data(c, st, tau)
%FIXEDR_DATA  One data set of setting st from the global random stream, as in SCED_SIM:
%   Z ~ N_p(0, Sigma), competing-risks times from GEN_CR_DATA(Z, beta1, beta2, 'psh', p0, tau)
%   (censoring C ~ U(0, tau)), and the Fine-Gray structures FG_PREPARE.
Z = randn(st.n, st.p) * st.Rchol;
[X, Delta, Iota] = gen_cr_data(Z, st.Beta, st.Beta2, c.model, c.p0, tau);
F = fg_prepare(X, Delta, Iota);
end
