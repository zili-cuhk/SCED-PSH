function st = fixedR_setting(c, k)
%FIXEDR_SETTING  Design and tuning of setting k of FIXEDR_CONFIG.
n = c.settings(k, 1);
p = c.settings(k, 2);
st = struct('k', k, 'n', n, 'p', p);
st.lam = log(c.lam_factor * n);
st.cp = c.cp(c.cp(:, 1) == p, 2);
if numel(st.cp) ~= 1
    error('fixedR_setting:cp', 'no c_p for p = %d', p);
end
st.a = st.cp * c.a_ref * sqrt(c.n_ref / n);
st.kap = st.a / st.lam;
st.Beta = c.amp * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
st.Beta2 = c.beta2_sign * st.Beta;
ix = 1:p;
st.Sigma = c.rho .^ abs(ix - ix');
st.Rchol = chol(st.Sigma);
st.S = c.S(:);
st.s = c.s(:);
st.N = setdiff((1:p)', st.S);
st.jt = find(st.S == c.target);
if ~isequal(find(st.Beta ~= 0), c.S0(:)) || ~issorted(st.S) || numel(st.jt) ~= 1
    error('fixedR_setting:design', 'design and prespecified model do not match');
end
st.tag = sprintf('fixedR_n%d_p%d', n, p);
end
