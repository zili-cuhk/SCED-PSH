function r = metabric_refit(Z, F, q)
%METABRIC_REFIT  Unpenalized Fine-Gray model with sandwich covariance, and the Wald test of the
%   columns q+1:end.
%
%   r = METABRIC_REFIT(Z, F, q)
b = psh_newton(Z, F);
[~, g] = fg_loss_grad(b, Z, F);
V = fg_sandwich(Z, F, b);
se = sqrt(max(diag(V), 0));
z = sqrt(2) * erfcinv(0.05);
r = struct('b', b, 'se', se, 'p', erfc(abs(b ./ se) / sqrt(2)), 'lo', b - z * se, 'hi', b + z * se, ...
           'V', V, 'wald', NaN, 'df', size(Z, 2) - q, 'pwald', NaN, ...
           'converged', all(isfinite(b)) && max(abs(g)) <= 1e-6);
if r.df > 0
    k = q + 1:size(Z, 2);
    r.wald = b(k)' * (V(k, k) \ b(k));
    r.pwald = gammainc(r.wald / 2, r.df / 2, 'upper');
end
end
