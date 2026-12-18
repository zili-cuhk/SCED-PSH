function [beta, t] = psh_lasso_steps(Z, F, mu, beta, t, tol, maxit)
%PSH_LASSO_STEPS  Proximal-gradient iterations of PSH_LASSO for one penalty value mu.

if nargin < 6 || isempty(tol),   tol = 1e-10; end
if nargin < 7 || isempty(maxit), maxit = 3000; end
for k = 1:maxit  %#ok<FXUP>
    [f, g] = fg_loss_grad(beta, Z, F);
    while true
        z = beta - g / t;
        nb = sign(z) .* max(abs(z) - mu / t, 0);
        d = nb - beta;
        fn = fg_core(Z * nb, F);
        if fn <= f + g' * d + 0.5 * t * (d' * d) + 1e-14 || t > 1e12
            break;
        end
        t = 2 * t;
    end
    beta = nb;
    t = max(t / 2, 1e-3);
    if d' * d <= tol * max(beta' * beta, 1)
        break;
    end
end
end
