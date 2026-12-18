function [beta, mu_best] = psh_lasso(Z, F, nlam, ratio, tol, maxit, relax, smax, pen, xi, pick)
%PSH_LASSO  Relaxed LASSO-PSH initial value: LASSO path by proximal gradient, refit on each
%   support, support chosen by BIC.
%
%   [beta, mu_best] = PSH_LASSO(Z, F, nlam, ratio, tol, maxit, relax, smax, pen, xi, pick)
%     relax   refit on each support (default true)
%     smax    largest support (default floor(n1/3))
%     pen     p x 1 logical, false for unpenalized covariates
%     xi      support chosen by the EBIC with this xi instead of the BIC (default [])
%     pick    'ic' (default) or 'max' (the largest support with at most smax covariates)

[n, p] = size(Z);
if nargin < 3 || isempty(nlam),  nlam = 20; end
if nargin < 4 || isempty(ratio), ratio = 0.02; end
if nargin < 5 || isempty(tol),   tol = 1e-10; end
if nargin < 6 || isempty(maxit), maxit = 3000; end
if nargin < 7 || isempty(relax), relax = true; end
if nargin < 8 || isempty(smax),  smax = max(1, floor(F.n1 / 3)); end
if nargin < 9 || isempty(pen),   pen = true(p, 1); end
if nargin < 10, xi = []; end
if nargin < 11 || isempty(pick), pick = 'ic'; end
if ~any(strcmp(pick, {'ic', 'max'})), error('psh_lasso: pick must be ''ic'' or ''max''.'); end
pen = logical(pen(:));
U = find(~pen);

beta = zeros(p, 1);
if ~isempty(U)
    beta(U) = psh_newton(Z(:, U), F);
end
[~, g] = fg_loss_grad(beta, Z, F);
mus = max(abs(g(pen))) * logspace(0, log10(ratio), nlam);
best_ic = inf; best_beta = beta; mu_best = mus(1);
last_beta = []; last_mu = mus(1);
t = 1;
for mu = mus
    for k = 1:maxit
        [f, g] = fg_loss_grad(beta, Z, F);
        while true
            z = beta - g / t;
            nb = z;
            nb(pen) = sign(z(pen)) .* max(abs(z(pen)) - mu / t, 0);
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
    S = find(beta ~= 0 & pen);
    if relax
        if numel(S) > smax
            continue;
        end
        cand = zeros(p, 1);
        A = sort([U; S]);
        if ~isempty(A)
            cand(A) = psh_newton(Z(:, A), F);
        end
    else
        cand = beta;
    end
    last_beta = cand; last_mu = mu;
    if isempty(xi)
        ic = fg_core(Z * cand, F) + numel(S) * log(n) / n;
    else
        ic = fg_core(Z * cand, F) + numel(S) * (log(n) + 2 * xi * log(sum(pen))) / n;
    end
    if ic < best_ic
        best_ic = ic; best_beta = cand; mu_best = mu;
    end
end
beta = best_beta;
if strcmp(pick, 'max') && ~isempty(last_beta)
    beta = last_beta; mu_best = last_mu;
end
end
