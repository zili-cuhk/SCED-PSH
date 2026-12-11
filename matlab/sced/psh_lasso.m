function [beta, mu_best] = psh_lasso(Z, F, nlam, ratio, tol, maxit, relax, smax, pen, xi)
%PSH_LASSO  Initial value for large p: LASSO-PSH path  l(beta) + mu*||beta||_1  computed by
%   proximal gradient with backtracking and warm starts.
%
%   relax = true (default): for every mu the LASSO support S (|S| <= smax) is refitted without
%   penalty (relaxed LASSO) and the mu minimizing IC = l(refit) + |S|*log(n)/n is returned with
%   its REFITTED coefficients.  This matters for SCED: a coefficient can only end up sizeable if
%   it starts sizeable (see SCED_FIT), and plain LASSO coefficients are strongly shrunk.
%   relax = false: plain LASSO, IC evaluated at the LASSO coefficients.
%   This IC is the usual BIC scale (-2 l_n/n + |S| log(n)/n), more liberal than SCED_IC, so that
%   weak signals are kept in the initial value; the final model is chosen by SCED_TUNE.
%   smax defaults to floor(n1/3), n1 = number of cause-1 events.
%   pen (p x 1 logical, default all true): covariates with pen = false (e.g. clinical covariates
%   in Section 4) are not penalized: the path starts from their unpenalized fit, they take plain
%   gradient steps, they are in every refit, and S, smax and the IC count penalized covariates only.
%   xi (optional): the support is chosen instead by the EBIC, IC = l(refit) + |S| (log(n) +
%   2 xi log(q))/n, q = number of penalized covariates (used to study the initial value in the
%   larger-dimensional settings); empty (default) = the BIC above.

[n, p] = size(Z);
if nargin < 3 || isempty(nlam),  nlam = 20; end
if nargin < 4 || isempty(ratio), ratio = 0.02; end
if nargin < 5 || isempty(tol),   tol = 1e-10; end
if nargin < 6 || isempty(maxit), maxit = 3000; end
if nargin < 7 || isempty(relax), relax = true; end
if nargin < 8 || isempty(smax),  smax = max(1, floor(F.n1 / 3)); end
if nargin < 9 || isempty(pen),   pen = true(p, 1); end
if nargin < 10, xi = []; end
pen = logical(pen(:));
U = find(~pen);

beta = zeros(p, 1);
if ~isempty(U)
    beta(U) = psh_newton(Z(:, U), F);
end
[~, g] = fg_loss_grad(beta, Z, F);
mus = max(abs(g(pen))) * logspace(0, log10(ratio), nlam);
best_ic = inf; best_beta = beta; mu_best = mus(1);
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
end
