function P = psh_lasso_path(Z, F, smax)
%PSH_LASSO_PATH  The path of PSH_LASSO with its default settings, keeping every point.
%
%   P = PSH_LASSO_PATH(Z, F, smax)

[n, p] = size(Z);
if nargin < 3 || isempty(smax), smax = max(1, floor(F.n1 / 3)); end
nlam = 20;
beta = zeros(p, 1);
[~, g] = fg_loss_grad(beta, Z, F);
mus = max(abs(g)) * logspace(0, log10(0.02), nlam);
P = struct('mus', mus, 'beta', zeros(p, nlam), 'nS', zeros(1, nlam), 'refit', nan(p, nlam), ...
           'bic', inf(1, nlam), 'ebic1', inf(1, nlam), 't', zeros(1, nlam));
t = 1;
for k = 1:nlam
    [beta, t] = psh_lasso_steps(Z, F, mus(k), beta, t, 1e-10, 3000);
    S = find(beta ~= 0);
    P.beta(:, k) = beta;
    P.nS(k) = numel(S);
    P.t(k) = t;
    if numel(S) > smax
        continue;
    end
    cand = zeros(p, 1);
    if ~isempty(S)
        cand(S) = psh_newton(Z(:, S), F);
    end
    l = fg_core(Z * cand, F);
    P.refit(:, k) = cand;
    P.bic(k) = l + numel(S) * log(n) / n;
    P.ebic1(k) = l + numel(S) * (log(n) + 2 * log(p)) / n;
end
end
