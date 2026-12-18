function out = cmp_lselo(Z, F, b0, opt)
%CMP_LSELO  LSELO (Liu and Wang, 2026) for the PSH model, as in the authors' code (lselo_LQA).
%
%   out = CMP_LSELO(Z, F, b0)
%   out = CMP_LSELO(Z, F, b0, opt)     opt fields: mu, tk, r, maxit, thr, xi
%     out.beta, out.beta_ebic   estimates (criterion (9), EBIC xi = 0.5)
if nargin < 4, opt = struct(); end
d = struct('mu', round(logspace(log10(26325), log10(6250), 25)), 'tk', 2, 'r', 1e-5, ...
           'maxit', 1000, 'thr', 2e-4, 'xi', 0.5);
fn = fieldnames(d);
for i = 1:numel(fn)
    if ~isfield(opt, fn{i}) || isempty(opt.(fn{i})), opt.(fn{i}) = d.(fn{i}); end
end
[n, p] = size(Z);
mu = opt.mu(:)';
nm = numel(mu);
lam0 = log(F.n0);
P = zeros(p, nm);  R = zeros(p, nm);  bic = zeros(1, nm);  ebic = zeros(1, nm);
iter = zeros(1, nm);  conv = false(1, nm);
for j = 1:nm
    m = mu(j);
    beta = b0(:);
    k = 0;  err = false;
    while k < opt.maxit && ~err
        [~, g] = fg_loss_grad(beta, Z, F);
        bt = beta - (0.5 * g) / opt.tk;
        b1 = bt ./ (1 + 2 * lam0 * m ./ ((1 + m * beta .^ 2) .^ 2 * opt.tk));
        w = b1 - beta;
        err = (w' * w) <= opt.r * (beta' * beta);
        beta = b1;
        k = k + 1;
    end
    iter(j) = k;  conv(j) = err;
    R(:, j) = beta;
    b2 = beta .* (abs(beta) >= opt.thr);
    l = fg_core(Z * b2, F);
    df = nnz(b2);
    bic(j) = sced_ic(l, df, n, p);
    ebic(j) = sced_ic(l, df, n, p, opt.xi);
    P(:, j) = b2;
end
k = find(bic == min(bic), 1, 'last');
ke = find(ebic == min(ebic), 1, 'last');
out = struct('beta', P(:, k), 'beta_ebic', P(:, ke), 'lambda', mu(k), 'lambda_ebic', mu(ke), ...
             'k', k, 'k_ebic', ke);
out.path = struct('mu', mu, 'beta', P, 'bic', bic, 'ebic', ebic, 'iter', iter, 'converged', conv, ...
                  'raw', R);
end
