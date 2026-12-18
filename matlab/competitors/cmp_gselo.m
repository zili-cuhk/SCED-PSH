function out = cmp_gselo(Z, F, b0, opt)
%CMP_GSELO  GSELO (Liu and Wang, 2024) for the PSH model, as in the authors' code (gselo_lqa).
%
%   out = CMP_GSELO(Z, F, b0)
%   out = CMP_GSELO(Z, F, b0, opt)     opt fields: theta, tk, r, maxit, thr, xi, thr_list
%     out.beta, out.beta_ebic   estimates (criterion (9), EBIC xi = 0.5)
%     out.beta_thr              with opt.thr_list: one estimate per zero threshold
if nargin < 4, opt = struct(); end
d = struct('theta', (1350:-2:900) / 10, 'tk', 4, 'r', 1e-5, 'maxit', 1000, 'thr', 2e-4, 'xi', 0.5, ...
           'thr_list', []);
fn = fieldnames(d);
for i = 1:numel(fn)
    if ~isfield(opt, fn{i}) || isempty(opt.(fn{i})), opt.(fn{i}) = d.(fn{i}); end
end
[n, p] = size(Z);
th = opt.theta(:)';
nt = numel(th);
lam0 = log(F.n0);
beta = b0(:);
P = zeros(p, nt);  R = zeros(p, nt);  bic = zeros(1, nt);  ebic = zeros(1, nt);
iter = zeros(1, nt);  conv = false(1, nt);
for j = 1:nt
    t = th(j);
    k = 0;  err = false;
    while k < opt.maxit && ~err
        [~, g] = fg_loss_grad(beta, Z, F);
        bt = beta - (0.5 * g) / opt.tk;
        b1 = bt ./ (1 + 2 * lam0 * t * exp(-t * beta .^ 2) / opt.tk);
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
out = struct('beta', P(:, k), 'beta_ebic', P(:, ke), 'lambda', th(k), 'lambda_ebic', th(ke), ...
             'k', k, 'k_ebic', ke);
out.path = struct('theta', th, 'beta', P, 'bic', bic, 'ebic', ebic, 'iter', iter, 'converged', conv, ...
                  'raw', R);
if isempty(opt.thr_list), return; end
tl = opt.thr_list(:)';
K = numel(tl);
[ts, ord] = sort(tl);
icT = zeros(K, nt);
for j = 1:nt
    bj = R(:, j);
    a = abs(bj);
    mprev = [];  icprev = NaN;
    for q = 1:K
        m = a >= ts(q);
        if ~isequal(m, mprev)
            b2 = bj .* m;
            icprev = sced_ic(fg_core(Z * b2, F), nnz(b2), n, p);
            mprev = m;
        end
        icT(ord(q), j) = icprev;
    end
end
Bt = zeros(p, K);  kt = zeros(1, K);
for q = 1:K
    kq = find(icT(q, :) == min(icT(q, :)), 1, 'last');
    kt(q) = kq;
    Bt(:, q) = R(:, kq) .* (abs(R(:, kq)) >= tl(q));
end
out.thr_list = tl;
out.beta_thr = Bt;
out.lambda_thr = th(kt);
out.k_thr = kt;
out.path.ic_thr = icT;
end
