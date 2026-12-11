function out = cmp_gselo(Z, F, b0, opt)
%CMP_GSELO  GSELO (Liu and Wang, 2024, Statistics in Medicine 43: 1509-1526) for the PSH model,
%   as in the authors' MATLAB code (gselo_lqa), with the Fine-Gray pseudo-likelihood of FG_CORE;
%   GSELO of every table except Table S16 (RUN_COMPETITORS_CELL, RUN_CRIT_CELL, CMP_RULE_FIT,
%   RUN_THRESHOLD_CELL):
%     loss L(b) = -l_n(b)/n (= l(b)/2), penalty lam0 * sum_j {1 - exp(-theta b_j^2)},
%     lam0 = log(n0), n0 = number of uncensored subjects;
%     theta on the authors' grid 135, 134.8, ..., 90 (decreasing); the fit for each theta starts
%     from the fit for the previous one, the first from b0;
%     LQA iteration with the fixed step 1/tk, tk = 4:
%         bt = b - grad L(b) / tk,   b <- bt ./ (1 + 2 lam0 theta exp(-theta b.^2) / tk),
%     until ||b_new - b||^2 <= r ||b||^2 (r = 1e-5) or 1000 iterations;
%     coefficients with |b| < 2e-4 are set to zero, as in the authors' code (the local quadratic
%     approximation leaves noise coefficients near 1e-5) (selected model = nonzero coefficients);
%     theta by the criterion used for every competing method, IC = -l_n/n + df log(n)/n
%     (SCED_IC; the same as L + df log(n)/n of the authors' code); for ties the last theta on
%     the grid, as with the '<=' comparison of the authors' code.
%   Also returned: the EBIC choice on the same path, IC + 2 xi df log(p)/n with xi = 0.5.
%   Covariates are used as they are (not standardized), as in the authors' code.
%
%   Threshold sensitivity (Supplementary Table S7, RUN_THRESHOLD_CELL): the LQA iterates carry on
%   along the theta grid unthresholded, so the path does not depend on the threshold.  With
%   opt.thr_list (K values), the same path is thresholded at each value t (|b| < t set to zero)
%   and theta is chosen by the same criterion for each t; for t = opt.thr this is out.beta.
%
%   out = CMP_GSELO(Z, F, b0)          b0: initial value (p x 1)
%   out = CMP_GSELO(Z, F, b0, opt)     opt fields: theta, tk, r, maxit, thr, xi, thr_list
%   out.beta, out.beta_ebic : p x 1 (BIC, EBIC);  out.lambda, out.lambda_ebic : selected theta;
%   out.k, out.k_ebic : their positions on the grid;  out.path : theta, beta (p x nt), bic, ebic,
%   iter, converged, raw (the path before thresholding, p x nt).
%   With thr_list: out.thr_list (1 x K), out.beta_thr (p x K), out.lambda_thr, out.k_thr (1 x K),
%   out.path.ic_thr (K x nt, the criterion along the path for each threshold).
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
% the same path thresholded at each value of thr_list; the criterion is computed as above (for
% t = opt.thr it is bic), once for each distinct selected set at each theta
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
