function out = cmp_lselo(Z, F, b0, opt)
%CMP_LSELO  LSELO (Liu and Wang, 2026, Statistics and Computing 36: 59) for the PSH model, as in
%   the authors' MATLAB code (github.com/zili-cuhk/PSH-LSELO, function lselo_LQA, Algorithm 1
%   LSELO-LQA of the paper), with the Fine-Gray pseudo-likelihood of FG_CORE; LSELO of every table
%   (RUN_COMPETITORS_CELL, CMP_RULE_FIT):
%     loss L(b) = -l_n(b)/n (= l(b)/2), penalty lam0 * sum_j {1 - 1/(1 + mu b_j^2)}, mu = gamma^-2,
%     lam0 = log(n0), n0 = number of uncensored subjects; the penalty is that of SCED (eq. (5) of
%     the paper) with kappa = 0;
%     mu on 25 values log-spaced from 26325 down to 6250 and rounded to integers, which span the
%     grids of the authors' code (17550-26325 in their runs of Case A, 6250-7500 in those of Case
%     B); the fit for every mu starts from b0, as in the authors' code;
%     LQA iteration with the fixed step 1/tk, tk = 2, as in the authors' code:
%         bt = b - grad L(b) / tk,   b <- bt ./ (1 + 2 lam0 mu ./ {(1 + mu b.^2).^2 tk}),
%     until ||b_new - b||^2 <= r ||b||^2 (r = 1e-5) or 1000 iterations;
%     coefficients with |b| < 2e-4 are set to zero, as in the authors' code (the local quadratic
%     approximation gives no exact zeros) (selected model = nonzero coefficients);
%     mu by the criterion used for every competing method, IC = -l_n/n + df log(n)/n (SCED_IC; the
%     criterion of the LSELO paper and of the authors' code); for ties the last mu on the grid,
%     as with the '<=' comparison of the authors' code.
%   Also returned: the EBIC choice on the same path, IC + 2 xi df log(p)/n with xi = 0.5.
%   Covariates are used as they are (not standardized), as in the authors' code.  b0 is SCED's
%   initial value (SCED_INIT): the unpenalized PSH estimate, with which the LSELO paper starts the
%   algorithm, when p <= n1, and the relaxed LASSO otherwise.
%
%   out = CMP_LSELO(Z, F, b0)          b0: initial value (p x 1)
%   out = CMP_LSELO(Z, F, b0, opt)     opt fields: mu, tk, r, maxit, thr, xi
%   out.beta, out.beta_ebic : p x 1 (IC, EBIC);  out.lambda, out.lambda_ebic : selected mu;
%   out.k, out.k_ebic : their positions on the grid;  out.path : mu, beta (p x nm), bic (the
%   criterion (9) along the grid), ebic, iter, converged, raw (the path before thresholding).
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
