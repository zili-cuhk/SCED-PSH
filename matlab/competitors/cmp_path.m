function P = cmp_path(Z, F, type, gam, wt, lam_start, opt)
%CMP_PATH  Decreasing lambda path with warm starts (crrp defaults: 50 values from lam_start down
%   to 0.001 * lam_start, log-spaced); the path stops when the model has more than opt.df_max
%   nonzero coefficients.  IC = -l_n(beta)/n + df * log(n) / n  (SCED_IC: the criterion of eq. 9
%   of the paper, used for every method).  Z is standardized.  Coefficients with |beta| < opt.thr
%   (1e-5, the zero threshold of the competing methods; GSELO: 1e-4) are set to zero before the IC is
%   computed; the coordinate-descent updates give exact zeros, so this rarely changes anything.
[n, p] = size(Z);
thr = 0;
if isfield(opt, 'thr') && ~isempty(opt.thr), thr = opt.thr; end
lams = lam_start * logspace(0, log10(opt.ratio), opt.nlam);
beta = zeros(p, 1);
B = zeros(p, opt.nlam);
IC = nan(1, opt.nlam);
DF = nan(1, opt.nlam);
IT = zeros(1, opt.nlam);
L = 0;
for k = 1:opt.nlam
    [beta, it] = cmp_ncv(Z, F, type, gam, lams(k), beta, wt, opt.eps, opt.max_iter, opt.tau);
    bs = beta .* (abs(beta) >= thr);
    df = nnz(bs);
    if df > opt.df_max
        break
    end
    L = k;
    B(:, k) = bs;
    DF(k) = df;
    IT(k) = it;
    IC(k) = sced_ic(fg_core(Z * bs, F), df, n, p);
end
P = struct('beta', B(:, 1:L), 'ic', IC(1:L), 'df', DF(1:L), 'lambda', lams(1:L), 'iter', IT(1:L));
end
