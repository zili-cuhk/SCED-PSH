function [best, path] = sced_tune(Z, F, beta_init, gamma_grid, kappa_grid, lam, opt, ebic_xi)
%SCED_TUNE  SCED on a (kappa, gamma) grid, every fit started from the same beta_init;
%   the pair minimizing the extended BIC of eq. (10) (SCED_EBIC, halved),
%       EBIC_xi / 2 = -l_n(beta_hat)/n + df*(log(n) + 2*xi*log(p))/(2n),
%   is selected (xi = 1 for every result of the paper; xi = 0 is the usual BIC).
%
%   [best, path] = SCED_TUNE(Z, F, beta_init, gamma_grid, kappa_grid)
%   [best, path] = SCED_TUNE(Z, F, beta_init, gamma_grid, kappa_grid, lam, opt, ebic_xi)
%     lam     : global penalty level; [] -> log(n0), n0 = number of uncensored subjects
%     opt     : passed to SCED_FIT (blocks, pen, t0, tol, kkt_tol, maxit, ...)
%     ebic_xi : EBIC parameter xi in [0, 1] (default 1)
%   best.beta, best.gamma, best.kappa, best.theta, best.lam, best.ic, best.df,
%   best.iter, best.converged, best.kkt;  path(k) holds the same summaries and the coefficient
%   vector (path(k).beta) for every grid point, so other criteria can be applied to the same fits.

n = F.n;
p = size(Z, 2);
if nargin < 6 || isempty(lam), lam = log(max(F.n0, 2)); end
if nargin < 7, opt = struct(); end
if nargin < 8 || isempty(ebic_xi), ebic_xi = 1; end

ng = numel(gamma_grid);
nk = numel(kappa_grid);
path = repmat(struct('gamma', [], 'kappa', [], 'ic', [], 'df', [], 'iter', [], ...
                     'converged', [], 'kkt', [], 'loss', [], 'beta', []), ng * nk, 1);
best = struct('beta', beta_init(:), 'gamma', NaN, 'kappa', NaN, 'theta', NaN, 'lam', lam, ...
              'ic', inf, 'df', nnz(beta_init), 'iter', 0, 'converged', false, 'kkt', NaN, 'loss', NaN);
idx = 0;
for a = 1:nk
    kap = kappa_grid(a);
    for b = 1:ng
        gam = gamma_grid(b);
        th = gam ^ (-2);
        [bhat, info] = sced_fit(Z, F, beta_init, lam, kap, th, opt);
        ic = sced_ebic(info.loss, nnz(bhat), n, p, ebic_xi);
        if info.dense                    % abandoned fit (more than opt.df_max nonzeros)
            ic = inf;
        end
        idx = idx + 1;
        path(idx).gamma = gam;  path(idx).kappa = kap;  path(idx).ic = ic;
        path(idx).df = nnz(bhat); path(idx).iter = info.iter;
        path(idx).converged = info.converged; path(idx).kkt = info.kkt; path(idx).loss = info.loss;
        path(idx).beta = bhat;
        if ic < best.ic - 1e-12
            best = struct('beta', bhat, 'gamma', gam, 'kappa', kap, 'theta', th, 'lam', lam, ...
                          'ic', ic, 'df', nnz(bhat), 'iter', info.iter, ...
                          'converged', info.converged, 'kkt', info.kkt, 'loss', info.loss);
        end
    end
end
if ~isfinite(best.ic)
    warning('sced_tune:noModel', ['Every grid point was abandoned (more than opt.df_max nonzero ' ...
            'coefficients); best.beta is beta_init and best.converged is false.']);
end
end
