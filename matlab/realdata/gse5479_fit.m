function r = gse5479_fit(clin, G, time, status, opt)
%GSE5479_FIT  SCED for the GSE5479 data, then the unpenalized Fine-Gray model on the clinical
%   covariates and the selected probes.
%
%   r = GSE5479_FIT(clin, G, time, status, opt)
%     opt.random_order   blocks in a random order in every sweep (default false)
%     opt.kappa_wide     extra kappa values (r.wide)
%     opt.kappa_path     kappa values for r.path
if nargin < 5, opt = struct(); end
if ~isfield(opt, 'random_order'), opt.random_order = false; end
if ~isfield(opt, 'kappa_wide'), opt.kappa_wide = []; end
if ~isfield(opt, 'kappa_path'), opt.kappa_path = []; end
cfg = sced_default_cfg();
q = size(clin, 2);
Z = [clin, G];
[n, p] = size(Z);
F = fg_prepare(time, double(status > 0), status);
pen = [false(q, 1); true(p - q, 1)];
fitopt = struct('blocks', {make_blocks(p, 10)}, 'pen', pen, 't0', cfg.t0, 'tol', cfg.tol, ...
                'kkt_tol', cfg.kkt_tol, 'maxit', 500, 'df_max', max(10, floor(F.n1 / 2)));
if opt.random_order, fitopt.stream = RandStream('mrg32k3a', 'Seed', 5479); end
[b0, used] = sced_init(Z, F, 'auto', cfg.init_ratio, pen);
R = sced_rule(cfg, used);
best = sced_tune(Z, F, b0, R.gamma_grid, R.kappa_grid, [], fitopt, R.ebic_xi);
r = refit(Z, F, q, best);
r.init_used = used;
r.init_probes = find(b0(q + 1:end) ~= 0)';
r.ebic_xi = R.ebic_xi;  r.gamma_grid = R.gamma_grid;  r.kappa_grid = R.kappa_grid;
r.rule_lasso = R.lasso;
if ~isempty(opt.kappa_wide)
    bw = sced_tune(Z, F, b0, R.gamma_grid, opt.kappa_wide, [], fitopt, R.ebic_xi);
    if bw.ic < best.ic - 1e-12, best = bw; end
    r.wide = refit(Z, F, q, best);
end
if ~isempty(opt.kappa_path)
    lam = log(max(F.n0, 2));
    K = numel(opt.kappa_path);
    r.path = repmat(struct('kappa', [], 'ic', [], 'sel', [], 'b', []), K, 1);
    for k = 1:K
        [bh, info] = sced_fit(Z, F, b0, lam, opt.kappa_path(k), r.gamma ^ (-2), fitopt);
        ic = sced_ebic(info.loss, nnz(bh), n, p, R.ebic_xi);
        if info.dense, ic = inf; end
        sel = find(bh(q + 1:end) ~= 0);
        r.path(k) = struct('kappa', opt.kappa_path(k), 'ic', ic, 'sel', sel(:)', 'b', bh(q + sel));
    end
end
end

function r = refit(Z, F, q, best)
% unpenalized Fine-Gray model on the clinical covariates and the probes selected in best
sel = find(best.beta(q + 1:end) ~= 0);
A = [(1:q)'; q + sel];
b = psh_newton(Z(:, A), F);
V = fg_sandwich(Z(:, A), F, b);
se = sqrt(max(diag(V), 0));
r = struct('gamma', best.gamma, 'kappa', best.kappa, 'ic', best.ic, 'sel', sel(:)', 'b', b, ...
           'se', se, 'p', erfc(abs(b ./ se) / sqrt(2)));
end
