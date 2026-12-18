function r = metabric_fit(clin, G, time, status, strata, opt)
%METABRIC_FIT  SCED on the discovery half of a METABRIC analysis, then the unpenalized Fine-Gray
%   model on the clinical covariates and the selected genes.
%
%   r = METABRIC_FIT(clin, G, time, status, strata, opt)
%     opt.kappa_wide   extra kappa values (r.wide)
if nargin < 6, opt = struct(); end
if ~isfield(opt, 'kappa_wide'), opt.kappa_wide = []; end
cfg = sced_default_cfg();
q = size(clin, 2);
Z = [clin, G];
p = size(Z, 2);
F = fg_prepare(time, double(status > 0), status, strata);
pen = [false(q, 1); true(p - q, 1)];
fitopt = struct('blocks', {make_blocks(p, 10)}, 'pen', pen, 't0', cfg.t0, 'tol', cfg.tol, ...
                'kkt_tol', cfg.kkt_tol, 'maxit', 500, 'df_max', max(10, floor(F.n1 / 2)));
[b0, used] = sced_init(Z, F, 'auto', cfg.init_ratio, pen);
R = sced_rule(cfg, used);
best = sced_tune(Z, F, b0, R.gamma_grid, R.kappa_grid, [], fitopt, R.ebic_xi);
r = summary(Z, F, q, best);
r.init_used = used;
r.init_genes = find(b0(q + 1:end) ~= 0)';
r.ebic_xi = R.ebic_xi;  r.gamma_grid = R.gamma_grid;  r.kappa_grid = R.kappa_grid;
r.rule_lasso = R.lasso;
if ~isempty(opt.kappa_wide)
    bw = sced_tune(Z, F, b0, R.gamma_grid, opt.kappa_wide, [], fitopt, R.ebic_xi);
    if bw.ic < best.ic - 1e-12, best = bw; end
    r.wide = summary(Z, F, q, best);
end
end

function r = summary(Z, F, q, best)
% the selection and the unpenalized Fine-Gray model on the selected genes
sel = find(best.beta(q + 1:end) ~= 0);
f = metabric_refit(Z(:, [(1:q)'; q + sel]), F, q);
r = struct('gamma', best.gamma, 'kappa', best.kappa, 'ic', best.ic, 'sel', sel(:)', ...
           'beta', best.beta(q + sel), 'b', f.b, 'se', f.se, 'p', f.p);
end
