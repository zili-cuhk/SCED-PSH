function R = sced_rule(cfg, used)
%SCED_RULE  Candidate set of (gamma, kappa) and xi of SCED's default rule for an initial value.
%
%   R = SCED_RULE(cfg, used)
%     used   code of SCED_INIT; the relaxed-LASSO start (2, 3, 4, 6) has its own rule
%     R.gamma_grid, R.kappa_grid, R.ebic_xi, R.lasso
lasso = any(used == [2 3 4 6]) && isfield(cfg, 'gamma_grid_lasso') && ~isempty(cfg.gamma_grid_lasso);
if lasso
    R = struct('gamma_grid', cfg.gamma_grid_lasso, 'kappa_grid', cfg.kappa_grid_lasso, ...
               'ebic_xi', cfg.ebic_xi_lasso, 'lasso', true);
else
    R = struct('gamma_grid', cfg.gamma_grid, 'kappa_grid', cfg.kappa_grid, ...
               'ebic_xi', cfg.ebic_xi, 'lasso', false);
end
end
