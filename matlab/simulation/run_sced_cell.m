function out = run_sced_cell(id, out_dir, N, design, rule, tau)
%RUN_SCED_CELL  SCED in one cell of PAPER_CELLS.
%
%   out = RUN_SCED_CELL(id)
%   out = RUN_SCED_CELL(id, out_dir, N, design)              design 'psh' (default) or 'csh'
%   out = RUN_SCED_CELL(id, out_dir, N, design, rule, tau)   a rule of TUNED_RULES

if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(design), design = 'psh'; end
if nargin < 5, rule = []; end
if nargin < 6, tau = []; end
c = paper_cells(id);
fprintf('cell %d: %s\n', id, c.tag);
if strcmp(c.schedule, 'paths')
    cells = paper_cells();
    j = find(arrayfun(@(d) strcmp(d.schedule, 'full') && d.case_ == c.case_ && d.n == c.n && ...
                      d.p == c.p && d.rho == c.rho && d.cr == c.cr, cells), 1);
    out = run_paths_cell(c.n, c.p, c.rho, c.cr, c.signal, N, j, out_dir, c.tag, design);
    return;
end
cfg = struct('n', c.n, 'p', c.p, 'rho', c.rho, 'signal', c.signal, 'target_cr', c.cr, 'N', N, ...
             'seed', id, 'model', design, 'schedule', c.schedule, 'init', 'auto', ...
             'ebic_xi_alt', [], 'save_results', true, 'out_dir', out_dir, 'tag', c.tag, ...
             'verbose', true, 'print_every', 10);
if strcmp(c.schedule, 'block')
    cfg.block_size = 10;
    cfg.maxit = 500;
end
if ~isempty(rule)
    def = sced_default_cfg();
    K = pretest_kappa_grid();
    xi = rule.xi;
    if isnan(xi), xi = log(c.n) / (2 * log(c.p)); end
    cfg.gamma_grid = def.gamma_grid;
    cfg.kappa_grid = K(K <= rule.value + 1e-12);
    cfg.ebic_xi = xi;
    cfg.gamma_grid_lasso = [];
end
if ~isempty(tau), cfg.tau = tau; end
out = sced_sim(cfg);

a = struct();
for f = {'Beta', 'truth', 'tau', 'act', 'beta_hat', 'se', 'beta_init', 'init_used', 'beta_oracle', ...
         'se_oracle', 'gamma', 'kappa', 'iter', 'converged', 'kkt', 'censoring_rate', 'runtime', 'fit_time', ...
         'rule_lasso', 'ebic_xi_used'}
    a.(f{1}) = out.(f{1});
end
a.converged = double(a.converged);
a.cell = id;  a.n = c.n;  a.p = c.p;  a.rho = c.rho;  a.target_cr = c.cr;  a.signal = c.signal;
a.case_ = c.case_;  a.schedule = c.schedule;  a.model = design;
if ~isempty(rule)
    a.rule_kappa_max = rule.value;  a.rule_xi = rule.xi;  a.rule_label = rule.label;
    a.rule_default = double(rule.default);  a.rule_pre_Pcorr = rule.Pcorr;
    a.rule_pre_FP = rule.FP;  a.rule_pre_FN = rule.FN;  a.rule_pre_N = rule.N;
end
save(fullfile(out_dir, [c.tag '_arrays.mat']), '-struct', 'a', '-v7');
end
