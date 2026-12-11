function out = run_sced_cell(id, out_dir, N, design, rule, tau)
%RUN_SCED_CELL  SCED in one cell of the simulation design (PAPER_CELLS).
%
%   out = RUN_SCED_CELL(id)              200 replications, results saved in ./results
%   out = RUN_SCED_CELL(id, out_dir)
%   out = RUN_SCED_CELL(id, out_dir, N)  N replications (quick checks)
%   out = RUN_SCED_CELL(id, out_dir, N, design)   data from the PSH model ('psh', the default,
%                                        Section 3.1) or from cause-specific hazards ('csh',
%                                        Supplementary Section S3.7); see GEN_CR_DATA
%   out = RUN_SCED_CELL(id, out_dir, N, design, rule, tau)   SCED with a tuning rule of
%                                        TUNED_RULES (rule.value = kappa_max, rule.xi; NaN = the
%                                        criterion (9)) on the data sets of the cell, whose
%                                        censoring limit tau is given (RUN_MAIN_CELL)
%
%   SCED as in Sections 2.3-2.4 of the paper: lambda = log(n0); (gamma, kappa) chosen on the
%   candidate set of SCED_DEFAULT_CFG by the EBIC of eq. (10) with xi = 1 (both fixed by the pilot
%   study, RUN_PILOT_CELL: the default rule), or with a rule given (the candidate set gamma (the 4
%   values of the paper) x the values of PRETEST_KAPPA_GRID up to rule.value, and the EBIC with
%   rule.xi); initial value: the unpenalized PSH estimator when it is
%   available (p <= n1 and the Newton iteration converges), otherwise the relaxed LASSO
%   (SCED_INIT); full-coordinate update for p = 10, 40,
%   block-coordinate update (blocks of 10, at most 500 sweeps) for the larger dimensions.
%   Standard errors: Fine-Gray sandwich on the selected set.  Accuracy measures use the true
%   coefficients (design 'psh') or the pseudo-true PSH coefficients (design 'csh', PSEUDO_TRUE).
%   Cells 45-46 run RUN_PATHS_CELL (Figures 4 and 5).
%
%   Saved for cell id with tag T: T.mat (the whole output), T_model.csv, T_coef.csv and
%   T_arrays.mat (numeric arrays, read by the display files); cells 45-46 save
%   T_paths.mat.

if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(design), design = 'psh'; end
if nargin < 5, rule = []; end
if nargin < 6, tau = []; end
c = paper_cells(id);
fprintf('cell %d: %s\n', id, c.tag);
if strcmp(c.schedule, 'paths')               % same data as the matching cell of Table 1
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
    if isnan(xi), xi = log(c.n) / (2 * log(c.p)); end          % criterion (9)
    cfg.gamma_grid = def.gamma_grid;
    cfg.kappa_grid = K(K <= rule.value + 1e-12);
    cfg.ebic_xi = xi;
end
if ~isempty(tau), cfg.tau = tau; end
out = sced_sim(cfg);

a = struct();
for f = {'Beta', 'truth', 'tau', 'act', 'beta_hat', 'se', 'beta_init', 'init_used', 'beta_oracle', ...
         'se_oracle', 'gamma', 'kappa', 'iter', 'converged', 'kkt', 'censoring_rate', 'runtime', 'fit_time'}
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
