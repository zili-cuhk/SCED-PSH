function res = run_tuned_cell(id, out_dir, N, main_dir, pre_dir)
%RUN_TUNED_CELL  SCED with its tuning rule chosen on the pre-test data of cell id (Table S15).
%
%   res = RUN_TUNED_CELL(id, out_dir, N, main_dir, pre_dir)
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'tuned'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4, main_dir = ''; end
if nargin < 5 || isempty(pre_dir), pre_dir = fullfile(fileparts(out_dir), 'pretest'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
c = paper_cells(id);
if ~strcmp(c.schedule, 'full')
    error('run_tuned_cell:cell', 'cell %d is not a setting of Tables 1-2.', id);
end
a = load(fullfile(pre_dir, [c.tag '_pretest.mat']));
[rule, T] = tuned_rules(a);
fprintf('cell %d (psh): %s, rule chosen on %d pre-test data sets: %s (pre-test Pcorr %.1f%%)\n', ...
        id, c.tag, rule.N, rule.label, rule.Pcorr);

main = [];  tau = [];
if ~isempty(main_dir)
    f = fullfile(main_dir, [c.tag '_arrays.mat']);
    if exist(f, 'file') == 2
        main = load(f, 'tau', 'beta_hat');
        tau = main.tau;
    end
end
def = sced_default_cfg();
K = pretest_kappa_grid();
xi = rule.xi;
if isnan(xi), xi = log(c.n) / (2 * log(c.p)); end
cfg = struct('n', c.n, 'p', c.p, 'rho', c.rho, 'signal', c.signal, 'target_cr', c.cr, ...
             'N', N, 'seed', id, 'model', 'psh', 'schedule', c.schedule, 'init', 'auto', ...
             'tau', tau, 'ebic_xi', xi, 'ebic_xi_alt', [], 'do_cov', false, ...
             'oracle', false, 'verbose', false, 'save_results', false);
cfg.gamma_grid = def.gamma_grid;
cfg.kappa_grid = K(K <= rule.value + 1e-12);
cfg.gamma_grid_lasso = [];
t = tic;
out = sced_sim(cfg);
fprintf('tuned SCED: Pcorr %.3f, %.1f s\n', out.table_model.Pcorr(1), toc(t));

check_main = NaN;
if rule.default && ~isempty(main) && isequal(size(main.beta_hat), size(out.beta_hat))
    check_main = max(abs(out.beta_hat(:) - main.beta_hat(:)));
end

res = struct('beta_hat', out.beta_hat, 'gamma', out.gamma, 'kappa', out.kappa, ...
             'converged', double(out.converged), 'iter', out.iter, ...
             'method', 'SCED', 'rule_value', rule.value, 'rule_kappa_max', rule.value, ...
             'rule_xi', rule.xi, 'rule_label', rule.label, 'rule_default', rule.default, ...
             'rule_pre_Pcorr', rule.Pcorr, 'rule_pre_FP', rule.FP, 'rule_pre_FN', rule.FN, ...
             'pre_N', rule.N, 'pre_value', [T.value], 'pre_xi', [T.xi], ...
             'pre_label', {{T.label}}, 'pre_Pcorr', [T.Pcorr], 'pre_FP', [T.FP], ...
             'pre_FN', [T.FN], 'Beta', out.Beta, 'truth', out.truth, 'act', out.act, ...
             'tau', out.tau, 'censoring_rate', out.censoring_rate, 'n', c.n, 'p', c.p, ...
             'rho', c.rho, 'target_cr', c.cr, 'signal', c.signal, 'case_', c.case_, 'cell', id, ...
             'tag', c.tag, 'model', 'psh', 'N', N, 'check_main', check_main);
save(fullfile(out_dir, [c.tag '_tuned.mat']), '-struct', 'res', '-v7');
end
