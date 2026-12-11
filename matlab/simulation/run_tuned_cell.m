function res = run_tuned_cell(id, out_dir, N, main_dir, pre_dir)
%RUN_TUNED_CELL  SCED with its tuning rule chosen separately for one setting on that setting's
%   pre-test data (Supplementary Section S3.11, Table S15), applied to the data sets of Tables 1-2.
%   The competing methods are treated in the same way by RUN_TUNED_COMP_CELL.
%
%   res = RUN_TUNED_CELL(id, out_dir, N, main_dir, pre_dir)
%     id       cell 13, ..., 44 of PAPER_CELLS (data from the PSH model)
%     out_dir  results folder (default ./results/psh/tuned)
%     N        replications (default 200: the data sets of Tables 1-2, substreams 1-200)
%     main_dir folder with <tag>_arrays.mat of RUN_SCED_CELL (its censoring limit tau is reused,
%              and its estimates are compared with the tuned run when the chosen rule is the
%              paper's)
%     pre_dir  folder with <tag>_pretest.mat of RUN_PRETEST_CELL
%
%   The rule (kappa_max and the criterion) is chosen by TUNED_RULES; SCED is then run as in
%   RUN_SCED_CELL with the candidate set gamma (the 4 values of the paper) x kappa up to kappa_max
%   and the EBIC with the rule's xi ((9): xi = log(n) / (2 log(p))).  No standard errors.
%   Saved: out_dir/<tag>_tuned.mat with beta_hat (p x N), gamma, kappa, converged, iter, the rule
%   (rule_value = rule_kappa_max, rule_xi (NaN = (9)), rule_label, rule_default, and its pre-test
%   Pcorr, FP, FN), the 30 rules compared (pre_value, pre_xi, pre_label, pre_Pcorr, pre_FP,
%   pre_FN), the design and check_main (largest absolute difference from RUN_SCED_CELL when the
%   rule is the paper's, NaN otherwise; it must be 0).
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
if isnan(xi), xi = log(c.n) / (2 * log(c.p)); end          % criterion (9)
cfg = struct('n', c.n, 'p', c.p, 'rho', c.rho, 'signal', c.signal, 'target_cr', c.cr, ...
             'N', N, 'seed', id, 'model', 'psh', 'schedule', c.schedule, 'init', 'auto', ...
             'tau', tau, 'ebic_xi', xi, 'ebic_xi_alt', [], 'do_cov', false, ...
             'oracle', false, 'verbose', false, 'save_results', false);
cfg.gamma_grid = def.gamma_grid;
cfg.kappa_grid = K(K <= rule.value + 1e-12);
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
