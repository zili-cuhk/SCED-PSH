function a = run_main_cell(id, out_dir, N, design, sced_dir, pre_dir)
%RUN_MAIN_CELL  SCED with the tuning rule of its setting: the SCED results reported in Tables 1-3,
%   Figures 3 and 6 and Supplementary Tables S2-S4, S7, S11 and S16.
%
%   a = RUN_MAIN_CELL(id, out_dir, N, design, sced_dir, pre_dir)
%     id        cell 1, ..., 44 of PAPER_CELLS
%     out_dir   results folder (<results>/<design>/main)
%     N         replications (200: substreams 1-200, the data sets of every method)
%     design    'psh' or 'csh' (data from cause-specific hazards, Supplementary Section S3.7)
%     sced_dir  folder with <tag>_arrays.mat of RUN_SCED_CELL for the same design (the default
%               rule): its censoring limit tau is reused, so the data sets are the same
%     pre_dir   folder with <tag>_pretest.mat of RUN_PRETEST_CELL for the PSH design
%
%   The rule (the upper limit kappa_max of kappa in the candidate set and the criterion: the EBIC
%   with xi in {0, 0.25, 0.5, 0.75, 1} or (9)) is chosen by TUNED_RULES on the 200 pre-test data
%   sets of the setting (substreams 401-600, independent of the reported data sets): the rule with
%   the largest percentage of correctly selected models, ties broken by the smaller FP + FN and
%   then by the rule closest to the default rule (kappa <= 0.07, EBIC with xi = 1).  Within each
%   data set (gamma, kappa) is then chosen by the rule's criterion, as in RUN_SCED_CELL.  For the
%   design 'csh' the rule chosen for the same setting on PSH data is used: the PSH model is then
%   only a working model, and the rule is not tuned to the cause-specific data.
%
%   Saved: out_dir/<tag>_arrays.mat as RUN_SCED_CELL, with the rule (rule_kappa_max, rule_xi
%   (NaN = (9)), rule_label, rule_default, rule_pre_Pcorr, rule_pre_FP, rule_pre_FN, rule_pre_N)
%   and check_default: the largest absolute difference from the fits of RUN_SCED_CELL when the
%   chosen rule is the default one (NaN otherwise; it must be 0).
c = paper_cells(id);
if ~any(strcmp(c.schedule, {'full', 'block'}))
    error('run_main_cell:cell', 'cell %d is not a simulation setting (cells 1-44).', id);
end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
pre = load(fullfile(pre_dir, [c.tag '_pretest.mat']));
rule = tuned_rules(pre);
m = load(fullfile(sced_dir, [c.tag '_arrays.mat']), 'tau', 'beta_hat');
fprintf('cell %d (%s): %s, rule chosen on %d pre-test data sets of the PSH design: %s (pre-test Pcorr %.1f%%)\n', ...
        id, design, c.tag, rule.N, rule.label, rule.Pcorr);
run_sced_cell(id, out_dir, N, design, rule, m.tau);
f = fullfile(out_dir, [c.tag '_arrays.mat']);
a = load(f);
a.check_default = NaN;
if rule.default && isequal(size(a.beta_hat), size(m.beta_hat))
    a.check_default = max(abs(a.beta_hat(:) - m.beta_hat(:)));
end
save(f, '-struct', 'a', '-v7');
if isfinite(a.check_default)
    fprintf('default rule chosen: largest difference from the fits of RUN_SCED_CELL %g (must be 0)\n', ...
            a.check_default);
end
end
