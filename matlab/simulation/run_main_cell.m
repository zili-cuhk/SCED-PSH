function a = run_main_cell(id, out_dir, N, design, sced_dir, pre_dir)
%RUN_MAIN_CELL  SCED with the tuning rule chosen for its setting on pre-test data
%   (SCED_RULE=tuned).
%
%   a = RUN_MAIN_CELL(id, out_dir, N, design, sced_dir, pre_dir)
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
