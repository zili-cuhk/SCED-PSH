function a = run_pretest_cell(id, out_dir, subs, design)
%RUN_PRETEST_CELL  Pre-test data for choosing SCED's tuning rule in one simulation setting
%   (TUNED_RULES): the rule of the main results (RUN_MAIN_CELL) and of Supplementary Table S15.
%
%   a = RUN_PRETEST_CELL(id)                          cell id = 1, ..., 44 of PAPER_CELLS
%   a = RUN_PRETEST_CELL(id, out_dir, subs, design)   results in out_dir/pretest; data sets from
%                                                     substreams subs (default 401-600) of the
%                                                     cell's stream; design 'psh' (default)
%
%   The reported results use substreams 1-200 of the cell's random-number stream and the pilot
%   study substreams 201-240, so the pre-test data are independent of both.  SCED is fitted as in
%   RUN_SCED_CELL (full-coordinate update in cells 13-44; blocks of 10 and at most 500 sweeps in
%   the larger-dimensional cells 1-12) on the candidate set gamma (the 4 values of the paper) x
%   kappa in {0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20, 0.30}, and the loss, criterion
%   value, numbers of false
%   positives and false negatives and model size are kept for every grid point, so that
%   TUNED_RULES can compare SCED's 30 tuning rules (TUNING_GRID) on the same fits.  The competing
%   methods are compared on the same pre-test data sets by RUN_TUNED_COMP_CELL.
%   Saved: out_dir/pretest/<tag>_pretest.mat.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh'); end
if nargin < 3 || isempty(subs), subs = 401:600; end
if nargin < 4 || isempty(design), design = 'psh'; end
c = paper_cells(id);
if ~any(strcmp(c.schedule, {'full', 'block'}))
    error('run_pretest_cell:cell', 'cell %d is not a simulation setting (cells 1-44).', id);
end
fprintf('pre-test, cell %d (%s): %s, substreams %d-%d\n', id, design, c.tag, min(subs), max(subs));
def = sced_default_cfg();
cfg = struct('n', c.n, 'p', c.p, 'rho', c.rho, 'signal', c.signal, 'target_cr', c.cr, ...
             'N', numel(subs), 'substreams', subs, 'seed', id, 'model', design, ...
             'schedule', c.schedule, 'init', 'auto', 'ebic_xi_alt', [], 'keep_path', true, ...
             'do_cov', false, 'oracle', false, 'save_results', false, 'verbose', true, ...
             'print_every', 50);
if strcmp(c.schedule, 'block')                  % as RUN_SCED_CELL
    cfg.block_size = 10;
    cfg.maxit = 500;
end
cfg.gamma_grid = def.gamma_grid;
cfg.kappa_grid = pretest_kappa_grid();
out = sced_sim(cfg);

a = struct('path_ic', out.path_ic, 'path_loss', out.path_loss, 'path_fp', out.path_fp, ...
           'path_fn', out.path_fn, 'path_df', out.path_df, 'path_gamma', out.path_gamma, ...
           'path_kappa', out.path_kappa, 'substreams', subs, ...
           'censoring_rate', out.censoring_rate, 'cell', id, 'n', c.n, 'p', c.p, 'rho', c.rho, ...
           'target_cr', c.cr, 'case_', c.case_, 'signal', c.signal, 'tag', c.tag, 'model', design);
pdir = fullfile(out_dir, 'pretest');
if ~exist(pdir, 'dir'), mkdir(pdir); end
save(fullfile(pdir, [c.tag '_pretest.mat']), '-struct', 'a', '-v7');
end
