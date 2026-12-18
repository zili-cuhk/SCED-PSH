function a = run_pretest_cell(id, out_dir, subs, design)
%RUN_PRETEST_CELL  SCED on the pre-test data of cell id (substreams 401-600).
%
%   a = RUN_PRETEST_CELL(id)
%   a = RUN_PRETEST_CELL(id, out_dir, subs, design)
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
if strcmp(c.schedule, 'block')
    cfg.block_size = 10;
    cfg.maxit = 500;
end
cfg.gamma_grid = def.gamma_grid;
cfg.kappa_grid = pretest_kappa_grid();
cfg.gamma_grid_lasso = [];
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
