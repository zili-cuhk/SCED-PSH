function a = run_pilot_cell(id, out_dir, subs, design)
%RUN_PILOT_CELL  Pilot study for SCED's candidate set in cell id (Table S6).
%
%   a = RUN_PILOT_CELL(id)
%   a = RUN_PILOT_CELL(id, out_dir, subs, design)    design 'csh' (default) or 'psh'

if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 3 || isempty(subs), subs = 201:240; end
if nargin < 4 || isempty(design), design = 'csh'; end
c = paper_cells(id);
if ~any(strcmp(c.schedule, {'full', 'block'}))
    error('run_pilot_cell:cell', 'The pilot study uses cells 1-44.');
end
fprintf('pilot, cell %d: %s, substreams %d-%d\n', id, c.tag, min(subs), max(subs));
cfg = struct('n', c.n, 'p', c.p, 'rho', c.rho, 'signal', c.signal, 'target_cr', c.cr, ...
             'N', numel(subs), 'substreams', subs, 'seed', id, 'model', design, ...
             'schedule', c.schedule, ...
             'init', 'auto', 'ebic_xi_alt', [], 'keep_path', true, ...
             'do_cov', false, 'oracle', false, 'save_results', false, 'verbose', true, ...
             'print_every', 10);
[cfg.gamma_grid, cfg.kappa_grid] = pilot_full_grid();
cfg.gamma_grid_lasso = [];
if strcmp(c.schedule, 'block')
    cfg.block_size = 10;
    cfg.maxit = 500;
end
out = sced_sim(cfg);

a = struct('path_ic', out.path_ic, 'path_fp', out.path_fp, 'path_fn', out.path_fn, ...
           'path_df', out.path_df, 'path_gamma', out.path_gamma, 'path_kappa', out.path_kappa, ...
           'substreams', subs, 'censoring_rate', out.censoring_rate, 'cell', id, 'n', c.n, ...
           'p', c.p, 'rho', c.rho, 'target_cr', c.cr, 'case_', c.case_, 'signal', c.signal, ...
           'schedule', c.schedule, 'tag', c.tag, 'model', design);
pdir = fullfile(out_dir, 'pilot');
if ~exist(pdir, 'dir'), mkdir(pdir); end
save(fullfile(pdir, [c.tag '_pilot.mat']), '-struct', 'a', '-v7');
end
