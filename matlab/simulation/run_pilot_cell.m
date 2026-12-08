function a = run_pilot_cell(id, out_dir, subs, design)
%RUN_PILOT_CELL  Pilot study for the SCED candidate set (Supplementary Section S3.4) in one cell.
%
%   a = RUN_PILOT_CELL(id)                  cell id = 1, ..., 44 of PAPER_CELLS, 40 data sets
%   a = RUN_PILOT_CELL(id, out_dir, subs)   results in out_dir/pilot; data sets from substreams subs
%   a = RUN_PILOT_CELL(id, out_dir, subs, design)   design of the data, 'csh' (the default: the
%                                           pilot study of the paper used data from
%                                           cause-specific hazards) or 'psh'
%
%   The data sets come from substreams 201-240 of the cell's random-number stream; the simulation
%   study uses substreams 1-200, so the pilot data are independent of the reported results.
%   SCED is fitted as in RUN_SCED_CELL on the full grid PILOT_FULL_GRID (6 values of gamma x 8 of
%   kappa), and the loss, the criterion value, the numbers of false positives and false negatives
%   and the model size are kept for every grid point, so that Table S6 (TableS6.m) can compare
%   candidate sets (subsets of the grid) on the same fits.  Saved: out_dir/pilot/<tag>_pilot.mat.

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
