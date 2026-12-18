function a = run_fresh_cell(id, out_dir, xi, subs, design)
%RUN_FRESH_CELL  SCED with its default rule on new data sets of cell id (FRESHSTUDY).
%
%   a = RUN_FRESH_CELL(id, out_dir, xi, subs, design)

if nargin < 5 || isempty(design), design = 'psh'; end
if ~any(strcmp(design, {'psh', 'csh'}))
    error('run_fresh_cell:design', 'The design must be ''psh'' or ''csh''.');
end
subs = subs(:)';
c = paper_cells(id);
if ~any(strcmp(c.schedule, {'full', 'block'}))
    error('run_fresh_cell:cell', 'Cells 1-44 only.');
end
fprintf('SCED, cell %d (%s data): %s, substreams %d-%d, xi = %g\n', id, upper(design), c.tag, ...
        min(subs), max(subs), xi);
t0 = tic;
cfg = struct('n', c.n, 'p', c.p, 'rho', c.rho, 'signal', c.signal, 'target_cr', c.cr, ...
             'N', numel(subs), 'substreams', subs, 'seed', id, 'model', design, ...
             'schedule', c.schedule, 'init', 'auto', 'ebic_xi', xi, 'ebic_xi_alt', [0.5 0.75 1], ...
             'save_results', false, 'verbose', false);
if strcmp(c.schedule, 'block')
    cfg.block_size = 10;
    cfg.maxit = 500;
end
out = sced_sim(cfg);

a = struct();
for f = {'Beta', 'truth', 'tau', 'act', 'beta_hat', 'se', 'beta_init', 'init_used', 'beta_oracle', ...
         'se_oracle', 'gamma', 'kappa', 'iter', 'converged', 'kkt', 'censoring_rate', 'runtime', ...
         'fit_time', 'rule_lasso', 'ebic_xi_used', 'ebic_xi_alt', 'beta_alt', 'substreams'}
    a.(f{1}) = out.(f{1});
end
a.converged = double(a.converged);
a.cell = id;  a.n = c.n;  a.p = c.p;  a.rho = c.rho;  a.target_cr = c.cr;  a.signal = c.signal;
a.case_ = c.case_;  a.schedule = c.schedule;  a.model = design;  a.locked_xi = xi;
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
save(fullfile(out_dir, [c.tag '_arrays.mat']), '-struct', 'a', '-v7');
fprintf('  %.0f s\n', toc(t0));
end
