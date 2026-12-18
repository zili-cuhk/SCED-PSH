function res = run_lam_cell(id, out_dir, N, main_dir)
%RUN_LAM_CELL  SCED with lambda = C log(n0) and with the relaxed LASSO start in cell id
%   (Table S13).
%
%   res = RUN_LAM_CELL(id)
%   res = RUN_LAM_CELL(id, out_dir, N, main_dir)
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'lam'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4, main_dir = ''; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
if ~strcmp(c.schedule, 'full')
    error('run_lam_cell:cell', 'cell %d is not a setting of Tables 1-2.', id);
end
def = sced_default_cfg();
G0 = def.gamma_grid;
K0 = def.kappa_grid;
Cs = [0.25 0.5 2 4];
Cv = [Cs, Cs, 1];
resc = [true(1, 4), false(1, 4), false];
init = [repmat({'auto'}, 1, 8), {'lasso'}];
nv = numel(Cv);

tau = [];
if ~isempty(main_dir)
    f = fullfile(main_dir, [c.tag '_arrays.mat']);
    if exist(f, 'file') == 2
        s = load(f, 'tau');
        tau = s.tau;
    end
end
fprintf('cell %d (psh): %s, constant in lambda and initial value, N = %d\n', id, c.tag, N);

B = zeros(c.p, N, nv);
gam = nan(N, nv);  kap = nan(N, nv);  conv = zeros(N, nv);  iters = zeros(N, nv);
used = zeros(N, nv);  cr = zeros(N, nv);
out = [];
for v = 1:nv
    t = tic;
    cfg = struct('n', c.n, 'p', c.p, 'rho', c.rho, 'signal', c.signal, 'target_cr', c.cr, ...
                 'N', N, 'seed', id, 'model', 'psh', 'schedule', c.schedule, 'init', init{v}, ...
                 'lambda_mult', Cv(v), 'tau', tau, 'do_cov', false, 'oracle', false, ...
                 'verbose', false, 'save_results', false, 'gamma_grid_lasso', []);
    if resc(v)
        cfg.gamma_grid = G0 / sqrt(Cv(v));
        cfg.kappa_grid = K0 / Cv(v);
    end
    out = sced_sim(cfg);
    B(:, :, v) = out.beta_hat;
    gam(:, v) = out.gamma(:);  kap(:, v) = out.kappa(:);
    conv(:, v) = double(out.converged(:));  iters(:, v) = out.iter(:);
    used(:, v) = out.init_used(:);  cr(:, v) = out.censoring_rate(:);
    fprintf('variant %d (C = %g, %s candidate set, initial value %s): Pcorr %.3f, %.1f s\n', v, ...
            Cv(v), ternary(resc(v), 'rescaled', 'paper''s'), init{v}, out.table_model.Pcorr(1), toc(t));
end

res = struct('C', Cv, 'rescaled', resc, 'init', {init}, 'beta', B, 'gamma', gam, 'kappa', kap, ...
             'converged', conv, 'iter', iters, 'init_used', used, 'censoring_rate', cr, ...
             'gamma_grid0', G0, 'kappa_grid0', K0, 'Beta', out.Beta, 'truth', out.truth, ...
             'act', out.act, 'tau', out.tau, 'n', c.n, 'p', c.p, 'rho', c.rho, 'target_cr', c.cr, ...
             'signal', c.signal, 'case_', c.case_, 'cell', id, 'tag', c.tag, 'model', 'psh', 'N', N);
save(fullfile(out_dir, [c.tag '_lam.mat']), '-struct', 'res', '-v7');
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
