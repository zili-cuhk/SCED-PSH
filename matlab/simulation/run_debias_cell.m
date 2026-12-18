function res = run_debias_cell(id, out_dir, N, fit_dir)
%RUN_DEBIAS_CELL  Debiased intervals of Hou, Bradic and Xu (2019) in cell id (Table S21).
%
%   res = RUN_DEBIAS_CELL(id, out_dir, N, fit_dir)
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'debias'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(fit_dir), fit_dir = fullfile(pwd, 'results', 'psh'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
f = fullfile(fit_dir, [c.tag '_arrays.mat']);
if exist(f, 'file') ~= 2
    error('run_debias_cell:noFit', 'the SCED results of cell %d (%s) are missing', id, f);
end
a = load(f);
n = c.n;  p = c.p;
N = min(N, numel(a.censoring_rate));
cfg = sced_default_cfg();
Beta = a.Beta;
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = a.tau;
fprintf('cell %d (psh): %s, debiased intervals of Hou, Bradic and Xu, N = %d\n', id, c.tag, N);

b = nan(p, N);  se = nan(p, N);  lo = nan(p, N);  hi = nan(p, N);  bl = nan(p, N);
lamn = nan(p, N);  mu = nan(1, N);  tm = nan(1, N);  cr = zeros(1, N);
fstream = RandStream('mrg32k3a', 'Seed', id + 5e6);
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, 'psh', cfg.p0, tau);
    cr(r) = 1 - mean(Delta);
    fstream.Substream = r;
    folds = mod(randperm(fstream, n), 10)' + 1;
    t0 = tic;
    o = hbx_debias(X, Delta, Iota, Z, folds, folds);
    tm(r) = toc(t0);
    b(:, r) = o.b;  se(:, r) = o.se;  lo(:, r) = o.lo;  hi(:, r) = o.hi;  bl(:, r) = o.b_lasso;
    lamn(:, r) = o.lam_node;  mu(r) = o.mu;
    if mod(r, 20) == 0
        fprintf('replication %d / %d (%.1f s per data set)\n', r, N, mean(tm(1:r)));
    end
end
check_cr = max(abs(cr(:) - reshape(a.censoring_rate(1:N), [], 1)));
fprintf('check: censoring rates %.3g\n', check_cr);
res = struct('b', b, 'se', se, 'lo', lo, 'hi', hi, 'b_lasso', bl, 'lam_node', lamn, 'mu', mu, ...
             'time', tm, 'Beta', Beta, 'truth', a.truth, 'act', a.act(:), 'tau', tau, 'n', n, 'p', p, ...
             'rho', c.rho, 'target_cr', c.cr, 'signal', c.signal, 'case_', c.case_, 'cell', id, ...
             'tag', c.tag, 'model', 'psh', 'censoring_rate', cr, 'check_cr', check_cr, 'N', N);
save(fullfile(out_dir, [c.tag '_debias.mat']), '-struct', 'res', '-v7');
end
