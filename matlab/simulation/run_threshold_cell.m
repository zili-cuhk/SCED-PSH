function res = run_threshold_cell(id, out_dir, N, thr_list, design)
%RUN_THRESHOLD_CELL  Threshold sensitivity of GSELO in its authors' code (Supplementary Table S7)
%   in simulation cell ID of PAPER_CELLS (cells 13-44, Tables 1-2).
%
%   GSELO in its authors' code (CMP_GSELO) is fitted on the data sets of Tables 1-2: the same
%   random stream as RUN_COMPETITORS_CELL and SCED_SIM (seed id, substream r for replication r),
%   the same initial value (SCED_INIT) and the authors' theta grid.  Its LQA path does not depend
%   on the threshold, so
%   the path is computed once and thresholded at each value t of thr_list (|b| < t set to zero),
%   with theta chosen by the same criterion (SCED_IC) for each t (CMP_GSELO, option thr_list).
%   The column for t = 2e-4, the authors' threshold, is GSELO of Tables 1-2 (checked by TableS7.m).
%   SCED needs no threshold: its zeros come from the KKT screening of Algorithm 1, so it is not
%   refitted.
%
%   res = RUN_THRESHOLD_CELL(id)                       200 replications, ./results/threshold
%   res = RUN_THRESHOLD_CELL(id, out_dir, N, thr_list, design)
%     thr_list default: 1e-5, 2e-5, ..., 9e-5, 1e-4, 2e-4, ..., 9e-4, 1e-3 (19 values)
%     design   default 'psh' (data from the PSH model), or 'csh' (cause-specific hazards)
%
%   Saved: GSELO_THR_<tag>_arrays.mat with thr_list (1 x K), beta_thr (p x N x K), theta_thr
%   (N x K), censoring_rate, fit_time, and the design (Beta, truth, act, tau, n, p, rho,
%   target_cr, signal, cell, tag).
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'threshold'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(thr_list), thr_list = [(1:9) * 1e-5, (1:9) * 1e-4, 1e-3]; end
if nargin < 5 || isempty(design), design = 'psh'; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
if ~strcmp(c.schedule, 'full')
    error('run_threshold_cell: cell %d is not a cell of Tables 1-2 (cells 13-44).', id);
end
n = c.n;  p = c.p;
if strcmp(c.signal, 'weak'), amp = 0.5; else, amp = 1.0; end
Beta = amp * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
cfg = sced_default_cfg();
cfg.model = design;
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = calibrate_tau(Beta, Beta2, cfg.model, cfg.p0, Sigma, c.cr, 2e5, id + 1e6);
truth = pseudo_true(Beta, Beta2, cfg.model, cfg.p0, Sigma, tau, 2e5, id + 2e6);
act = find(Beta ~= 0);
inact = setdiff((1:p)', act);
tl = thr_list(:)';
K = numel(tl);
fprintf('cell %d: %s, GSELO with %d thresholds, N = %d\n', id, c.tag, K, N);

Bt = zeros(p, N, K);  tht = zeros(N, K);  cr = zeros(1, N);  ftime = zeros(1, N);
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
t_all = tic;
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    t = tic;
    b0 = sced_init(Z, F, 'auto', cfg.init_ratio);
    o = cmp_gselo(Z, F, b0, struct('thr_list', tl));
    ftime(r) = toc(t);
    Bt(:, r, :) = reshape(o.beta_thr, p, 1, K);
    tht(r, :) = o.lambda_thr;
    if mod(r, 50) == 0 || r == N
        fprintf('replication %d / %d  (%.1f s so far)\n', r, N, toc(t_all));
    end
end

pc = zeros(K, 1);  fp = zeros(K, 1);  fn = zeros(K, 1);
for q = 1:K
    nz = Bt(:, :, q) ~= 0;
    pc(q) = 100 * mean(all(nz(act, :), 1) & ~any(nz(inact, :), 1));
    fp(q) = mean(sum(nz(inact, :), 1));
    fn(q) = mean(sum(~nz(act, :), 1));
end
T = table(tl(:), pc, fp, fn, 'VariableNames', {'threshold', 'Pcorr', 'FP', 'FN'});
disp(T);
a = struct('method', 'GSELO', 'cell', id, 'tag', c.tag, 'n', n, 'p', p, 'rho', c.rho, ...
           'target_cr', c.cr, 'signal', c.signal, 'Beta', Beta, 'truth', truth, 'act', act, ...
           'tau', tau, 'thr_list', tl, 'beta_thr', Bt, 'theta_thr', tht, 'censoring_rate', cr, ...
           'fit_time', ftime, 'N', N, 'model', design);
save(fullfile(out_dir, sprintf('GSELO_THR_%s_arrays.mat', c.tag)), '-struct', 'a', '-v7');
res = struct('tag', c.tag, 'cell', id, 'table', T, 'censoring_rate', cr);
end
