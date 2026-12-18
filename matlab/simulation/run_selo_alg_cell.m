function a = run_selo_alg_cell(id, subs, out_dir)
%RUN_SELO_ALG_CELL  GSELO and LSELO, each by the authors' code and by coordinate descent, on the
%   data sets of cell id (SeloAlgStudy).
%
%   a = RUN_SELO_ALG_CELL(id, subs, out_dir)
c = paper_cells(id);
if ~any(strcmp(c.schedule, {'full', 'block'}))
    error('run_selo_alg_cell:cell', 'Cells 1-44 only.');
end
subs = subs(:)';
N = numel(subs);
n = c.n;  p = c.p;
if strcmp(c.signal, 'weak'), amp = 0.5; else, amp = 1.0; end
Beta = amp * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
cfg = sced_default_cfg();
cfg.model = 'psh';
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = calibrate_tau(Beta, Beta2, cfg.model, cfg.p0, Sigma, c.cr, 2e5, id + 1e6);
truth = pseudo_true(Beta, Beta2, cfg.model, cfg.p0, Sigma, tau, 2e5, id + 2e6);
act = find(Beta ~= 0);
inact = setdiff((1:p)', act);
variants = {'GSELO-LQA', 'GSELO-CD', 'LSELO-LQA', 'LSELO-CD'};
V = numel(variants);
fprintf('GSELO and LSELO by two algorithms, cell %d: %s, substreams %d-%d\n', id, c.tag, ...
        min(subs), max(subs));
B = zeros(p, N, V);
T = zeros(V, N);
used = zeros(1, N);
cr = zeros(1, N);
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
t_all = tic;
for r = 1:N
    stream.Substream = subs(r);
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    t0 = tic;
    [b0, used(r)] = sced_init(Z, F, 'auto', cfg.init_ratio);
    tinit = toc(t0);
    t = tic;  o = cmp_gselo(Z, F, b0);  T(1, r) = toc(t) + tinit;  B(:, r, 1) = o.beta;
    t = tic;  o = cmp_fit(Z, F, 'gselo');  T(2, r) = toc(t);  B(:, r, 2) = o.beta;
    t = tic;  o = cmp_lselo(Z, F, b0);  T(3, r) = toc(t) + tinit;  B(:, r, 3) = o.beta;
    t = tic;  o = cmp_fit(Z, F, 'lselo');  T(4, r) = toc(t);  B(:, r, 4) = o.beta;
    if mod(r, 5) == 0 || r == N
        fprintf('replication %d / %d  (%.1f s so far)\n', r, N, toc(t_all));
    end
end
correct = false(N, V);
Pc = zeros(1, V);  MSE = Pc;  FP = Pc;  FN = Pc;  Size = Pc;
for v = 1:V
    nz = B(:, :, v) ~= 0;
    correct(:, v) = (all(nz(act, :), 1) & ~any(nz(inact, :), 1))';
    D = B(:, :, v) - truth;
    Pc(v) = 100 * mean(correct(:, v));
    MSE(v) = mean(sum(D .* (Sigma * D), 1));
    FP(v) = mean(sum(nz(inact, :), 1));
    FN(v) = mean(sum(~nz(act, :), 1));
    Size(v) = mean(sum(nz, 1));
end
a = struct('variants', {variants}, 'B', B, 'time', T, 'init_used', used, 'censoring_rate', cr, ...
           'Pcorr', Pc, 'MSE', MSE, 'FP', FP, 'FN', FN, 'Size', Size, 'correct', correct, ...
           'truth', truth, 'act', act, 'tau', tau, 'substreams', subs, 'cell', id, 'tag', c.tag, ...
           'n', n, 'p', p, 'rho', c.rho, 'cr', c.cr, 'case_', c.case_, 'N', N);
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
save(fullfile(out_dir, sprintf('%s_seloalg_%d_%d.mat', c.tag, min(subs), max(subs))), '-struct', ...
     'a', '-v7');
for v = 1:V
    fprintf('  %-10s Pcorr %5.1f  FP %5.3f  FN %5.3f  MSE %.4f  time %.2f s\n', variants{v}, Pc(v), ...
            FP(v), FN(v), MSE(v), mean(T(v, :)));
end
end
