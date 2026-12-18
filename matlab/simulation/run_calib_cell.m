function res = run_calib_cell(id, out_dir, N, fit_dir, alphas, Bboot, nbig)
%RUN_CALIB_CELL  SCED with the error-calibrated screening threshold in cell id (Tables S19-S20).
%
%   res = RUN_CALIB_CELL(id, out_dir, N, fit_dir)
%   res = RUN_CALIB_CELL(id, out_dir, N, fit_dir, alphas, Bboot, nbig)
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'calib'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(fit_dir), fit_dir = fullfile(pwd, 'results', 'psh'); end
if nargin < 5 || isempty(alphas), alphas = [0.05 0.2]; end
if nargin < 6 || isempty(Bboot), Bboot = 2000; end
if nargin < 7 || isempty(nbig), nbig = 1e5; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
if ~strcmp(c.schedule, 'full')
    error('run_calib_cell:schedule', 'the calibrated threshold assumes the full-coordinate update (cells 13-44)');
end
f = fullfile(fit_dir, [c.tag '_arrays.mat']);
if exist(f, 'file') ~= 2
    error('run_calib_cell:noFit', 'the SCED results of cell %d (%s) are missing', id, f);
end
a = load(f);
n = c.n;  p = c.p;
N = min(N, size(a.beta_hat, 2));
cfg = sced_default_cfg();
Beta = a.Beta;
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = a.tau;
act = a.act(:);
gams = cfg.gamma_grid;
na = numel(alphas);
fprintf('cell %d (psh): %s, SCED with the calibrated threshold, alpha = %s, N = %d\n', id, c.tag, ...
        mat2str(alphas), N);

sb = RandStream('mt19937ar', 'Seed', id + 3e6);
prev = RandStream.setGlobalStream(sb);
Zb = randn(nbig, p) * Rchol;
[Xb, Db, Ib] = gen_cr_data(Zb, Beta, Beta2, 'psh', cfg.p0, tau);
RandStream.setGlobalStream(prev);
Fb = fg_prepare(Xb, Db, Ib);
proj = containers.Map('KeyType', 'char', 'ValueType', 'any');

nan3 = nan(p, N, na);
bhat = zeros(p, N, na);  supp1 = false(p, N, na);
est = nan3;  se = nan3;  nlo = nan3;  nhi = nan3;  lo = nan3;  hi = nan3;  pv = nan3;  pvn = nan3;
target = nan3;
nan2 = nan(N, na);
gam_sel = nan2;  kap_sel = nan2;  qs = nan2;  t1 = nan2;
entered = false(N, na);  fitok = false(N, na);  done = false(N, na);  in_event = false(N, na);
contains = false(N, na);
binit = zeros(p, N);  init_mle = false(1, N);
cr = zeros(1, N);  dinit = 0;
bstream = RandStream('mrg32k3a', 'Seed', id + 4e6);
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, 'psh', cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    [b0, used] = sced_init(Z, F);
    binit(:, r) = b0;
    dinit = max(dinit, max(abs(b0 - a.beta_init(:, r))));
    init_mle(r) = used == 1;
    if ~init_mle(r), continue; end
    lam = log(max(F.n0, 2));
    opt = struct('blocks', {{(1:p)'}}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                 'maxit', cfg.maxit, 'df_max', max(10, floor(F.n1 / 2)));
    bstream.Substream = r;
    E = randn(bstream, n, Bboot);
    for ia = 1:na
        [kap, q] = sced_calib_threshold(Z, F, b0, lam, alphas(ia), struct('E', E, 't0', cfg.t0));
        qs(r, ia) = q;  kap_sel(r, ia) = kap;
        best_ic = inf;  bb = [];  ib = [];  gb = NaN;
        for g = gams
            [b, info] = sced_fit(Z, F, b0, lam, kap, g ^ (-2), opt);
            ic = sced_ebic(info.loss, nnz(b), n, p, cfg.ebic_xi);
            if info.dense, ic = inf; end
            if ic < best_ic - 1e-12
                best_ic = ic;  bb = b;  ib = info;  gb = g;
            end
        end
        if isempty(bb), continue; end
        fitok(r, ia) = true;
        gam_sel(r, ia) = gb;
        bhat(:, r, ia) = bb;
        supp1(:, r, ia) = ib.supp1;
        t1(r, ia) = max(ib.t1);
        entered(r, ia) = any(bb ~= 0 & ~ib.supp1(:));
        if ~any(bb), continue; end
        o = si_sced(Z, F, bb, lam, kap, ib.t);
        S = o.S;
        in_event(r, ia) = o.in_event;
        contains(r, ia) = all(ismember(act, S));
        if contains(r, ia)
            tg = a.truth(S);
        else
            key = sprintf('%d,', S);
            if ~isKey(proj, key), proj(key) = psh_newton(Zb(:, S), Fb); end
            tg = proj(key);
        end
        est(S, r, ia) = o.W;  se(S, r, ia) = o.se;  nlo(S, r, ia) = o.naive_lo;
        nhi(S, r, ia) = o.naive_hi;  lo(S, r, ia) = o.lo;  hi(S, r, ia) = o.hi;
        pv(S, r, ia) = o.pval;  pvn(S, r, ia) = o.pval_naive;  target(S, r, ia) = tg(:);
        done(r, ia) = true;
    end
    if mod(r, 20) == 0
        fprintf('replication %d / %d\n', r, N);
    end
end
check_cr = max(abs(cr(:) - reshape(a.censoring_rate(1:N), [], 1)));
check_init = dinit;
fprintf('checks: censoring rates %.3g, recomputed vs saved initial values %.3g; %d of %d with the unpenalized initial value; %d projections\n', ...
        check_cr, check_init, sum(init_mle), N, proj.Count);

res = struct('alphas', alphas, 'beta_hat', bhat, 'supp1', supp1, 'est', est, 'se', se, ...
             'naive_lo', nlo, 'naive_hi', nhi, 'lo', lo, 'hi', hi, 'pval', pv, 'pval_naive', pvn, ...
             'target', target, 'gamma', gam_sel, 'kappa', kap_sel, 'q', qs, 't1', t1, ...
             'entered', entered, 'fitok', fitok, 'done', done, 'in_event', in_event, ...
             'contains_truth', contains, 'beta_init', binit, 'init_mle', init_mle, ...
             'Beta', Beta, 'truth', a.truth, 'act', act, 'tau', tau, 'n', n, 'p', p, ...
             'rho', c.rho, 'target_cr', c.cr, 'signal', c.signal, 'case_', c.case_, 'cell', id, ...
             'tag', c.tag, 'model', 'psh', 'censoring_rate', cr, 'check_cr', check_cr, ...
             'check_init', check_init, 'N', N, 'Bboot', Bboot, 'nbig', nbig, 'nproj', proj.Count);
save(fullfile(out_dir, [c.tag '_calib.mat']), '-struct', 'res', '-v7');
end
