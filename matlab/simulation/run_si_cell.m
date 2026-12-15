function res = run_si_cell(id, out_dir, N, fit_dir, nbig)
%RUN_SI_CELL  Selective inference after SCED (Section 2.6; Supplementary Table S17) and the
%   course of SCED's iteration (Supplementary Table S18) in cell id of PAPER_CELLS (data from the
%   PSH model).
%
%   res = RUN_SI_CELL(id, out_dir, N, fit_dir)
%   res = RUN_SI_CELL(id, out_dir, N, fit_dir, nbig)
%
%   For the SCED fits of the cell with the default rule (fit_dir/<tag>_arrays.mat, RUN_SCED_CELL,
%   which must exist), the data set of each replication is regenerated from the seed of the cell
%   and SCED is fitted again at the selected (gamma, kappa) from the saved initial value; this
%   gives the same estimate (checked) together with the step parameters of the last sweep and the
%   support after the first sweep (SCED_FIT).  SI_SCED then gives the naive and the selective 95%
%   intervals and two-sided p-values of the selected coefficients, conditional on the selection
%   event of the KKT screening at the selected (gamma, kappa).  Targets: the true coefficients
%   when the selected set contains the true active set; otherwise the coefficients of the PSH
%   working model with the selected covariates (the projection of the true model), from a fit to
%   one large sample of nbig subjects of the cell's design (default 1e5; private random stream),
%   computed once for each such selected set.
%
%   Saved: out_dir/<tag>_si.mat with p x N arrays (NaN where not selected) est (W_j of SI_SCED),
%   se, naive_lo, naive_hi, lo, hi (selective limits, +-Inf when unbounded), pval, pval_naive,
%   target, refit (unpenalized refit on the selected set), and supp1 (p x N logical: support after
%   the first sweep), tstep (p x N), fitok (SCED gave a model, possibly empty), done (a nonempty
%   model, with intervals), in_event, contains_truth (1 x N), beta_hat, beta_init (from
%   the fits), the design, and the checks check_beta (largest difference between the refitted and
%   the saved estimates) and check_cr (largest difference of the censoring rates).
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'si'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(fit_dir), fit_dir = fullfile(pwd, 'results', 'psh'); end
if nargin < 5 || isempty(nbig), nbig = 1e5; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
f = fullfile(fit_dir, [c.tag '_arrays.mat']);
if exist(f, 'file') ~= 2
    error('run_si_cell:noFit', 'the SCED results of cell %d (%s) are missing', id, f);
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
if strcmp(c.schedule, 'block')
    blocks = make_blocks(p, 10);
    maxit = 500;
else
    blocks = {(1:p)'};
    maxit = cfg.maxit;
end
fprintf('cell %d (psh): %s, selective inference after SCED, N = %d\n', id, c.tag, N);

% one large sample of the design for the projection targets (private stream)
sb = RandStream('mt19937ar', 'Seed', id + 3e6);
prev = RandStream.setGlobalStream(sb);
Zb = randn(nbig, p) * Rchol;
[Xb, Db, Ib] = gen_cr_data(Zb, Beta, Beta2, 'psh', cfg.p0, tau);
RandStream.setGlobalStream(prev);
Fb = fg_prepare(Xb, Db, Ib);
proj = containers.Map('KeyType', 'char', 'ValueType', 'any');

nanp = nan(p, N);
est = nanp;  se = nanp;  nlo = nanp;  nhi = nanp;  lo = nanp;  hi = nanp;  pv = nanp;  pvn = nanp;
target = nanp;  refit = nanp;  tstep = nanp;
supp1 = false(p, N);  in_event = false(1, N);  contains = false(1, N);  done = false(1, N);
fitok = false(1, N);
cr = zeros(1, N);  dmax = 0;
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, 'psh', cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    if ~isfinite(a.gamma(r)), continue; end
    lam = log(max(F.n0, 2));
    kap = a.kappa(r);
    opt = struct('blocks', {blocks}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                 'maxit', maxit, 'df_max', max(10, floor(F.n1 / 2)));
    [b, info] = sced_fit(Z, F, a.beta_init(:, r), lam, kap, a.gamma(r) ^ (-2), opt);
    dmax = max(dmax, max(abs(b - a.beta_hat(:, r))));
    supp1(:, r) = info.supp1;
    tstep(:, r) = info.t;
    fitok(r) = true;
    if ~any(b), continue; end                       % empty model: nothing to infer
    o = si_sced(Z, F, b, lam, kap, info.t);
    S = o.S;
    in_event(r) = o.in_event;
    contains(r) = all(ismember(act, S));
    if contains(r)
        tg = a.truth(S);
    else
        key = sprintf('%d,', S);
        if ~isKey(proj, key), proj(key) = psh_newton(Zb(:, S), Fb); end
        tg = proj(key);
    end
    est(S, r) = o.W;  se(S, r) = o.se;  nlo(S, r) = o.naive_lo;  nhi(S, r) = o.naive_hi;
    lo(S, r) = o.lo;  hi(S, r) = o.hi;  pv(S, r) = o.pval;  pvn(S, r) = o.pval_naive;
    target(S, r) = tg(:);  refit(S, r) = o.bbar;
    done(r) = true;
    if mod(r, 20) == 0
        fprintf('replication %d / %d\n', r, N);
    end
end
check_cr = max(abs(cr(:) - reshape(a.censoring_rate(1:N), [], 1)));
check_beta = dmax;
fprintf('checks: censoring rates %.3g, refitted vs saved SCED estimates %.3g; %d projections\n', ...
        check_cr, check_beta, proj.Count);

res = struct('est', est, 'se', se, 'naive_lo', nlo, 'naive_hi', nhi, 'lo', lo, 'hi', hi, ...
             'pval', pv, 'pval_naive', pvn, 'target', target, 'refit', refit, 'supp1', supp1, ...
             'tstep', tstep, 'in_event', in_event, 'contains_truth', contains, 'done', done, ...
             'fitok', fitok, ...
             'beta_hat', a.beta_hat(:, 1:N), 'beta_init', a.beta_init(:, 1:N), ...
             'gamma', a.gamma(1:N), 'kappa', a.kappa(1:N), 'Beta', Beta, 'truth', a.truth, ...
             'act', act, 'tau', tau, 'n', n, 'p', p, 'rho', c.rho, 'target_cr', c.cr, ...
             'signal', c.signal, 'case_', c.case_, 'cell', id, 'tag', c.tag, 'model', 'psh', ...
             'censoring_rate', cr, 'check_cr', check_cr, 'check_beta', check_beta, 'N', N, ...
             'nbig', nbig, 'nproj', proj.Count);
save(fullfile(out_dir, [c.tag '_si.mat']), '-struct', 'res', '-v7');
end
