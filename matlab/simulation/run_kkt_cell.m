function res = run_kkt_cell(id, out_dir, N, fit_dir, alphas, Bboot)
%RUN_KKT_CELL  SCED with the KKT-calibrated screening threshold (Section 2.7 and Proposition 4 of
%   the paper; Supplementary Section S3.17 and Tables S23-S25) in cell id of PAPER_CELLS (data from
%   the PSH model), on the data sets of Tables 1-2 and of the larger dimensions.
%
%   res = RUN_KKT_CELL(id, out_dir, N, fit_dir)
%   res = RUN_KKT_CELL(id, out_dir, N, fit_dir, alphas, Bboot)
%
%   For every replication the data set is regenerated from the seed of the cell, as in
%   RUN_SI_CELL, and every fit starts from the initial value of SCED with the default rule saved by
%   RUN_SCED_CELL (fit_dir/<tag>_arrays.mat, which must exist).
%     (1) Default rule: SCED is fitted again at the saved (gamma, kappa) from the saved initial
%         value, with the schedule of RUN_SCED_CELL (blocks of 10 and at most 500 sweeps in cells
%         1-12), which gives the saved estimate (checked) and the step parameters of its last
%         sweep, and SI_SCED gives its selective intervals.
%     (2) Threshold: the pilot model is the support of the default fit; SCED_KKT_THRESHOLD gives
%         lam*kappa = q for each alpha in alphas (default [0.05 0.2]), from Bboot (default 2000)
%         multipliers of a private stream (mrg32k3a, seed id + 6e6, substream r), the same for
%         every alpha.  Diagnostic: omax, the largest |grad_k l| over the inactive covariates at the
%         unpenalized refit on the true active set (the zero conditions of the true model hold at
%         the threshold when omax <= q).
%     (3) Curvature steps: SCED_FIT_CURV at kappa = q/lam for every gamma of the candidate set of
%         the default rule, from the initial value, with gamma chosen by EBIC with xi = 1 (as
%         SCED_TUNE), and SI_SCED for the selected fit.
%     (4) Common step: SCED_FIT (the update of the default rule, with its schedule) at the threshold
%         of alphas(1), gamma by EBIC, to show the effect of the step parameter.
%   Targets of the intervals: the true coefficients when the selected set contains the true
%   active set (NaN otherwise; the tables use these data sets only).
%
%   Saved: out_dir/<tag>_kkt.mat with alphas; the default rule: beta_def, def_est, def_lo, def_hi,
%   def_nlo, def_nhi (naive intervals), def_pval, def_target (p x N), def_done, def_in_event,
%   def_contains (1 x N); the KKT-calibrated rule with curvature steps: beta_kkt, kkt_est, kkt_lo,
%   kkt_hi, kkt_nlo, kkt_nhi, kkt_pval, kkt_target (p x N x na),
%   kkt_q, kkt_kappa, kkt_gamma, kkt_iter (N x na), kkt_fitok, kkt_conv, kkt_done, kkt_in_event,
%   kkt_contains (N x na); with the common step: beta_comm (p x N), comm_gamma, comm_fitok (1 x N);
%   pilot_fp, pilot_fn, omax, wmax, init_used (1 x N); the design and the checks check_cr
%   (censoring rates) and check_beta (refitted vs saved default estimates: the data sets are those
%   of the default rule).
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'kkt'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(fit_dir), fit_dir = fullfile(pwd, 'results', 'psh'); end
if nargin < 5 || isempty(alphas), alphas = [0.05 0.2]; end
if nargin < 6 || isempty(Bboot), Bboot = 2000; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
if strcmp(c.schedule, 'paths')
    error('run_kkt_cell:cell', 'cells 45-46 are the paths of Figures 4 and 5');
end
f = fullfile(fit_dir, [c.tag '_arrays.mat']);
if exist(f, 'file') ~= 2
    error('run_kkt_cell:noFit', 'the SCED results of cell %d (%s) are missing', id, f);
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
inact = setdiff((1:p)', act);
gams = cfg.gamma_grid;
na = numel(alphas);
if strcmp(c.schedule, 'block')
    blocks = make_blocks(p, 10);
    maxit = 500;
else
    blocks = {(1:p)'};
    maxit = cfg.maxit;
end
fprintf('cell %d (psh): %s, SCED with the KKT-calibrated threshold, alpha = %s, N = %d\n', id, ...
        c.tag, mat2str(alphas), N);
% A is singular when p exceeds the number of cause-1 events: SI_SCED uses only its blocks
w1 = warning('off', 'MATLAB:singularMatrix');
w2 = warning('off', 'MATLAB:nearlySingularMatrix');
restore_w = onCleanup(@() warning([w1 w2])); %#ok<NASGU>

nanp = nan(p, N);
beta_def = zeros(p, N);
def_est = nanp;  def_lo = nanp;  def_hi = nanp;  def_pval = nanp;  def_target = nanp;
def_nlo = nanp;  def_nhi = nanp;
def_done = false(1, N);  def_in_event = false(1, N);  def_contains = false(1, N);
nan3 = nan(p, N, na);
beta_kkt = zeros(p, N, na);
kkt_est = nan3;  kkt_lo = nan3;  kkt_hi = nan3;  kkt_pval = nan3;  kkt_target = nan3;
kkt_nlo = nan3;  kkt_nhi = nan3;
nan2 = nan(N, na);
kkt_q = nan2;  kkt_kappa = nan2;  kkt_gamma = nan2;  kkt_iter = nan2;
kkt_fitok = false(N, na);  kkt_conv = false(N, na);  kkt_done = false(N, na);
kkt_in_event = false(N, na);  kkt_contains = false(N, na);
beta_comm = zeros(p, N);  comm_gamma = nan(1, N);  comm_fitok = false(1, N);
pilot_fp = zeros(1, N);  pilot_fn = zeros(1, N);  omax = nan(1, N);  wmax = nan(1, N);
init_used = zeros(1, N);
cr = zeros(1, N);  dbeta = 0;
bstream = RandStream('mrg32k3a', 'Seed', id + 6e6);
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, 'psh', cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    b0 = a.beta_init(:, r);
    init_used(r) = a.init_used(r);
    lam = log(max(F.n0, 2));
    dfmax = max(10, floor(F.n1 / 2));
    opt = struct('blocks', {blocks}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                 'maxit', maxit, 'df_max', dfmax);

    % (1) the default rule and its selective intervals
    beta_def(:, r) = a.beta_hat(:, r);
    if isfinite(a.gamma(r))
        [b, info] = sced_fit(Z, F, b0, lam, a.kappa(r), a.gamma(r) ^ (-2), opt);
        dbeta = max(dbeta, max(abs(b - a.beta_hat(:, r))));
        if any(b)
            o = si_sced(Z, F, b, lam, a.kappa(r), info.t);
            S = o.S;
            def_in_event(r) = o.in_event;
            def_contains(r) = all(ismember(act, S));
            def_est(S, r) = o.W;  def_lo(S, r) = o.lo;  def_hi(S, r) = o.hi;  def_pval(S, r) = o.pval;
            def_nlo(S, r) = o.naive_lo;  def_nhi(S, r) = o.naive_hi;
            if def_contains(r), def_target(S, r) = reshape(a.truth(S), [], 1); end
            def_done(r) = true;
        end
    end

    % (2) the KKT-calibrated threshold from the pilot model (the default fit)
    Sp = find(a.beta_hat(:, r) ~= 0);
    pilot_fp(r) = numel(setdiff(Sp, act));
    pilot_fn(r) = numel(setdiff(act, Sp));
    bstream.Substream = r;
    E = randn(bstream, n, Bboot);
    [kaps, qs, kinfo] = sced_kkt_threshold(Z, F, Sp, lam, alphas, struct('E', E));
    kkt_q(r, :) = qs;
    kkt_kappa(r, :) = kaps;
    wmax(r) = kinfo.wmax;
    bo = zeros(p, 1);
    bo(act) = psh_newton(Z(:, act), F);
    [~, go] = fg_loss_grad(bo, Z, F);
    omax(r) = max(abs(go(inact)));

    % (3) curvature steps at each alpha, gamma by EBIC
    optc = struct('tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, 'maxit', cfg.maxit, 'df_max', dfmax);
    for ia = 1:na
        best_ic = inf;  bb = [];  ib = [];  gb = NaN;
        for g = gams
            [b, info] = sced_fit_curv(Z, F, b0, lam, kaps(ia), g ^ (-2), optc);
            ic = sced_ebic(info.loss, nnz(b), n, p, cfg.ebic_xi);
            if info.dense, ic = inf; end
            if ic < best_ic - 1e-12
                best_ic = ic;  bb = b;  ib = info;  gb = g;
            end
        end
        if isempty(bb), continue; end                % every fit abandoned
        kkt_fitok(r, ia) = true;
        kkt_gamma(r, ia) = gb;
        kkt_iter(r, ia) = ib.iter;
        kkt_conv(r, ia) = ib.converged;
        beta_kkt(:, r, ia) = bb;
        if ~any(bb), continue; end                   % empty model: nothing to infer
        o = si_sced(Z, F, bb, lam, kaps(ia), ib.t);
        S = o.S;
        kkt_in_event(r, ia) = o.in_event;
        kkt_contains(r, ia) = all(ismember(act, S));
        kkt_est(S, r, ia) = o.W;  kkt_lo(S, r, ia) = o.lo;  kkt_hi(S, r, ia) = o.hi;
        kkt_pval(S, r, ia) = o.pval;  kkt_nlo(S, r, ia) = o.naive_lo;  kkt_nhi(S, r, ia) = o.naive_hi;
        if kkt_contains(r, ia), kkt_target(S, r, ia) = reshape(a.truth(S), [], 1); end
        kkt_done(r, ia) = true;
    end

    % (4) the common step of the default rule at the threshold of alphas(1)
    best_ic = inf;  bb = [];  gb = NaN;
    for g = gams
        [b, info] = sced_fit(Z, F, b0, lam, kaps(1), g ^ (-2), opt);
        ic = sced_ebic(info.loss, nnz(b), n, p, cfg.ebic_xi);
        if info.dense, ic = inf; end
        if ic < best_ic - 1e-12
            best_ic = ic;  bb = b;  gb = g;
        end
    end
    if ~isempty(bb)
        comm_fitok(r) = true;
        comm_gamma(r) = gb;
        beta_comm(:, r) = bb;
    end
    if mod(r, 20) == 0
        fprintf('replication %d / %d\n', r, N);
    end
end
check_cr = max(abs(cr(:) - reshape(a.censoring_rate(1:N), [], 1)));
check_beta = dbeta;
fprintf('checks: censoring rates %.3g, refitted vs saved default estimates %.3g\n', check_cr, check_beta);

res = struct('alphas', alphas, 'beta_def', beta_def, 'def_est', def_est, 'def_lo', def_lo, ...
             'def_hi', def_hi, 'def_nlo', def_nlo, 'def_nhi', def_nhi, 'def_pval', def_pval, ...
             'def_target', def_target, 'def_done', def_done, ...
             'def_in_event', def_in_event, 'def_contains', def_contains, ...
             'beta_kkt', beta_kkt, 'kkt_est', kkt_est, 'kkt_lo', kkt_lo, 'kkt_hi', kkt_hi, ...
             'kkt_nlo', kkt_nlo, 'kkt_nhi', kkt_nhi, ...
             'kkt_pval', kkt_pval, 'kkt_target', kkt_target, 'kkt_q', kkt_q, 'kkt_kappa', kkt_kappa, ...
             'kkt_gamma', kkt_gamma, 'kkt_iter', kkt_iter, 'kkt_fitok', kkt_fitok, 'kkt_conv', kkt_conv, ...
             'kkt_done', kkt_done, 'kkt_in_event', kkt_in_event, 'kkt_contains', kkt_contains, ...
             'beta_comm', beta_comm, 'comm_gamma', comm_gamma, 'comm_fitok', comm_fitok, ...
             'pilot_fp', pilot_fp, 'pilot_fn', pilot_fn, 'omax', omax, 'wmax', wmax, ...
             'init_used', init_used, 'Beta', Beta, 'truth', a.truth, 'act', act, 'tau', tau, ...
             'n', n, 'p', p, 'rho', c.rho, 'target_cr', c.cr, 'signal', c.signal, 'case_', c.case_, ...
             'cell', id, 'tag', c.tag, 'model', 'psh', 'schedule', c.schedule, ...
             'censoring_rate', cr, 'check_cr', check_cr, 'check_beta', check_beta, 'N', N, ...
             'Bboot', Bboot);
save(fullfile(out_dir, [c.tag '_kkt.mat']), '-struct', 'res', '-v7');
end
