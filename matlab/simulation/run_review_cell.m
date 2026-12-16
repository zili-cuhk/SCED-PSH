function res = run_review_cell(id, out_dir, N, fit_dir, cert_dir)
%RUN_REVIEW_CELL  The selection event at a prespecified model, the line search of Algorithm 1 and
%   the identification of the certified solution (Sections 2.3, 2.6 and 2.8 of the paper;
%   Supplementary Section S3.17 and FITDIAGNOSTICS) in cell id of PAPER_CELLS (data from the PSH
%   model), on the data sets and initial values of SCED with the default rule.
%
%   res = RUN_REVIEW_CELL(id)
%   res = RUN_REVIEW_CELL(id, out_dir, N, fit_dir, cert_dir)
%
%   For every replication the data set is regenerated from the seed of the cell (as in
%   RUN_CERT_CELL), and SCED is fitted again from the saved initial value at every pair of the
%   candidate set, as in RUN_SCED_CELL; the pair chosen by EBIC and its estimate are compared with
%   the saved ones (check_pair, check_beta: the computation is the same).  Recorded:
%   (1) Condition (R) of Theorem 3.  With S the true active set and s its signs, ebar(r, k) says
%       whether the unpenalized refit on S satisfies the inequalities on the right of (13) at the
%       pair k with the step parameter t0 = 1 of the default rule (signs s, |b_j| > lambda*kappa,
%       max_{k not in S} |grad_k l(b)| <= lambda*kappa), and exact(r, k) whether the fit at the
%       pair k selected exactly S with the signs s; chosen(r) is the pair chosen by EBIC (index
%       k = (index of kappa - 1)*4 + index of gamma, as in SCED_TUNE).
%   (2) The line search (SCED_FIT, info.diag) at every pair: nre_try, nre_fail, nre_acc,
%       nre_coef, nfail, nslack, nbig, tacc_max, nls, ntrial, the KKT violations kkt0 (zero
%       coefficients) and kkt1 (nonzero ones), the smallest nonzero |beta_j| (minnz), df, dense.
%   (3) The output at the chosen pair: the smallest slack of the inequalities (13) with the step
%       parameters of the last sweep (out_slack; negative: the observed statistic lies outside
%       the selection event) and the kind of the tightest inequality (out_kind: 1 a selected
%       coefficient, 2 a zero coefficient) with its coordinate (out_coord).
%   (4) Proposition 5 at the chosen pair, when it selected exactly S with signs s and lies in the
%       window of Proposition 5 (def_cert of RUN_CERT_CELL): the radius r of (W1), mu_r, the
%       distance of the estimate from the refit (id_dist; membership: id_dist < r), the
%       restricted gradient residual ||grad_S Q(beta_hat)||_2 (id_resid), the bound id_resid/mu_r
%       on the distance from the certified solution (id_bound), and the margin of the zero
%       conditions, lambda*kappa - max_{k not in S} |grad_k l(beta_hat)| (id_zmargin).
%   (5) The initial value: the size of supp(beta_init) union S (init_size) and whether
%       beta_init contains S (init_cont).
%
%   Saved: out_dir/<tag>_review.mat.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'review'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(fit_dir), fit_dir = fullfile(pwd, 'results', 'psh'); end
if nargin < 5 || isempty(cert_dir), cert_dir = fullfile(fit_dir, 'cert'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
if strcmp(c.schedule, 'paths')
    error('run_review_cell:cell', 'cells 45-46 are the paths of Figures 4 and 5');
end
f = fullfile(fit_dir, [c.tag '_arrays.mat']);
if exist(f, 'file') ~= 2
    error('run_review_cell:noFit', 'the SCED results of cell %d (%s) are missing', id, f);
end
a = load(f);
fc = fullfile(cert_dir, [c.tag '_cert.mat']);
if exist(fc, 'file') ~= 2
    error('run_review_cell:noCert', 'the results of RUN_CERT_CELL for cell %d (%s) are missing', id, fc);
end
d = load(fc);
n = c.n;  p = c.p;
N = min([N, size(a.beta_hat, 2), d.N]);
cfg = sced_default_cfg();
Beta = a.Beta;
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = a.tau;
act = sort(a.act(:));
inact = setdiff((1:p)', act);
sgn = sign(reshape(a.truth(act), [], 1));
gams = cfg.gamma_grid;
kaps = cfg.kappa_grid;
ng = numel(gams);
nk = numel(kaps);
G = ng * nk;
kidx = repelem(1:nk, ng);          % pair k: kappa index and gamma index, as in SCED_TUNE
gidx = repmat(1:ng, 1, nk);
if strcmp(c.schedule, 'block')
    blocks = make_blocks(p, 10);
    maxit = 500;
else
    blocks = {(1:p)'};
    maxit = cfg.maxit;
end
fprintf('cell %d (psh): %s, review diagnostics, N = %d\n', id, c.tag, N);

z = zeros(N, G);
ebar = false(N, G);  exact = false(N, G);  dense = false(N, G);  df = z;
nre_try = z;  nre_fail = z;  nre_acc = z;  nre_coef = z;  nfail = z;  nslack = z;  nbig = z;
tacc_max = z;  nls = z;  ntrial = z;  kkt0 = z;  kkt1 = z;  minnz = inf(N, G);  iter = z;
chosen = zeros(1, N);
lam_r = nan(1, N);  T0 = nan(1, N);  D0 = nan(1, N);  signs_ok = false(1, N);
out_slack = nan(1, N);  out_kind = zeros(1, N);  out_coord = zeros(1, N);
id_r = nan(1, N);  id_mu = nan(1, N);  id_dist = nan(1, N);  id_resid = nan(1, N);
id_bound = nan(1, N);  id_zmargin = nan(1, N);  id_use = false(1, N);
init_size = zeros(1, N);  init_cont = false(1, N);
cr = zeros(1, N);  check_beta = 0;  check_pair = 0;  check_cert = 0;
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, 'psh', cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    lam = log(max(F.n0, 2));
    lam_r(r) = lam;
    b0 = a.beta_init(:, r);
    init_size(r) = numel(union(find(b0 ~= 0), act));
    init_cont(r) = all(b0(act) ~= 0);
    opt = struct('blocks', {blocks}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                 'maxit', maxit, 'df_max', max(10, floor(F.n1 / 2)));

    % the unpenalized refit on the true active set and its inequalities (13) at t0
    cert = sced_certify(Z, F, act, lam, gams, struct('tstar', cfg.t0));
    bS = cert.b(act);
    T0(r) = cert.T;
    D0(r) = cert.D;
    signs_ok(r) = all(sign(bS(:)) == sgn);
    check_cert = max([check_cert, abs(cert.D - d.D(r)), abs(cert.T - d.T(r))]);
    for k = 1:G
        lk = lam * kaps(kidx(k));
        ebar(r, k) = signs_ok(r) && T0(r) <= lk && lk < cfg.t0 * D0(r);
    end

    % the fits at the 20 pairs, the pair chosen by EBIC as in SCED_TUNE
    best_ic = inf;  bi = 0;  bb = [];  binfo = [];
    for k = 1:G
        kap = kaps(kidx(k));
        gm = gams(gidx(k));
        [b, info] = sced_fit(Z, F, b0, lam, kap, gm ^ (-2), opt);
        ic = sced_ebic(info.loss, nnz(b), n, p, cfg.ebic_xi);
        if info.dense, ic = inf; end
        nzb = find(b ~= 0);
        df(r, k) = numel(nzb);
        dense(r, k) = info.dense;
        exact(r, k) = isequal(nzb(:), act) && all(sign(b(act)) == sgn);
        dgk = info.diag;
        nre_try(r, k) = dgk.nre_try;  nre_fail(r, k) = dgk.nre_fail;  nre_acc(r, k) = dgk.nre_acc;
        nre_coef(r, k) = dgk.nre_coef;  nfail(r, k) = dgk.nfail;  nslack(r, k) = dgk.nslack;
        nbig(r, k) = dgk.nbig;  tacc_max(r, k) = dgk.tacc_max;  nls(r, k) = dgk.nls;
        ntrial(r, k) = dgk.ntrial;
        kkt0(r, k) = info.kkt0;  kkt1(r, k) = info.kkt1;  minnz(r, k) = info.minnz;
        iter(r, k) = info.iter;
        if ic < best_ic - 1e-12
            best_ic = ic;  bi = k;  bb = b;  binfo = info;
        end
    end
    chosen(r) = bi;
    if bi == 0
        if isfinite(a.gamma(r)), check_pair = Inf; end
    elseif ~isfinite(a.gamma(r)) || ~isfinite(a.kappa(r))
        check_pair = Inf;
    else
        check_pair = max(check_pair, abs(gams(gidx(bi)) - a.gamma(r)) + abs(kaps(kidx(bi)) - a.kappa(r)));
        check_beta = max(check_beta, max(abs(bb - a.beta_hat(:, r))));
    end

    % the output at the chosen pair: inequalities (13) with the step parameters of the last sweep
    if bi > 0 && any(bb)
        kap = kaps(kidx(bi));
        lk = lam * kap;
        [~, gb] = fg_loss_grad(bb, Z, F);
        tt = binfo.t(:);
        Ssel = find(bb ~= 0);
        Nsel = find(bb == 0);
        sl = [sign(bb(Ssel)) .* (bb(Ssel) - gb(Ssel) ./ tt(Ssel)) - lk ./ tt(Ssel); lk - abs(gb(Nsel))];
        [out_slack(r), ii] = min(sl);
        if ii <= numel(Ssel)
            out_kind(r) = 1;  out_coord(r) = Ssel(ii);
        else
            out_kind(r) = 2;  out_coord(r) = Nsel(ii - numel(Ssel));
        end
        % Proposition 5: membership in the neighbourhood and the restricted gradient residual
        ig = gidx(bi);
        if exact(r, bi) && d.def_cert(r) && ~isnan(cert.r(ig))
            gm = gams(ig);
            rr = cert.r(ig);
            mu = exp(-2 * cert.K * rr) * cert.c - lam * psi2(cert.D - rr, gm);
            resid = gb(act) + lam * sced_dpsi(abs(bb(act)), kap, gm ^ (-2)) .* sign(bb(act));
            id_use(r) = true;
            id_r(r) = rr;
            id_mu(r) = mu;
            id_dist(r) = norm(bb(act) - bS(:));
            id_resid(r) = norm(resid);
            id_bound(r) = norm(resid) / mu;
            id_zmargin(r) = lk - max(abs(gb(inact)));
        end
    end
    if mod(r, 20) == 0
        fprintf('replication %d / %d\n', r, N);
    end
end
check_cr = max(abs(cr(:) - reshape(a.censoring_rate(1:N), [], 1)));
fprintf(['checks: censoring rates %.3g, chosen pairs %.3g, refitted vs saved estimates %.3g, ', ...
         'refit on S vs RUN_CERT_CELL %.3g\n'], check_cr, check_pair, check_beta, check_cert);

res = struct('gams', gams, 'kaps', kaps, 'kidx', kidx, 'gidx', gidx, 'ebar', ebar, 'exact', exact, ...
             'dense', dense, 'df', df, 'nre_try', nre_try, 'nre_fail', nre_fail, 'nre_acc', nre_acc, ...
             'nre_coef', nre_coef, 'nfail', nfail, 'nslack', nslack, 'nbig', nbig, ...
             'tacc_max', tacc_max, 'nls', nls, 'ntrial', ntrial, 'kkt0', kkt0, 'kkt1', kkt1, ...
             'minnz', minnz, 'iter', iter, 'chosen', chosen, 'lam', lam_r, 'T0', T0, 'D0', D0, ...
             'signs_ok', signs_ok, 'out_slack', out_slack, 'out_kind', out_kind, ...
             'out_coord', out_coord, 'id_use', id_use, 'id_r', id_r, 'id_mu', id_mu, ...
             'id_dist', id_dist, 'id_resid', id_resid, 'id_bound', id_bound, 'id_zmargin', id_zmargin, ...
             'init_size', init_size, 'init_cont', init_cont, 'def_cert', d.def_cert(1:N), ...
             'Beta', Beta, 'act', act, 'tau', tau, 'n', n, 'p', p, 'rho', c.rho, 'target_cr', c.cr, ...
             'signal', c.signal, 'case_', c.case_, 'cell', id, 'tag', c.tag, 'model', 'psh', ...
             'schedule', c.schedule, 'censoring_rate', cr, 'check_cr', check_cr, ...
             'check_pair', check_pair, 'check_beta', check_beta, 'check_cert', check_cert, 'N', N);
save(fullfile(out_dir, [c.tag '_review.mat']), '-struct', 'res', '-v7');
end


function y = psi2(u, gm)
% upper bound of |psi''(u)| for kappa*gamma <= 1 (Lemma A1(e) of the Supplementary Material)
y = (6 * gm ^ 2 ./ u .^ 4) .* (1 + gm ./ u + gm ^ 2 ./ (3 * u .^ 2));
end
