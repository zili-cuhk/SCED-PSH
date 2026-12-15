function res = run_se_cell(id, out_dir, N, main_dir)
%RUN_SE_CELL  Three sandwich standard errors for the SCED estimates of cell id of PAPER_CELLS
%   (Supplementary Section S3.10, Table S14; data from the PSH model).  For the SCED fits of
%   Tables 1-3 (main_dir/<tag>_arrays.mat, which must exist: RUN_SCED_CELL with the default rule,
%   or RUN_MAIN_CELL with SCED_RULE=tuned), and the selected set S of each replication,
%   all with the IPCW correction of Fine and Gray (FG_SANDWICH):
%     'lqa'    A = Hessian + lambda diag{psi'(|b_j|)/|b_j|}: curvature of the local quadratic
%              approximation (the standard errors of Table 3; recomputed and checked)
%     'ee'     A = Hessian + lambda diag{psi''(|b_j|)}: Jacobian of the penalized estimating
%              equation (NaN where the variance is not positive)
%     'refit'  unpenalized PSH fit on S (PSH_NEWTON) and its Fine-Gray sandwich
%   The data sets are regenerated from the seed of the cell, as in RUN_SCED_CELL, and the
%   censoring rates are checked against the saved ones.
%
%   res = RUN_SE_CELL(id, out_dir, N, main_dir)
%
%   Saved: out_dir/<tag>_se.mat with beta_hat (the SCED estimates), se_lqa, se_ee, se_refit and
%   beta_refit (p x N; NaN where not selected), truth, act, the design, and the checks
%   check_se (largest difference between se_lqa and the saved standard errors) and check_cr
%   (largest difference of the censoring rates).
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'se'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(main_dir), main_dir = fullfile(pwd, 'results', 'psh', 'main'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
f = fullfile(main_dir, [c.tag '_arrays.mat']);
if exist(f, 'file') ~= 2
    error('run_se_cell:noFit', 'the SCED results of cell %d (%s) are missing', id, f);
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
fprintf('cell %d (psh): %s, three sandwich standard errors, N = %d\n', id, c.tag, N);

Bh = a.beta_hat(:, 1:N);
Sl = nan(p, N);  Se = nan(p, N);  Sr = nan(p, N);  Br = nan(p, N);
cr = zeros(1, N);
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, 'psh', cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    b = Bh(:, r);
    S = find(b ~= 0);
    if isempty(S) || ~isfinite(a.gamma(r)), continue; end
    lam = log(max(F.n0, 2));
    kap = a.kappa(r);
    th = a.gamma(r) ^ (-2);
    V = fg_sandwich(Z(:, S), F, b(S), lam, kap, th);
    Sl(S, r) = sqrt(max(diag(V), 0));
    V = fg_sandwich(Z(:, S), F, b(S), lam, kap, th, [], [], 'ee');
    d = diag(V);
    d(d <= 0) = NaN;
    Se(S, r) = sqrt(d);
    br = psh_newton(Z(:, S), F);
    if all(isfinite(br))
        V = fg_sandwich(Z(:, S), F, br);
        Br(S, r) = br;
        Sr(S, r) = sqrt(max(diag(V), 0));
    end
end
check_cr = max(abs(cr(:) - reshape(a.censoring_rate(1:N), [], 1)));
D = Sl - a.se(:, 1:N);
D = D(~isnan(D));
check_se = 0;
if ~isempty(D), check_se = max(abs(D)); end
fprintf('checks: censoring rates %.3g, LQA standard errors vs Table 3 %.3g\n', check_cr, check_se);

res = struct('beta_hat', Bh, 'se_lqa', Sl, 'se_ee', Se, 'se_refit', Sr, 'beta_refit', Br, ...
             'Beta', Beta, 'truth', a.truth, 'act', a.act, 'tau', tau, 'n', n, 'p', p, ...
             'rho', c.rho, 'target_cr', c.cr, 'signal', c.signal, 'case_', c.case_, 'cell', id, ...
             'tag', c.tag, 'model', 'psh', 'censoring_rate', cr, 'check_cr', check_cr, ...
             'check_se', check_se, 'N', N);
save(fullfile(out_dir, [c.tag '_se.mat']), '-struct', 'res', '-v7');
end
