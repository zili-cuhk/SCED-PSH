function ok = test_sced()
%TEST_SCED  Tests of the SCED code.  Run from the folder holding the .m files:
%       ok = test_sced
%   1. MATLAB vs. reference values computed by an independent Python implementation on three
%      fixed data sets (folder test/): weights, loss, gradient, Hessian, MLE, SCED fits (full and
%      block), BIC tuning, Fine-Gray sandwich, relaxed-LASSO initial value, tie handling, the
%      selective confidence intervals and p-values of SI_SCED, and the error-calibrated threshold
%      of SCED_CALIB_THRESHOLD.
%   2. Independent checks inside MATLAB: dense Fine-Gray loss with an explicit n x n IPCW weight
%      matrix, Kaplan-Meier left limits, finite-difference gradient and Hessian, monotone
%      descent of Q, KKT conditions at convergence.
%   3. Smoke runs of SCED_SIM: the design of the paper (the PSH model, EBIC), the
%      block-coordinate update, and the pseudo-true PSH value of the cause-specific design.
%   Prints PASS/FAIL for every check; ok is true when everything passes.

here = fileparts(mfilename('fullpath'));
tdir = fullfile(here, 'test');
ref = jsondecode(fileread(fullfile(tdir, 'sced_testref.json')));
nfail = 0;

% ====================================================================== data set 1
fprintf('\n== data set 1 (n = 200, p = 10, continuous times)\n');
[X, D, I, Z] = read_data(fullfile(tdir, ref.data1.file));
p = size(Z, 2);
r1 = ref.data1;
F = fg_prepare(X, D, I);
nfail = nfail + check('time groups / n0 / n1', F.K == r1.K && F.n0 == r1.n0 && F.n1 == r1.n1, '');
nfail = nfail + check('Kaplan-Meier G(t-)', reld(sum(F.Gleft), r1.sumGleft) < 1e-12, ...
                      sprintf('%.3e', reld(sum(F.Gleft), r1.sumGleft)));
b = r1.beta_fixed(:);
[f, g, H] = fg_hess(b, Z, F);
nfail = nfail + check('loss vs reference', abs(f - r1.loss) < 1e-10, sprintf('%.2e', abs(f - r1.loss)));
nfail = nfail + check('gradient vs reference', maxd(g, r1.grad) < 1e-10, sprintf('%.2e', maxd(g, r1.grad)));
nfail = nfail + check('Hessian vs reference', maxd(H, r1.hess) < 1e-9, sprintf('%.2e', maxd(H, r1.hess)));
fd = dense_loss(b, Z, X, D, I);
nfail = nfail + check('loss vs dense IPCW implementation', abs(f - fd) < 1e-11, sprintf('%.2e', abs(f - fd)));
h = 1e-6; gfd = zeros(p, 1); Hfd = zeros(p);
for j = 1:p
    ej = zeros(p, 1); ej(j) = h;
    [fp, gp] = fg_loss_grad(b + ej, Z, F);
    [fm, gm] = fg_loss_grad(b - ej, Z, F);
    gfd(j) = (fp - fm) / (2 * h);
    Hfd(:, j) = (gp - gm) / (2 * h);
end
nfail = nfail + check('gradient vs finite differences', maxd(g, gfd) < 1e-6, sprintf('%.2e', maxd(g, gfd)));
nfail = nfail + check('Hessian vs finite differences', maxd(H, Hfd) < 1e-5, sprintf('%.2e', maxd(H, Hfd)));

bmle = psh_newton(Z, F);
nfail = nfail + check('unpenalized PSH (Newton) vs reference', maxd(bmle, r1.mle) < 1e-7, ...
                      sprintf('%.2e', maxd(bmle, r1.mle)));
[bi1, ui1] = sced_init(Z, F);
nfail = nfail + check('initial value rule: p <= n1 -> unpenalized PSH', ui1 == 1 && maxd(bi1, bmle) == 0, ...
                      sprintf('p = %d, n1 = %d', p, F.n1));
lam = log(F.n0); kap = r1.kappa; th = r1.gamma ^ (-2);
nfail = nfail + check('lambda = log(n0)', abs(lam - r1.lam) < 1e-12, '');
tight = struct('tol', 1e-12, 'kkt_tol', 1e-6);          % the algorithm itself, run to convergence
[bf, inf_f] = sced_fit(Z, F, bmle, lam, kap, th, tight);
nfail = nfail + check('SCED full update vs reference', maxd(bf, r1.fit_full) < 1e-6, ...
                      sprintf('max diff %.2e, iter %d (ref %d), KKT %.1e', maxd(bf, r1.fit_full), ...
                              inf_f.iter, r1.fit_full_iter, inf_f.kkt));
nfail = nfail + check('SCED full update converged with KKT <= 1e-6', inf_f.converged && inf_f.kkt <= 1e-6, '');
blocks = make_blocks(p, 3);
[bb, inf_b] = sced_fit(Z, F, bmle, lam, kap, th, struct('blocks', {blocks}, 'tol', 1e-12, 'kkt_tol', 1e-6));
nfail = nfail + check('SCED block update vs reference', maxd(bb, r1.fit_block) < 1e-6, ...
                      sprintf('max diff %.2e, iter %d (ref %d)', maxd(bb, r1.fit_block), inf_b.iter, r1.fit_block_iter));
nfail = nfail + check('full and block updates agree', maxd(bf, bb) < 1e-5, sprintf('%.2e', maxd(bf, bb)));
[bd, inf_d] = sced_fit(Z, F, bmle, lam, kap, th);      % default: Algorithm 1 with eps = 1e-5
nfail = nfail + check('SCED default stopping rule (eps = 1e-5) vs reference', ...
                      maxd(bd, r1.fit_default) < 1e-8 && inf_d.iter == r1.fit_default_iter, ...
                      sprintf('max diff %.2e, iter %d (ref %d), distance to the converged fit %.1e', ...
                              maxd(bd, r1.fit_default), inf_d.iter, r1.fit_default_iter, maxd(bd, bf)));

Qfun = @(x) fg_core(Z * x, F) + lam * sum(sced_psi(abs(x), kap, th));
Qs = zeros(21, 1); bq = bmle; Qs(1) = Qfun(bq);
for k = 1:20
    bq = sced_fit(Z, F, bq, lam, kap, th, struct('maxit', 1));
    Qs(k + 1) = Qfun(bq);
end
nfail = nfail + check('Q is non-increasing over single sweeps', all(diff(Qs) <= 1e-10), ...
                      sprintf('Q: %.6f -> %.6f', Qs(1), Qs(end)));

% EBIC (xi = 1) tuning: criterion and model size at every grid point (kappa outer, gamma inner)
[best, tpath] = sced_tune(Z, F, bmle, r1.tune_gamma_grid, r1.tune_kappa_grid);
icm = [tpath.ic]';  dfm = [tpath.df]';
okgrid = numel(icm) == numel(r1.tune_path_ic) && all(abs([tpath.gamma]' - r1.tune_path_gamma) < 1e-15) ...
         && all(abs([tpath.kappa]' - r1.tune_path_kappa) < 1e-15);
nfail = nfail + check('EBIC tuning: criterion and df at all 9 grid points', ...
                      okgrid && maxd(icm, r1.tune_path_ic) < 1e-9 && isequal(dfm, r1.tune_path_df(:)), ...
                      sprintf('max IC diff %.2e', maxd(icm, r1.tune_path_ic)));
k = find([tpath.gamma]' == best.gamma & [tpath.kappa]' == best.kappa, 1);
nfail = nfail + check('EBIC tuning: selected pair and its coefficients', ...
                      best.ic <= min(r1.tune_path_ic) + 1e-9 && maxd(best.beta, r1.tune_path_beta(k, :)) < 1e-6, ...
                      sprintf('gamma %.4g, kappa %.3g (reference %.4g, %.3g; IC gap to runner-up %.1e)', ...
                              best.gamma, best.kappa, r1.tune_best_gamma, r1.tune_best_kappa, r1.tune_ic_gap));
% sandwich on the support selected in the reference (refit here at the reference pair)
kr = r1.tune_best_kappa; thr = r1.tune_best_gamma ^ (-2);
bsel = sced_fit(Z, F, bmle, lam, kr, thr);
S = find(bsel ~= 0);
nfail = nfail + check('selected support', isequal(S(:), r1.sandwich_support(:)), mat2str(S'));
V = fg_sandwich(Z(:, S), F, bsel(S), lam, kr, thr);
nfail = nfail + check('Fine-Gray sandwich SE (selected set, LQA curvature)', reld(sqrt(diag(V)), r1.sandwich_se) < 1e-6, ...
                      sprintf('%.2e', reld(sqrt(diag(V)), r1.sandwich_se)));
act = [1; 2; 6];
bo = psh_newton(Z(:, act), F);
Vo = fg_sandwich(Z(:, act), F, bo);
nfail = nfail + check('Fine-Gray sandwich SE (oracle fit)', reld(sqrt(diag(Vo)), r1.oracle_se) < 1e-6, ...
                      sprintf('%.2e', reld(sqrt(diag(Vo)), r1.oracle_se)));

% selective inference (SI_SCED) for a fixed SCED estimate with one false positive (kappa = 0.01):
% (a) step parameters t = 1, every coefficient penalized; (b) unequal t and beta_1 unpenalized
for v = {'si_a', 'si_b'}
    rv = r1.(v{1});
    o = si_sced(Z, F, r1.si_beta, lam, r1.si_kappa, rv.t, logical(rv.pen));
    d1 = max([infd(o.W, rv.W), reld(o.se, rv.se), infd(o.naive_lo, rv.naive_lo), infd(o.naive_hi, rv.naive_hi)]);
    nfail = nfail + check(sprintf('selective inference (%s): support, W, SE, naive limits', v{1}(end)), ...
                          isequal(o.S(:), rv.S(:)) && d1 < 1e-6, sprintf('max diff %.2e', d1));
    d2 = max([infd(o.vminus, rv.vminus), infd(o.vplus, rv.vplus), infd(o.lo, rv.lo), infd(o.hi, rv.hi), ...
              infd(o.pval, rv.pval), infd(o.pval_naive, rv.pval_naive)]);
    nfail = nfail + check(sprintf('selective inference (%s): truncation, intervals, p-values', v{1}(end)), ...
                          d2 < 1e-5 && o.in_event == logical(rv.in_event), sprintf('max diff %.2e', d2));
end
[bsi, insi] = sced_fit(Z, F, bmle, lam, r1.si_kappa, r1.si_gamma ^ (-2));
osi = si_sced(Z, F, bsi, lam, r1.si_kappa, insi.t);
nfail = nfail + check('SCED fit and its step parameters satisfy the selection event', ...
                      osi.in_event && isequal(osi.S(:), find(r1.si_beta ~= 0)) && all(insi.t >= 1), ...
                      sprintf('support %s, t in [%g, %g]', mat2str(osi.S'), min(insi.t), max(insi.t)));

% error-calibrated threshold (SCED_CALIB_THRESHOLD) with deterministic multipliers, and the first
% sweep at this threshold, which removes exactly the coefficients with |b0_k| <= q at t = t0 = 1
rc = r1.calib;
Ec = sqrt(2) * sin(1 + 0.37 * (1:size(Z, 1))' + 1.91 * (1:rc.B));
[kc, qc, ic] = sced_calib_threshold(Z, F, r1.mle(:), lam, rc.alpha, struct('E', Ec));
dc = max([abs(qc - rc.q) / rc.q, abs(kc - rc.kappa) / rc.kappa, reld(ic.M(:), rc.maxima(:))]);
nfail = nfail + check('calibrated threshold vs reference', ic.index == rc.index && dc < 1e-7, ...
                      sprintf('relative difference %.2e', dc));
[~, inc] = sced_fit(Z, F, r1.mle(:), lam, kc, r1.gamma ^ (-2), struct('maxit', 1));
nfail = nfail + check('first sweep at the calibrated threshold: zero exactly when |b0_k| <= q', ...
                      isequal(inc.supp1(:), abs(r1.mle(:)) > qc) && all(inc.t1 == 1), ...
                      sprintf('support %s, step %g', mat2str(find(inc.supp1)'), max(inc.t1)));

% ====================================================================== data set 2 (ties)
fprintf('\n== data set 2 (same data, times rounded: heavy ties)\n');
r2 = ref.data2;
[X2, D2, I2, Z2] = read_data(fullfile(tdir, r2.file));
F2 = fg_prepare(X2, D2, I2);
nfail = nfail + check('time groups with ties', F2.K == r2.K, sprintf('K = %d', F2.K));
nfail = nfail + check('Kaplan-Meier G(t-) with ties', reld(sum(F2.Gleft), r2.sumGleft) < 1e-12, '');
[f2, g2] = fg_loss_grad(b, Z2, F2);
nfail = nfail + check('loss/gradient with ties vs reference', abs(f2 - r2.loss) < 1e-10 && maxd(g2, r2.grad) < 1e-10, ...
                      sprintf('%.2e / %.2e', abs(f2 - r2.loss), maxd(g2, r2.grad)));
fd2 = dense_loss(b, Z2, X2, D2, I2);
nfail = nfail + check('loss with ties vs dense IPCW implementation', abs(f2 - fd2) < 1e-11, sprintf('%.2e', abs(f2 - fd2)));
V2 = fg_sandwich(Z2(:, act), F2, b(act));
nfail = nfail + check('sandwich with ties vs reference', reld(sqrt(diag(V2)), r2.sandwich_se_fixed) < 1e-9, ...
                      sprintf('%.2e', reld(sqrt(diag(V2)), r2.sandwich_se_fixed)));

% ====================================================================== data set 3 (p = 40)
fprintf('\n== data set 3 (n = 200, p = 40: relaxed LASSO + block update)\n');
r3 = ref.data3;
[X3, D3, I3, Z3] = read_data(fullfile(tdir, r3.file));
F3 = fg_prepare(X3, D3, I3);
[bl, mu] = psh_lasso(Z3, F3);
nfail = nfail + check('relaxed-LASSO initial value vs reference', maxd(bl, r3.lasso_beta) < 1e-5 && reld(mu, r3.lasso_mu) < 1e-8, ...
                      sprintf('%.2e, support %s', maxd(bl, r3.lasso_beta), mat2str(find(bl ~= 0)')));
% unpenalized covariates (Section 4): the default pen gives the same fit; with the first two
% covariates unpenalized they are in the model and the result is the unpenalized PSH fit on its
% support (zero gradient there)
blp = psh_lasso(Z3, F3, [], [], [], [], [], [], true(size(Z3, 2), 1));
pen3 = [false; false; true(size(Z3, 2) - 2, 1)];
[blu, muu] = psh_lasso(Z3, F3, [], [], [], [], [], [], pen3);
Su = find(blu ~= 0);
[~, gu] = fg_loss_grad(blu, Z3, F3);
nfail = nfail + check('relaxed LASSO with unpenalized covariates', isequal(blp, bl) && all(blu(1:2) ~= 0) ...
                      && max(abs(gu(Su))) < 1e-6 && isfinite(muu), ...
                      sprintf('support %s, gradient on support %.1e', mat2str(Su'), max(abs(gu(Su)))));
[bi3, ui3] = sced_init(Z3, F3);
if size(Z3, 2) > F3.n1, want3 = 2; bw3 = bl; else, want3 = 1; bw3 = psh_newton(Z3, F3); end
nfail = nfail + check('initial value rule on data set 3', ui3 == want3 && maxd(bi3, bw3) == 0, ...
                      sprintf('p = %d, n1 = %d, rule %d', size(Z3, 2), F3.n1, ui3));
opt3 = struct('blocks', {make_blocks(size(Z3, 2), 10)}, 'df_max', floor(F3.n1 / 2));
[b3, inf3] = sced_fit(Z3, F3, bl, log(F3.n0), 0.05, 0.002 ^ (-2), opt3);
nfail = nfail + check('SCED block fit (p = 40) vs reference', maxd(b3, r3.block_fit) < 1e-6, ...
                      sprintf('%.2e, iter %d (ref %d), support %s', maxd(b3, r3.block_fit), inf3.iter, ...
                              r3.block_fit_iter, mat2str(find(b3 ~= 0)')));

% ====================================================================== smoke runs
fprintf('\n== smoke runs\n');
t = tic; o1 = sced_sim(struct('N', 3, 'verbose', false));
nfail = nfail + check('sced_sim, paper design (N = 3, p = 10) runs', isequal(size(o1.beta_hat), [10 3]) ...
                      && all(o1.converged) && strcmp(o1.cfg.model, 'psh') && o1.cfg.ebic_xi == 1 ...
                      && isequal(o1.truth(:), o1.Beta(:)), ...
                      sprintf('%.1f s, Pcorr %.2f', toc(t), o1.table_model.Pcorr(1)));
t = tic; o1 = sced_sim(struct('N', 2, 'model', 'csh', 'verbose', false));
nfail = nfail + check('sced_sim, cause-specific design (N = 2, p = 10) runs', ...
                      isequal(size(o1.beta_hat), [10 2]) && all(o1.converged), ...
                      sprintf('%.1f s', toc(t)));
ratio = o1.truth(1) / o1.Beta(1);
nfail = nfail + check('cause-specific design: pseudo-true / beta in (1.1, 1.3), zero elsewhere', ...
                      ratio > 1.1 && ratio < 1.3 && all(o1.truth(o1.Beta == 0) == 0), ...
                      sprintf('ratio %.3f', ratio));
t = tic; o2 = sced_sim(struct('N', 2, 'p', 60, 'schedule', 'block', 'init', 'lasso', 'maxit', 500, ...
                              'target_cr', 0.45, ...
                              'verbose', false, 'ebic_xi_alt', [1 0.5]));
nfail = nfail + check('sced_sim, block update (N = 2, p = 60) runs', isequal(size(o2.beta_hat), [60 2]) ...
                      && all(o2.init_used == 2), ...
                      sprintf('%.1f s, sizes %s', toc(t), mat2str(sum(o2.beta_hat ~= 0, 1))));
nfail = nfail + check('alternative xi on the same fits (xi = 1 equals the main fit)', ...
                      isequal(size(o2.beta_alt), [60 2 2]) && isequal(o2.beta_alt(:, :, 1), o2.beta_hat) ...
                      && height(o2.table_model) == 4, ...
                      sprintf('sizes with xi = 0.5: %s', mat2str(sum(o2.beta_alt(:, :, 2) ~= 0, 1))));

fprintf('\n%s: %d check(s) failed\n', ternary(nfail == 0, 'ALL PASSED', 'FAILED'), nfail);
ok = (nfail == 0);
end


% ---------------------------------------------------------------------- helpers
function nf = check(name, cond, detail)
if cond
    fprintf('  PASS  %-55s %s\n', name, detail);
    nf = 0;
else
    fprintf('  FAIL  %-55s %s\n', name, detail);
    nf = 1;
end
end

function d = maxd(a, b)
d = max(abs(a(:) - b(:)));
end

function d = reld(a, b)
d = max(abs(a(:) - b(:)) ./ max(abs(b(:)), 1e-300));
end

function d = infd(a, b)
% largest difference of two vectors that may hold infinite values (encoded as +-1e300 in the
% reference file); Inf when the infinite entries differ
a = dec_inf(a);  b = dec_inf(b);
if numel(a) ~= numel(b) || ~isequal(isinf(a), isinf(b)) || ~isequal(a(isinf(a)), b(isinf(b)))
    d = Inf;
    return;
end
f = isfinite(a);
if any(f), d = max(abs(a(f) - b(f))); else, d = 0; end
end

function y = dec_inf(x)
y = x(:);
big = abs(y) >= 1e299;
y(big) = sign(y(big)) * Inf;
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

function [X, D, I, Z] = read_data(file)
try
    M = readmatrix(file);
catch
    M = csvread(file); %#ok<CSVRD>
end
X = M(:, 1); D = M(:, 2); I = M(:, 3); Z = M(:, 4:end);
end

function f = dense_loss(beta, Z, X, D, I)
% Literal Fine-Gray loss with explicit IPCW weights G(t-)/G(X_j-) (no sorting tricks).
n = numel(X);
ux = unique(X);
cens = (D == 0);
G = ones(numel(ux), 1);
run = 1;
for k = 1:numel(ux)
    G(k) = run;
    Rk = sum(X >= ux(k));
    dCk = sum(cens & X == ux(k));
    run = run * (1 - dCk / Rk);
end
comp = (D == 1) & (I ~= 1);
ev = (D == 1) & (I == 1);
e = exp(Z * beta);
f = 0;
for i = find(ev)'
    t = X(i);
    Gt = G(ux == t);
    S0 = 0;
    for j = 1:n
        if X(j) >= t
            S0 = S0 + e(j);
        elseif comp(j)
            S0 = S0 + Gt / G(ux == X(j)) * e(j);
        end
    end
    f = f + (Z(i, :) * beta - log(S0));
end
f = -2 * f / n;
end
