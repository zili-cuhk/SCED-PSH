function ok = test_strata()
%TEST_STRATA  Tests of the censoring strata of FG_PREPARE.  Prints PASS/FAIL for every check.

here = fileparts(mfilename('fullpath'));
tdir = fullfile(here, 'test');
ref = jsondecode(fileread(fullfile(tdir, 'strata_testref.json')));
base = jsondecode(fileread(fullfile(tdir, 'sced_testref.json')));
nfail = 0;

for key = {'data1', 'data2'}
    r = ref.(key{1});
    fprintf('\n== %s (%s), three censoring strata\n', key{1}, r.file);
    [X, D, I, Z] = read_data(fullfile(tdir, r.file));
    n = numel(X);
    s = 1 + mod((1:n)' - 1, 3);
    F = fg_prepare(X, D, I, s);
    b = r.beta_fixed(:);
    nfail = nfail + check('time groups and strata', F.K == r.K && F.L == r.L, sprintf('K = %d, L = %d', F.K, F.L));
    nfail = nfail + check('Kaplan-Meier G_s(t-) vs reference', maxd(sum(F.Gleft, 1), r.sumGleft) < 1e-11 && ...
                          maxd(F.Gleft(end, :), r.Gleft_last) < 1e-14, sprintf('%.1e', maxd(sum(F.Gleft, 1), r.sumGleft)));
    ok_km = true;
    for l = 1:3
        il = (s == l);
        Fl = fg_prepare(X(il), D(il), I(il));
        [~, kk] = ismember(Fl.ux, F.ux);
        ok_km = ok_km && isequal(F.Gleft(kk, l), Fl.Gleft) && isequal(F.icomp(il), Fl.icomp) && ...
                isequal(F.atrisk(kk, l), Fl.atrisk) && isequal(F.dC(kk, l), Fl.dC);
    end
    nfail = nfail + check('G_s = Kaplan-Meier of the stratum''s subjects alone', ok_km, '');
    [f, g, H] = fg_hess(b, Z, F);
    nfail = nfail + check('loss vs reference', abs(f - r.loss) < 1e-12, sprintf('%.1e', abs(f - r.loss)));
    nfail = nfail + check('gradient vs reference', maxd(g, r.grad) < 1e-12, sprintf('%.1e', maxd(g, r.grad)));
    nfail = nfail + check('Hessian vs reference', maxd(H, r.hess) < 1e-11, sprintf('%.1e', maxd(H, r.hess)));
    fd = dense_loss_strata(b, Z, X, D, I, s);
    nfail = nfail + check('loss vs literal IPCW loss (n x n weights)', abs(f - fd) < 1e-11, sprintf('%.1e', abs(f - fd)));
    h = 1e-6; p = size(Z, 2); gfd = zeros(p, 1); Hfd = zeros(p);
    for j = 1:p
        ej = zeros(p, 1); ej(j) = h;
        [fp, gp] = fg_loss_grad(b + ej, Z, F);
        [fm, gm] = fg_loss_grad(b - ej, Z, F);
        gfd(j) = (fp - fm) / (2 * h);
        Hfd(:, j) = (gp - gm) / (2 * h);
    end
    nfail = nfail + check('gradient vs finite differences', maxd(g, gfd) < 1e-6, sprintf('%.1e', maxd(g, gfd)));
    nfail = nfail + check('Hessian vs finite differences', maxd(H, Hfd) < 1e-5, sprintf('%.1e', maxd(H, Hfd)));
    [V, ax] = fg_sandwich(Z, F, b);
    nfail = nfail + check('sandwich A vs reference', reld(ax.A, r.A) < 1e-11, sprintf('%.1e', reld(ax.A, r.A)));
    nfail = nfail + check('sandwich B (Kaplan-Meier corrections) vs reference', ...
                          maxd(ax.B, r.B) < 1e-11 * max(abs(r.B(:))), sprintf('%.1e', maxd(ax.B, r.B) / max(abs(r.B(:)))));
    nfail = nfail + check('standard errors vs reference', reld(sqrt(diag(V)), r.se) < 1e-10, ...
                          sprintf('%.1e', reld(sqrt(diag(V)), r.se)));
    psi = ax.U - ax.eta;
    nfail = nfail + check('first contributions eta_i and psi_i vs reference', maxd(ax.eta(1:5, :), r.eta_first5) < 1e-12 ...
                          && maxd(psi(1:5, :), r.psi_first5) < 1e-12, '');
    zs = 0;
    for l = 1:3, zs = max(zs, max(abs(sum(psi(s == l, :), 1)))); end
    nfail = nfail + check('Kaplan-Meier corrections sum to zero in each stratum', zs < 1e-12, sprintf('%.1e', zs));
    [A2, U2] = fg_scores(Z, F, b);
    nfail = nfail + check('FG_SCORES = FG_SANDWICH (A and U)', isequal(A2, ax.A) && isequal(U2, ax.U), '');
    [~, v, S0, e] = fg_core(Z * b, F);
    hd = fg_diag_curv(Z, F, v, S0, e);
    nfail = nfail + check('diagonal curvature = diagonal of the Hessian', maxd(hd, diag(H)) < 1e-12, ...
                          sprintf('%.1e', maxd(hd, diag(H))));
    nm = {'gamma'; 'alpha'; 'beta'};
    Fn = fg_prepare(X, D, I, nm(s));
    [fn, gn, Hn] = fg_hess(b, Z, Fn);
    Vn = fg_sandwich(Z, Fn, b);
    nfail = nfail + check('labels and order of the strata do not matter', abs(fn - f) < 1e-13 && maxd(gn, g) < 1e-13 && ...
                          maxd(Hn, H) < 1e-12 && reld(sqrt(diag(Vn)), sqrt(diag(V))) < 1e-11, '');
    F0 = fg_prepare(X, D, I);
    F7 = fg_prepare(X, D, I, 7 * ones(n, 1));
    Fa = fg_prepare(X, D, I, repmat({'a'}, n, 1));
    [f0, g0, H0] = fg_hess(b, Z, F0);
    [f7, g7, H7] = fg_hess(b, Z, F7);
    nfail = nfail + check('constant labels = no strata (exactly)', isequal(F7, F0) && isequal(Fa, F0) && ...
                          isequal([f7; g7; H7(:)], [f0; g0; H0(:)]) && isequal(fg_sandwich(Z, F7, b), fg_sandwich(Z, F0, b)), '');
    if strcmp(key{1}, 'data1')
        nfail = nfail + check('pooled weights: loss of the reference', abs(f0 - r.loss_pooled) < 1e-12 && ...
                              abs(f0 - base.data1.loss) < 1e-10, sprintf('stratified %.6f, pooled %.6f', f, f0));
        bm = psh_newton(Z, F);
        nfail = nfail + check('unpenalized PSH estimate with strata vs reference', maxd(bm, r.mle) < 1e-7, ...
                              sprintf('%.1e', maxd(bm, r.mle)));
        Vm = fg_sandwich(Z, F, bm);
        nfail = nfail + check('its standard errors vs reference', reld(sqrt(diag(Vm)), r.mle_se) < 1e-6, ...
                              sprintf('%.1e', reld(sqrt(diag(Vm)), r.mle_se)));
        lam = log(F.n0); kap = base.data1.kappa; th = base.data1.gamma ^ (-2);
        [bf, info] = sced_fit(Z, F, bm, lam, kap, th, struct('tol', 1e-12, 'kkt_tol', 1e-6));
        nfail = nfail + check('SCED with strata converges (KKT conditions)', info.kkt < 1e-5 && all(isfinite(bf)), ...
                              sprintf('KKT %.1e, %d selected', info.kkt, nnz(bf)));
    end
end

fprintf('\n%s: %d check(s) failed\n', ternary(nfail == 0, 'ALL PASSED', 'FAILED'), nfail);
ok = (nfail == 0);
end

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

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

function [X, D, I, Z] = read_data(file)
try
    M = readmatrix(file);
catch
    M = csvread(file);  %#ok<CSVRD>
end
X = M(:, 1); D = M(:, 2); I = M(:, 3); Z = M(:, 4:end);
end

function f = dense_loss_strata(beta, Z, X, D, I, s)
% Literal Fine-Gray loss with explicit IPCW weights G_s(t-)/G_s(X_j-).
n = numel(X);
cens = (D == 0);
comp = (D == 1) & (I ~= 1);
ev = (D == 1) & (I == 1);
Gs = @(t, l) km_left(X(s == l), cens(s == l), t);
e = exp(Z * beta);
f = 0;
for i = find(ev)'
    t = X(i);
    S0 = 0;
    for j = 1:n
        if X(j) >= t
            S0 = S0 + e(j);
        elseif comp(j)
            S0 = S0 + Gs(t, s(j)) / Gs(X(j), s(j)) * e(j);
        end
    end
    f = f + (Z(i, :) * beta - log(S0));
end
f = -2 * f / n;
end

function G = km_left(X, cens, t)
% Kaplan-Meier estimate of P(C >= t) from times X and censoring indicators cens
G = 1;
for u = unique(X(X < t))'
    G = G * (1 - sum(cens & X == u) / sum(X >= u));
end
end
