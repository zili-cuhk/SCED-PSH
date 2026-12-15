function ok = test_cert()
%TEST_CERT  Tests of SCED_CERTIFY, the explicit ranges of gamma and kappa of Proposition 5 of the
%   paper.
%   1. MATLAB vs reference values computed by an independent Python implementation (folder test/,
%      cert_testref.json) on data set 4 of TEST_KKT (n = 120, p = 60) and data set 1 of TEST_SCED
%      (p = 10), with the model S = {1, 2, 6}: the refit on S, the quantities D, T, c, h, K and the
%      curvatures on S, and for the four values of gamma of the candidate set the radius r, the
%      shrinkage bound rho and the window (klo, khi) of kappa (also for curvature steps), and the
%      largest gamma gbar.
%   2. Internal checks of Proposition 5(a): the bounds of Lemma A1(e) on psi' and psi''; the ratio
%      bound of Lemma A8 on the Hessian of the loss; at kappa in the middle of the window, the
%      stationary point of the objective restricted to S (Newton) is within rho of the refit,
%      every coefficient outside S meets its zero condition strictly, the coefficients of S exceed
%      the threshold, and SCED_FIT started there (common step) returns it; on data set 1, the same
%      for SCED_FIT_CURV (curvature steps) at kappa in the middle of its window.
%   Prints PASS/FAIL for every check; ok is true when everything passes.
here = fileparts(mfilename('fullpath'));
tdir = fullfile(here, 'test');
ref = jsondecode(fileread(fullfile(tdir, 'cert_testref.json')));
gams = ref.gams(:)';
nfail = 0;

% ---------------------------------------------------------------------- Lemma A1(e)
u = logspace(-7, 1, 400)';
worst = 0;
for gm = [1e-4 5e-4 4.57e-3 0.05 0.5]
    for kc = [0 0.3 0.9 0.999]                 % kappa*gamma
        kap = kc / gm;
        th = gm ^ (-2);
        b1 = (2 * gm ^ 2 ./ u .^ 3) .* (1 + gm ./ (2 * u));
        b2 = (6 * gm ^ 2 ./ u .^ 4) .* (1 + gm ./ u + gm ^ 2 ./ (3 * u .^ 2));
        worst = max([worst; sced_dpsi(u, kap, th) ./ b1; abs(sced_d2psi(u, kap, th)) ./ b2]);
    end
end
nfail = nfail + check('bounds on psi'' and psi'''' (Lemma A1(e))', worst <= 1 + 1e-12, ...
                      sprintf('largest ratio %.6f', worst));

for key = {'data4', 'data1'}
    R = ref.(key{1});
    [X, D, I, Z] = read_data(fullfile(tdir, R.file));
    F = fg_prepare(X, D, I);
    [n, p] = size(Z);
    S = R.S(:);
    lam = R.lam;
    fprintf('\n== %s (n = %d, p = %d), S = %s\n', key{1}, n, p, mat2str(S'));
    try
        o0 = sced_certify(Z, F, S, lam, gams);
        nfail = nfail + check('refit on S vs reference', maxd(o0.b, R.b) < 1e-8, sprintf('%.2e', maxd(o0.b, R.b)));
        e0 = max([reld(o0.klo, R.klo), reld(o0.khi, R.khi), reld(o0.rho, R.rho)]);
        nfail = nfail + check('windows with the own refit vs reference', e0 < 1e-6, sprintf('%.2e', e0));
        o = sced_certify(Z, F, S, lam, gams, struct('b', R.b(:)));
        eq = max([reld([o.D o.T o.c o.h o.K], [R.D R.T R.c R.h R.K]), reld(o.hS, R.hS)]);
        nfail = nfail + check('D, T, c, h, K and curvatures on S vs reference', eq < 1e-10, sprintf('%.2e', eq));
        ew = max([reld(o.r, R.r), reld(o.rho, R.rho), reld(o.klo, R.klo), reld(o.khi, R.khi), ...
                  reld(o.khi_curv, R.khi_curv)]);
        nfail = nfail + check('r, rho and windows of kappa vs reference', ew < 1e-9, sprintf('%.2e', ew));
        eg = abs(o.gbar - R.gbar) / R.gbar;
        nfail = nfail + check('largest gamma vs reference', eg < 1e-6, ...
                              sprintf('%.2e (gbar = %.5f)', eg, o.gbar));
        mono = all(diff(o.klo) >= 0) && all(diff(o.khi) <= 0) && all(diff(o.rho) > 0);
        nfail = nfail + check('windows shrink as gamma grows', mono, ...
                              sprintf('klo %s, khi %s', mat2str(o.klo, 4), mat2str(o.khi, 4)));
    catch err
        nfail = nfail + check('SCED_CERTIFY', false, err.message);
        continue;
    end
    % Lemma A8: Hessian ratio at the refit and a nearby point
    try
        dirn = zeros(p, 1);
        dirn(S) = 0.05 * sin((1:numel(S))' + 0.3);
        M = max(abs(Z * dirn));
        A = [S; setdiff((1:6)', S)];            % a principal submatrix (the full Hessian is
        [~, ~, H0] = fg_hess(o.b(A), Z(:, A), F);   % singular when p exceeds n1)
        [~, ~, H1] = fg_hess(o.b(A) + dirn(A), Z(:, A), F);
        L0 = chol((H0 + H0') / 2, 'lower');
        G = L0 \ ((H1 + H1') / 2) / L0';
        ev = eig((G + G') / 2);
        nfail = nfail + check('Hessian ratio bound (Lemma A8)', min(ev) >= exp(-2 * M) * (1 - 1e-8) ...
                              && max(ev) <= exp(2 * M) * (1 + 1e-8), ...
                              sprintf('eigenvalues in [%.4f, %.4f], bounds [%.4f, %.4f]', min(ev), max(ev), ...
                                      exp(-2 * M), exp(2 * M)));
    catch err
        nfail = nfail + check('Hessian ratio bound', false, err.message);
    end
    % Proposition 5(a) at kappa in the middle of the window of the second gamma
    try
        ig = R.ig_mid;
        kap = (o.klo(ig) + o.khi(ig)) / 2;
        gm = gams(ig);
        bh = oracle_sced(Z, F, S, o.b, lam, kap, gm);
        nfail = nfail + check('stationary point on S vs reference', maxd(bh, R.oracle) < 1e-8, ...
                              sprintf('%.2e', maxd(bh, R.oracle)));
        N = setdiff((1:p)', S);
        [~, g] = fg_loss_grad(bh, Z, F);
        conds = norm(bh - o.b) <= o.rho(ig) && max(abs(g(N))) < lam * kap ...
                && min(abs(bh(S))) * o.tstar > lam * kap && all(sign(bh(S)) == sign(o.b(S)));
        nfail = nfail + check('conclusions of Proposition 5(a)', conds, ...
                              sprintf('dist %.2e <= rho %.2e, max|grad_N| %.4f < %.4f < %.4f', ...
                                      norm(bh - o.b), o.rho(ig), max(abs(g(N))), lam * kap, ...
                                      min(abs(bh(S)))));
        [bf, info] = sced_fit(Z, F, bh, lam, kap, gm ^ (-2), struct('blocks', {{(1:p)'}}));
        nfail = nfail + check('fixed point of the update (8), common step', maxd(bf, bh) < 1e-8 ...
                              && isequal(find(bf ~= 0), S), sprintf('%.2e after %d sweep(s)', maxd(bf, bh), info.iter));
        if strcmp(key{1}, 'data1')
            kc = (o.klo(ig) + o.khi_curv(ig)) / 2;
            bc = oracle_sced(Z, F, S, o.b, lam, kc, gm);
            [bfc, infc] = sced_fit_curv(Z, F, bc, lam, kc, gm ^ (-2));
            nfail = nfail + check('fixed point with curvature steps (SCED_FIT_CURV)', maxd(bfc, bc) < 1e-8 ...
                                  && isequal(find(bfc ~= 0), S), ...
                                  sprintf('%.2e after %d sweep(s), kappa = %.4f < %.4f', maxd(bfc, bc), ...
                                          infc.iter, kc, o.khi_curv(ig)));
        end
    catch err
        nfail = nfail + check('Proposition 5(a)', false, err.message);
    end
end

fprintf('\n%s: %d check(s) failed\n', ternary(nfail == 0, 'ALL PASSED', 'FAILED'), nfail);
ok = (nfail == 0);
end


% ---------------------------------------------------------------------- helpers
function b = oracle_sced(Z, F, S, b0, lam, kap, gm)
% stationary point of the SCED objective restricted to S near b0 (Newton steps)
th = gm ^ (-2);
b = b0(:);
for it = 1:100
    [~, g] = fg_loss_grad(b, Z, F);
    [~, ~, H] = fg_hess(b(S), Z(:, S), F);
    u = abs(b(S));
    step = (H + lam * diag(sced_d2psi(u, kap, th))) \ (g(S) + lam * sced_dpsi(u, kap, th) .* sign(b(S)));
    b(S) = b(S) - step;
    if max(abs(step)) < 1e-14, break; end
end
end

function nf = check(name, cond, detail)
if cond
    fprintf('  PASS  %-58s %s\n', name, detail);
    nf = 0;
else
    fprintf('  FAIL  %-58s %s\n', name, detail);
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
    M = csvread(file); %#ok<CSVRD>
end
X = M(:, 1); D = M(:, 2); I = M(:, 3); Z = M(:, 4:end);
end
