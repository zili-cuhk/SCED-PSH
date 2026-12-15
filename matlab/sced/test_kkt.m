function ok = test_kkt()
%TEST_KKT  Tests of the code of the KKT-calibrated threshold (Section 2.7 and Proposition 4 of the
%   paper): FG_SCORES, FG_DIAG_CURV, SCED_KKT_THRESHOLD and SCED_FIT_CURV.
%   1. MATLAB vs reference values computed by an independent Python implementation (folder test/,
%      kkt_testref.json) on data set 4 (n = 120, p = 60, n1 = 36 < p; sced_testdata4.csv) and on
%      data set 1 of TEST_SCED (p = 10): curvatures, refit on a pilot model, information and IPCW
%      score contributions of all covariates, bootstrap maxima and thresholds for given
%      multipliers, and fits with curvature steps (estimate, iterations, step parameters).
%   2. Internal checks: FG_SCORES against FG_SANDWICH and FG_DIAG_CURV against the diagonal of
%      FG_HESS; at the fit with curvature steps, every zero coefficient meets its zero condition
%      and the selection event of SI_SCED holds with the step parameters of the fit; with the same
%      threshold, the common step of SCED_FIT keeps a covariate that the curvature steps remove
%      (the band of Section 2.7).
%   Prints PASS/FAIL for every check; ok is true when everything passes.
here = fileparts(mfilename('fullpath'));
tdir = fullfile(here, 'test');
ref = jsondecode(fileread(fullfile(tdir, 'kkt_testref.json')));
nfail = 0;

% ====================================================================== data set 4 (p > n1)
R = ref.data4;
[X, D, I, Z] = read_data(fullfile(tdir, R.file));
F = fg_prepare(X, D, I);
[n, p] = size(Z);
fprintf('\n== data set 4 (n = %d, p = %d, n1 = %d)\n', n, p, F.n1);
nfail = nfail + check('n0 / n1', F.n0 == R.n0 && F.n1 == R.n1, sprintf('n0 = %d, n1 = %d', F.n0, F.n1));
try
    b = R.beta_fixed(:);
    [~, v, S0, e] = fg_core(Z * b, F);
    h = fg_diag_curv(Z, F, v, S0, e);
    [~, ~, H] = fg_hess(b, Z, F);
    nfail = nfail + check('curvatures vs reference', reld(h, R.h) < 1e-11, sprintf('%.2e', reld(h, R.h)));
    nfail = nfail + check('curvatures vs diagonal of the Hessian', reld(h, diag(H)) < 1e-11, ...
                          sprintf('%.2e', reld(h, diag(H))));
catch err
    nfail = nfail + check('curvatures', false, err.message);
end
S = R.S(:);
try
    full = zeros(p, 1);
    full(S) = psh_newton(Z(:, S), F);
    nfail = nfail + check('refit on the pilot model vs reference', maxd(full, R.refit) < 1e-8, ...
                          sprintf('%.2e', maxd(full, R.refit)));
    [A, U] = fg_scores(Z, F, full);
    eA = maxd(A, R.A) / max(abs(R.A(:)));
    eU = maxd(U, R.U) / max(abs(R.U(:)));
    nfail = nfail + check('information and score contributions (all p) vs reference', ...
                          eA < 1e-9 && eU < 1e-9, sprintf('%.2e / %.2e', eA, eU));
catch err
    nfail = nfail + check('information and score contributions', false, err.message);
end
try
    B = R.B;
    [ii, bb] = ndgrid(1:n, 1:B);
    E = sqrt(2) * sin(0.37 * ii .* bb + 0.11 * ii + 0.07 * bb);
    [kap, q, info] = sced_kkt_threshold(Z, F, S, R.lam, [0.05 0.2], struct('E', E));
    eM = maxd(info.M, R.M) / max(R.M);
    nfail = nfail + check('bootstrap maxima vs reference', eM < 1e-9, sprintf('%.2e', eM));
    nfail = nfail + check('thresholds (alpha 0.05, 0.2) vs reference', reld(q, R.q) < 1e-9 ...
                          && maxd(kap, q / R.lam) == 0 && q(1) >= q(2), ...
                          sprintf('%.2e: q = %s', reld(q, R.q), mat2str(q, 4)));
    nfail = nfail + check('observed largest gradient outside the pilot model', ...
                          abs(info.wmax - R.wmax) < 1e-8, sprintf('%.2e', abs(info.wmax - R.wmax)));
catch err
    nfail = nfail + check('KKT-calibrated threshold', false, err.message);
end
try
    [bc, ic] = sced_fit_curv(Z, F, R.b0(:), R.lam, R.kap, R.th);
    nfail = nfail + check('fit with curvature steps vs reference', maxd(bc, R.fit_curv) < 1e-8 ...
                          && ic.iter == R.fit_curv_iter && isequal(bc ~= 0, R.fit_curv(:) ~= 0), ...
                          sprintf('%.2e, iter %d (ref %d), support %s', maxd(bc, R.fit_curv), ic.iter, ...
                                  R.fit_curv_iter, mat2str(find(bc ~= 0)')));
    nfail = nfail + check('step parameters of the last sweep vs reference', ...
                          reld(ic.t, R.fit_curv_t) < 1e-8, sprintf('%.2e', reld(ic.t, R.fit_curv_t)));
    [~, g] = fg_loss_grad(bc, Z, F);
    z = bc == 0;
    nfail = nfail + check('zero conditions at the fit', max(abs(g(z))) <= R.lam * R.kap, ...
                          sprintf('max |grad| %.4f <= %.4f', max(abs(g(z))), R.lam * R.kap));
    o = si_sced(Z, F, bc, R.lam, R.kap, ic.t);
    nfail = nfail + check('selection event with the curvature steps (SI_SCED)', o.in_event ...
                          && all(isfinite(o.se)), sprintf('selected %s', mat2str(o.S')));
    bt = sced_fit(Z, F, R.b0(:), R.lam, R.kap, R.th, struct('blocks', {{(1:p)'}}));
    nfail = nfail + check('same threshold, common step: support vs reference', ...
                          isequal(find(bt ~= 0), R.fit_common_support(:)) && nnz(bt) > nnz(bc), ...
                          sprintf('support %s', mat2str(find(bt ~= 0)')));
catch err
    nfail = nfail + check('fit with curvature steps', false, err.message);
end

% ====================================================================== data set 1 (p = 10)
R1 = ref.data1;
[X1, D1, I1, Z1] = read_data(fullfile(tdir, R1.file));
F1 = fg_prepare(X1, D1, I1);
fprintf('\n== data set 1 (n = %d, p = %d, n1 = %d)\n', size(Z1, 1), size(Z1, 2), F1.n1);
try
    [A1, U1] = fg_scores(Z1, F1, R1.b0(:));
    [~, ax] = fg_sandwich(Z1, F1, R1.b0(:));
    e1 = max(maxd(A1, ax.A) / max(abs(ax.A(:))), maxd(U1, ax.U) / max(abs(ax.U(:))));
    nfail = nfail + check('information and score contributions vs FG_SANDWICH', e1 < 1e-13, ...
                          sprintf('%.2e', e1));
    [bc1, ic1] = sced_fit_curv(Z1, F1, R1.b0(:), R1.lam, R1.kap, R1.th);
    nfail = nfail + check('fit with curvature steps vs reference', maxd(bc1, R1.fit_curv) < 1e-8 ...
                          && ic1.iter == R1.fit_curv_iter, ...
                          sprintf('%.2e, iter %d (ref %d), support %s', maxd(bc1, R1.fit_curv), ...
                                  ic1.iter, R1.fit_curv_iter, mat2str(find(bc1 ~= 0)')));
    [~, g1] = fg_loss_grad(bc1, Z1, F1);
    z1 = bc1 == 0;
    nfail = nfail + check('zero conditions at the fit', max(abs(g1(z1))) <= R1.lam * R1.kap, ...
                          sprintf('max |grad| %.4f <= %.4f', max(abs(g1(z1))), R1.lam * R1.kap));
catch err
    nfail = nfail + check('data set 1', false, err.message);
end

fprintf('\n%s: %d check(s) failed\n', ternary(nfail == 0, 'ALL PASSED', 'FAILED'), nfail);
ok = (nfail == 0);
end


% ---------------------------------------------------------------------- helpers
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
