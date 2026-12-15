function res = run_deff_cell(id, out_dir, fit_dir, nbig, M)
%RUN_DEFF_CELL  Design effect of the Fine-Gray score of the inactive covariates (Supplementary
%   Section S3.14, Table S19) in cell id of PAPER_CELLS (cells 13-44; data from the PSH model).
%
%   res = RUN_DEFF_CELL(id, out_dir, fit_dir)
%   res = RUN_DEFF_CELL(id, out_dir, fit_dir, nbig, M)
%
%   With S the true active set and N the inactive covariates, the IPCW score u_N of N adjusted for
%   S, u_N - A_NS A_SS^{-1} u_S, has covariance B_{N|S} = B_NN - A_NS A_SS^{-1} B_SN - B_NS A_SS^{-1} A_SN
%   + A_NS A_SS^{-1} B_SS A_SS^{-1} A_SN, while the information is A_{N|S} = A_NN - A_NS A_SS^{-1} A_SN
%   (A and B per subject, at the true coefficients, from FG_SANDWICH on one large sample of nbig
%   subjects of the cell's design; default 1e5).  Adding the inactive covariate j to the true model
%   lowers -2 l_n by about T_j = (adjusted score_j)^2 / A_{jj|S}, which is lambda_j chi^2_1 with
%   the design effect lambda_j = B_{jj|S} / A_{jj|S}.  A criterion with cost c per covariate
%   therefore prefers a model with an inactive covariate added when max_j T_j > c: c = 2 log(n)
%   for the criterion (9), log(n) for the BIC and log(n) + 2 log(p) for the EBIC with xi = 1.  The
%   probability P(max_j T_j > c) is computed from M draws of the adjusted scores (default 1e5).
%   The censoring limit tau is that of the cell's SCED fits (fit_dir/<tag>_arrays.mat).
%
%   Saved: out_dir/<tag>_deff.mat with lambda (design effects of the inactive covariates), cuts,
%   pred (P(max_j T_j > c) for the three criteria), the design, nbig and M.
if nargin < 4 || isempty(nbig), nbig = 1e5; end
if nargin < 5 || isempty(M), M = 1e5; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
c = paper_cells(id);
f = fullfile(fit_dir, [c.tag '_arrays.mat']);
if exist(f, 'file') ~= 2
    error('run_deff_cell:noFit', 'the SCED results of cell %d (%s) are missing', id, f);
end
a = load(f, 'Beta', 'tau');
n = c.n;  p = c.p;
cfg = sced_default_cfg();
Beta = a.Beta(:);
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
fprintf('cell %d (psh): %s, design effect, nbig = %d\n', id, c.tag, nbig);
s = RandStream('mt19937ar', 'Seed', id + 4e6);
prev = RandStream.setGlobalStream(s);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
Zb = randn(nbig, p) * chol(Sigma);
[X, D, I] = gen_cr_data(Zb, Beta, Beta2, 'psh', cfg.p0, a.tau);
Fb = fg_prepare(X, D, I);
[~, aux] = fg_sandwich(Zb, Fb, Beta);
A = aux.A / nbig;
B = aux.B / nbig;
S = find(Beta ~= 0);
N = find(Beta == 0);
Mx = A(N, S) / A(S, S);
AN = A(N, N) - Mx * A(S, N);
BN = B(N, N) - Mx * B(S, N) - B(N, S) * Mx' + Mx * B(S, S) * Mx';
BN = (BN + BN') / 2;
lambda = diag(BN) ./ diag(AN);
[Rb, flag] = chol(BN);
if flag ~= 0                                   % not numerically positive definite
    [V, E] = eig(BN);
    Rb = diag(sqrt(max(diag(E), 0))) * V';
end
rs = RandStream('mt19937ar', 'Seed', id + 5e6);
U = randn(rs, M, numel(N)) * Rb;
T = U .^ 2 ./ diag(AN)';
cuts = [2 * log(n), log(n), log(n) + 2 * log(p)];
pred = mean(max(T, [], 2) > cuts, 1);
fprintf('design effects: mean %.3f, max %.3f; P(an inactive covariate lowers (9), BIC, EBIC): %s\n', ...
        mean(lambda), max(lambda), mat2str(pred, 3));
res = struct('lambda', lambda, 'cuts', cuts, 'crit', {{'ic9', 'bic', 'ebic'}}, 'pred', pred, ...
             'Beta', Beta, 'act', S, 'tau', a.tau, 'n', n, 'p', p, 'rho', c.rho, 'target_cr', c.cr, ...
             'signal', c.signal, 'case_', c.case_, 'cell', id, 'tag', c.tag, 'nbig', nbig, 'M', M, ...
             'events', [mean(D == 1 & I == 1), mean(D == 1 & I == 0), mean(D == 0)]);
save(fullfile(out_dir, [c.tag '_deff.mat']), '-struct', 'res', '-v7');
end
