function [kap, q, info] = sced_kkt_threshold(Z, F, S, lam, alpha, opt)
%SCED_KKT_THRESHOLD  KKT-calibrated screening threshold of SCED, for any number of covariates
%   (Section 2.7 and Proposition 4 of the paper).
%
%   [kap, q] = SCED_KKT_THRESHOLD(Z, F, S, lam, alpha)
%   [kap, q, info] = SCED_KKT_THRESHOLD(Z, F, S, lam, alpha, opt)
%
%   S is a pilot model (indices, or a p x 1 logical vector; SCED with the default rule in the
%   paper), lam the global penalty level and alpha a vector of levels in (0,1).  With bbar the
%   unpenalized PSH refit on S (zero elsewhere), N the other covariates, A and U_i the information
%   and the IPCW score contributions at bbar (FG_SCORES, sum scale), the zero conditions of the
%   update (8) at the refit compare
%       W_k = grad_k l(bbar) = -(2/n) sum_i Ut_ik,   Ut_i = U_iN - A_NS A_SS^{-1} U_iS,  k in N,
%   with lambda*kappa.  The threshold is
%       lam*kap = q,  q = the ceil((1-alpha)*B)-th smallest of the B values max_{k in N} |W*_bk|,
%       W*_b = -(2/n) sum_i e_ib (Ut_i - mean(Ut)),   e_ib independent N(0,1),
%   a multiplier-bootstrap approximation of the (1-alpha) quantile of max_{k in N} |W_k| (Gaussian
%   approximation of Chernozhukov, Chetverikov and Kato, 2013).  Nothing is inverted but A_SS, so
%   p may exceed the number of cause-1 events.  Proposition 4: when S contains the true active set,
%   the SCED fixed point on the true model meets every zero condition with probability at least
%   1 - alpha - o(1); SCED_FIT_CURV makes these conditions the ones that decide its zeros.
%
%   opt.B       number of multiplier draws (default 2000)
%   opt.stream  RandStream for the multipliers (default []: the global stream)
%   opt.E       n x B matrix of multipliers used instead of random draws (tests, simulations)
%   kap, q      1 x numel(alpha)
%   info.M (1 x B: the maxima), info.B, info.index (the order statistics used), info.S, info.N,
%   info.refit (p x 1), info.wmax (the observed max_{k in N} |grad_k l(bbar)|).

if nargin < 6, opt = struct(); end
if ~isfield(opt, 'B') || isempty(opt.B), opt.B = 2000; end
if ~isfield(opt, 'stream'), opt.stream = []; end
if ~isfield(opt, 'E'), opt.E = []; end
alpha = alpha(:)';
if any(~(alpha > 0 & alpha < 1))
    error('sced_kkt_threshold:alpha', 'alpha must lie in (0, 1).');
end
[n, p] = size(Z);
if islogical(S), S = find(S(:)); end
S = sort(S(:));
N = setdiff((1:p)', S);
bbar = zeros(p, 1);
if ~isempty(S)
    bbar(S) = psh_newton(Z(:, S), F);
end
[A, U] = fg_scores(Z, F, bbar);
if isempty(S)
    Ut = U(:, N);
else
    Ut = U(:, N) - U(:, S) * (A(S, S) \ A(S, N));
end
Ut = Ut - mean(Ut, 1);
if isempty(opt.E)
    if isempty(opt.stream)
        E = randn(n, opt.B);
    else
        E = randn(opt.stream, n, opt.B);
    end
else
    E = opt.E;
end
B = size(E, 2);
if isempty(N)
    M = zeros(1, B);
else
    M = max(abs(-(2 / n) * (E' * Ut)), [], 2)';      % 1 x B maxima over the covariates in N
end
Ms = sort(M);
k = ceil((1 - alpha) * B - 1e-9);
q = Ms(k);
kap = q / lam;
[~, g] = fg_loss_grad(bbar, Z, F);
if isempty(N), wmax = 0; else, wmax = max(abs(g(N))); end
info = struct('M', M, 'B', B, 'index', k, 'S', S, 'N', N, 'refit', bbar, 'wmax', wmax);
end
