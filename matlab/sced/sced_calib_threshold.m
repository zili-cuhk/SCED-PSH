function [kap, q, info] = sced_calib_threshold(Z, F, b0, lam, alpha, opt)
%SCED_CALIB_THRESHOLD  Error-calibrated screening threshold of SCED (Section 2.7 and Proposition 3
%   of the paper).
%
%   [kap, q] = SCED_CALIB_THRESHOLD(Z, F, b0, lam, alpha)
%   [kap, q, info] = SCED_CALIB_THRESHOLD(Z, F, b0, lam, alpha, opt)
%
%   b0 is the unpenalized PSH estimate on all covariates (PSH_NEWTON), lam the global penalty level
%   (log(n0)) and alpha in (0,1).  The threshold of the screening step is
%       lam*kap = t0*q,  q = the ceil((1-alpha)*B)-th smallest of the B values max_k |Z*_bk|,
%       Z*_b = A^{-1} sum_i e_ib U_i,   e_ib independent N(0,1),
%   with A and U_i the information and the IPCW-corrected score contributions at b0 (FG_SANDWICH,
%   sum scale).  Given the data, Z*_b ~ N(0, V), V the Fine-Gray sandwich covariance of b0, so q
%   is a Monte Carlo approximation of the (1-alpha) quantile of max_k |N(0, V)_k|.  The first
%   sweep of SCED_FIT started at b0 with the step parameter t0 sets coefficient k to zero exactly
%   when |b0_k| <= q, and by Proposition 3 it retains a covariate without effect with probability
%   at most alpha + o(1).  The full-coordinate update is assumed (all coordinates in one block).
%
%   opt.B       number of multiplier draws (default 2000)
%   opt.t0      initial step parameter of SCED_FIT (default 1)
%   opt.stream  RandStream for the multipliers (default []: the global stream)
%   opt.E       n x B matrix of multipliers used instead of random draws (tests)
%   info.M (1 x B: the maxima), info.V (sandwich covariance of b0), info.B, info.index (the order
%   statistic used).

if nargin < 6, opt = struct(); end
if ~isfield(opt, 'B') || isempty(opt.B), opt.B = 2000; end
if ~isfield(opt, 't0') || isempty(opt.t0), opt.t0 = 1; end
if ~isfield(opt, 'stream'), opt.stream = []; end
if ~isfield(opt, 'E'), opt.E = []; end
if ~(alpha > 0 && alpha < 1)
    error('sced_calib_threshold:alpha', 'alpha must lie in (0, 1).');
end
n = size(Z, 1);
[V, aux] = fg_sandwich(Z, F, b0(:));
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
Zs = aux.A \ (aux.U' * E);                       % p x B draws of A^{-1} sum_i e_i U_i
M = max(abs(Zs), [], 1);
Ms = sort(M);
k = ceil((1 - alpha) * B - 1e-9);
q = Ms(k);
kap = opt.t0 * q / lam;
info = struct('M', M, 'V', V, 'B', B, 'index', k);
end
