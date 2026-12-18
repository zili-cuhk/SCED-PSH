function [kap, q, info] = sced_calib_threshold(Z, F, b0, lam, alpha, opt)
%SCED_CALIB_THRESHOLD  Error-calibrated screening threshold (Section 2.7, Proposition 3).
%
%   [kap, q, info] = SCED_CALIB_THRESHOLD(Z, F, b0, lam, alpha, opt)
%     b0      unpenalized PSH estimate
%     opt.B   number of multiplier draws (default 2000)
%     opt.t0  initial step parameter (default 1)
%     opt.stream, opt.E   random stream, or given multipliers (n x B)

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
Zs = aux.A \ (aux.U' * E);
M = max(abs(Zs), [], 1);
Ms = sort(M);
k = ceil((1 - alpha) * B - 1e-9);
q = Ms(k);
kap = opt.t0 * q / lam;
info = struct('M', M, 'V', V, 'B', B, 'index', k);
end
