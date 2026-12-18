function [kap, q, info] = sced_kkt_threshold(Z, F, S, lam, alpha, opt)
%SCED_KKT_THRESHOLD  KKT-calibrated screening threshold (Section 2.7, Proposition 4).
%
%   [kap, q, info] = SCED_KKT_THRESHOLD(Z, F, S, lam, alpha, opt)
%     S       pilot model (indices or p x 1 logical)
%     alpha   vector of levels
%     opt.B   number of multiplier draws (default 2000)
%     opt.stream, opt.E   random stream, or given multipliers (n x B)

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
    M = max(abs(-(2 / n) * (E' * Ut)), [], 2)';
end
Ms = sort(M);
k = ceil((1 - alpha) * B - 1e-9);
q = Ms(k);
kap = q / lam;
[~, g] = fg_loss_grad(bbar, Z, F);
if isempty(N), wmax = 0; else, wmax = max(abs(g(N))); end
info = struct('M', M, 'B', B, 'index', k, 'S', S, 'N', N, 'refit', bbar, 'wmax', wmax);
end
