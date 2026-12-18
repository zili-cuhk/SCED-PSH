function out = si_sced(Z, F, beta, lam, kap, t, pen, alpha)
%SI_SCED  Naive and selective confidence intervals and p-values after SCED (Section 2.6).
%
%   out = SI_SCED(Z, F, beta, lam, kap, t)
%   out = SI_SCED(Z, F, beta, lam, kap, t, pen, alpha)
%     t       step parameters of the last screening (info.t of SCED_FIT)
%     pen     p x 1 logical, false for unpenalized covariates
%     alpha   default 0.05
[n, p] = size(Z);
beta = beta(:);
if nargin < 7 || isempty(pen), pen = true(p, 1); end
if nargin < 8 || isempty(alpha), alpha = 0.05; end
pen = logical(pen(:));
if isscalar(t), t = t * ones(p, 1); end
t = t(:);
S = find(beta ~= 0 | ~pen);
N = find(beta == 0 & pen);
m = numel(S);  q = numel(N);
out = struct('S', S, 'W', zeros(m, 1), 'bbar', zeros(m, 1), 'se', zeros(m, 1), ...
             'naive_lo', zeros(m, 1), 'naive_hi', zeros(m, 1), 'lo', zeros(m, 1), 'hi', zeros(m, 1), ...
             'vminus', zeros(m, 1), 'vplus', zeros(m, 1), 'pval', zeros(m, 1), ...
             'pval_naive', zeros(m, 1), 'in_event', true);
if m == 0, return; end
bbar = psh_newton(Z(:, S), F);
full = zeros(p, 1);
full(S) = bbar;
[~, aux] = fg_sandwich(Z, F, full);
[~, gb] = fg_loss_grad(beta, Z, F);
W = [beta(S) - gb(S) ./ t(S); gb(N)];
idx = [S; N];
A = aux.A(idx, idx);
B = aux.B(idx, idx);
AinvSS = inv(A(1:m, 1:m));
L = zeros(m + q);
L(1:m, 1:m) = AinvSS;
L(m+1:end, 1:m) = (2 / n) * A(m+1:end, 1:m) * AinvSS;
L(m+1:end, m+1:end) = -(2 / n) * eye(q);
Sig = L * B * L';
Sig = (Sig + Sig') / 2;
lk = lam * kap;
s = sign(beta(S));
ps = pen(S);
thr = lk ./ t(S);
WS = W(1:m);
slack = [s(ps) .* WS(ps) - thr(ps); lk - abs(W(m+1:end))];
out.in_event = all(slack >= -1e-9);
z = sqrt(2) * erfcinv(alpha);
out.W = W(1:m);
out.bbar = bbar(:);
out.se = sqrt(diag(Sig(1:m, 1:m)));
for j = 1:m
    v = Sig(j, j);  sd = sqrt(v);
    c = Sig(:, j) / v;
    x = W(j);
    Zr = W - c * x;
    cS = c(1:m);  zS = Zr(1:m);  cN = c(m+1:end);  zN = Zr(m+1:end);
    Ac = [-s(ps) .* cS(ps); cN; -cN];
    res = [-thr(ps) + s(ps) .* zS(ps); lk - zN; lk + zN];
    neg = Ac < -1e-14;  pos = Ac > 1e-14;
    if any(neg), vm = max(res(neg) ./ Ac(neg)); else, vm = -Inf; end
    if any(pos), vp = min(res(pos) ./ Ac(pos)); else, vp = Inf; end
    [lo, hi] = tn_interval(x, sd, vm, vp, alpha);
    F0 = tn_cdf(x, 0, sd, vm, vp);
    out.naive_lo(j) = x - z * sd;
    out.naive_hi(j) = x + z * sd;
    out.lo(j) = lo;
    out.hi(j) = hi;
    out.vminus(j) = vm;
    out.vplus(j) = vp;
    out.pval(j) = 2 * min(F0, 1 - F0);
    out.pval_naive(j) = erfc(abs(x) / sd / sqrt(2));
end
end

function l = log_ndtr_neg(x)
% log Phi(x) for x <= 0, accurate in the left tail.
if x < -5
    l = log(0.5 * erfcx(-x / sqrt(2))) - x * x / 2;
else
    l = log(0.5 * erfc(-x / sqrt(2)));
end
end

function l = log_prob(u, v)
% log P(u <= Z <= v), Z standard normal, stable in both tails.
if v <= u
    l = -Inf;
    return;
end
Phi = @(x) 0.5 * erfc(-x / sqrt(2));
if u >= 0
    lu = log_ndtr_neg(-u);
    if isfinite(v), lv = log_ndtr_neg(-v); else, lv = -Inf; end
    d = min(lv - lu, 0);
    if d < 0, l = lu + log1p(-exp(d)); else, l = -Inf; end
elseif v <= 0
    if isfinite(u), lu = log_ndtr_neg(u); else, lu = -Inf; end
    lv = log_ndtr_neg(v);
    d = min(lu - lv, 0);
    if d < 0, l = lv + log1p(-exp(d)); else, l = -Inf; end
else
    l = log(Phi(v) - Phi(u));
end
end

function F = tn_cdf(x, mu, sd, a, b)
% P(X <= x | a <= X <= b), X ~ N(mu, sd^2), in log space.
x = min(max(x, a), b);
lden = log_prob((a - mu) / sd, (b - mu) / sd);
if ~isfinite(lden)
    F = 0.5;
    return;
end
F = exp(log_prob((a - mu) / sd, (x - mu) / sd) - lden);
F = min(max(F, 0), 1);
end

function [lo, hi] = tn_interval(x, sd, a, b, alpha)
% {mu : alpha/2 <= F(x; mu) <= 1 - alpha/2}; F(x; mu) is decreasing in mu.
lo = root(1 - alpha / 2);
hi = root(alpha / 2);
    function r = root(level)
        f = @(mu) tn_cdf(x, mu, sd, a, b) - level;
        L = x - 10 * sd;  H = x + 10 * sd;
        k = 0;
        while f(L) < 0 && k < 60
            L = L - 10 * sd * 2 ^ k;  k = k + 1;
        end
        k = 0;
        while f(H) > 0 && k < 60
            H = H + 10 * sd * 2 ^ k;  k = k + 1;
        end
        if f(L) < 0
            r = -Inf;
        elseif f(H) > 0
            r = Inf;
        else
            r = fzero(f, [L H], optimset('TolX', 1e-12 * sd, 'Display', 'off'));
        end
    end
end
