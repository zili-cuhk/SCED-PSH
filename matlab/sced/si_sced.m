function out = si_sced(Z, F, beta, lam, kap, t, pen, alpha)
%SI_SCED  Naive and selective confidence intervals and p-values for the coefficients of the
%   model selected by SCED, conditional on the selection event of its KKT screening (Section 2.6
%   of the paper; Lee et al., 2016, Ann. Statist. 44: 907-927; Taylor and Tibshirani, 2018,
%   Canad. J. Statist. 46: 41-61).
%
%   out = SI_SCED(Z, F, beta, lam, kap, t)
%   out = SI_SCED(Z, F, beta, lam, kap, t, pen, alpha)
%     beta   SCED's estimate (p x 1) at (lambda, kappa, theta), from SCED_FIT
%     t      step parameter of the last screening of each coordinate (info.t of SCED_FIT;
%            p x 1, or a scalar)
%     pen    p x 1 logical, false for unpenalized covariates (default: all penalized); these are
%            always in the model and carry no constraint
%     alpha  level (default 0.05: 95% intervals)
%
%   In the last sweep of SCED, a penalized coefficient is zero exactly when |t_j btilde_j| <=
%   lambda*kappa, btilde = b - grad l(b)/t (eq. 8).  With S the selected set (and the unpenalized
%   coordinates) and N the other coordinates, the event {S selected with signs s} is
%       s_j W_j >= lambda*kappa/t_j  (penalized j in S),   |W_k| <= lambda*kappa  (k in N),
%   for W = (b_S - grad_S l(b)/t_S, grad_N l(b)), l = -2 l_n/n.  To first order, W_S equals the
%   unpenalized refit bbar_S on S and grad_N l(b) its gradient, so W is asymptotically normal
%   with mean (beta*_S, nuisance) and covariance L*B*L', where
%       L = [A_SS^{-1}, 0; (2/n) A_NS A_SS^{-1}, -(2/n) I],
%   and A and B are the Fine-Gray information and the covariance of the IPCW score (sum scale,
%   FG_SANDWICH with the Kaplan-Meier correction) at (bbar_S, 0).  For each j in S, conditioning
%   on the part of W uncorrelated with W_j leaves W_j normal truncated to [V-, V+] (polyhedral
%   lemma); the selective interval inverts this truncated normal distribution, and the selective
%   p-value tests beta*_j = 0.  The tuning parameters (gamma, kappa) are treated as fixed.
%
%   out.S (selected and unpenalized coordinates), out.W (W_S, the point estimates), out.bbar
%   (refit), out.se (sqrt of diag(L B L')_S), out.naive_lo/naive_hi (W_j -/+ z se_j), out.lo/hi
%   (selective interval; -Inf/Inf when unbounded), out.vminus/vplus (truncation limits),
%   out.pval (selective, two-sided), out.pval_naive, out.in_event (the observed W satisfies the
%   constraints; it does, up to the stopping rule, when beta and t come from SCED_FIT).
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
    Ac = [-s(ps) .* cS(ps); cN; -cN];                  % constraints Ac * x <= res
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
