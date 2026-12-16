function out = fixedR_si(W, Sig, m, s, ps, thr, lk, alpha, jj, tol_event)
%FIXEDR_SI  Selective interval and p-value for coordinates jj of a polyhedral selection event
%   with the statistic, its covariance and the constraints given explicitly.
%
%   out = FIXEDR_SI(W, Sig, m, s, ps, thr, lk, alpha, jj, tol_event)
%     W      (m+q) x 1 statistic, W = (W_S, W_N) with S of size m
%     Sig    its covariance (FIXEDR_COV)
%     s, ps  signs and penalized flags of the coordinates of S (m x 1)
%     thr    m x 1 thresholds of the selected coordinates: the event is
%                s_j W_j >= thr_j (penalized j in S),   |W_k| <= lk (k in N)
%     alpha  level (0.05: 95% intervals); jj positions in 1..m; tol_event slack tolerance
%            (1e-9 in SI_SCED)
%   The computation for each j is that of SI_SCED (polyhedral lemma, truncated normal of W_j on
%   [V-, V+], inversion of its distribution function in mu by FZERO, selective p-value for
%   mu = 0), with the same numerical constants: constraint coefficients |(A c)_r| <= 1e-14 are
%   ignored, the root search widens the bracket up to 60 times and FZERO uses TolX = 1e-12 sd.
%
%   out.in_event (all slacks >= -tol_event), out.slack_min, and for each j in jj (vectors):
%   out.x (W_j), out.sd, out.vminus, out.vplus, out.lo, out.hi (-Inf/Inf when the root search
%   fails), out.pval, out.pval_naive, out.naive_lo, out.naive_hi, out.Flo, out.Fhi (the
%   distribution function at the endpoints, 1 - alpha/2 and alpha/2 for a successful inversion).
W = W(:);  s = s(:);  ps = logical(ps(:));  thr = thr(:);
q = numel(W) - m;
WS = W(1:m);
slack = [s(ps) .* WS(ps) - thr(ps); lk - abs(W(m+1:end))];
nj = numel(jj);
out = struct('in_event', all(slack >= -tol_event), 'slack_min', min([slack; Inf]), ...
             'x', nan(nj, 1), 'sd', nan(nj, 1), 'vminus', nan(nj, 1), 'vplus', nan(nj, 1), ...
             'lo', nan(nj, 1), 'hi', nan(nj, 1), 'pval', nan(nj, 1), 'pval_naive', nan(nj, 1), ...
             'naive_lo', nan(nj, 1), 'naive_hi', nan(nj, 1), 'Flo', nan(nj, 1), 'Fhi', nan(nj, 1));
z = sqrt(2) * erfcinv(alpha);
for i = 1:nj
    j = jj(i);
    v = Sig(j, j);  sd = sqrt(v);
    c = Sig(:, j) / v;
    x = W(j);
    Zr = W - c * x;
    cS = c(1:m);  zS = Zr(1:m);  cN = c(m+1:m+q);  zN = Zr(m+1:m+q);
    Ac = [-s(ps) .* cS(ps); cN; -cN];                  % constraints Ac * x <= res
    res = [-thr(ps) + s(ps) .* zS(ps); lk - zN; lk + zN];
    neg = Ac < -1e-14;  pos = Ac > 1e-14;
    if any(neg), vm = max(res(neg) ./ Ac(neg)); else, vm = -Inf; end
    if any(pos), vp = min(res(pos) ./ Ac(pos)); else, vp = Inf; end
    [lo, hi] = tn_interval(x, sd, vm, vp, alpha);
    F0 = fixedR_tncdf(x, 0, sd, vm, vp);
    out.x(i) = x;
    out.sd(i) = sd;
    out.vminus(i) = vm;
    out.vplus(i) = vp;
    out.lo(i) = lo;
    out.hi(i) = hi;
    out.pval(i) = 2 * min(F0, 1 - F0);
    out.pval_naive(i) = erfc(abs(x) / sd / sqrt(2));
    out.naive_lo(i) = x - z * sd;
    out.naive_hi(i) = x + z * sd;
    if isfinite(lo), out.Flo(i) = fixedR_tncdf(x, lo, sd, vm, vp); end
    if isfinite(hi), out.Fhi(i) = fixedR_tncdf(x, hi, sd, vm, vp); end
end
end


% TN_INTERVAL of SI_SCED (a local function there), unchanged except that the distribution function
% TN_CDF is FIXEDR_TNCDF, the same code in its own file.

function [lo, hi] = tn_interval(x, sd, a, b, alpha)
% {mu : alpha/2 <= F(x; mu) <= 1 - alpha/2}; F(x; mu) is decreasing in mu.
lo = root(1 - alpha / 2);
hi = root(alpha / 2);
    function r = root(level)
        f = @(mu) fixedR_tncdf(x, mu, sd, a, b) - level;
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
