function F = fixedR_tncdf(x, mu, sd, a, b)
%FIXEDR_TNCDF  P(X <= x | a <= X <= b) for X ~ N(mu, sd^2), in log space: the distribution
%   function TN_CDF of SI_SCED (a local function there), with its helpers, unchanged.  FIXEDR_SI
%   inverts it, and FIXEDR_REP evaluates it at the endpoints of the intervals of SI_SCED to check
%   the inversion (F = 1 - alpha/2 at the lower and alpha/2 at the upper endpoint).
x = min(max(x, a), b);
lden = log_prob((a - mu) / sd, (b - mu) / sd);
if ~isfinite(lden)
    F = 0.5;
    return;
end
F = exp(log_prob((a - mu) / sd, (x - mu) / sd) - lden);
F = min(max(F, 0), 1);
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
