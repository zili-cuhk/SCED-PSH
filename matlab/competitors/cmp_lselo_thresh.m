function [b, C] = cmp_lselo_thresh(u, lam, mu, C)
%CMP_LSELO_THRESH  LSELO thresholding rule: the global minimizer of
%   (b - u)^2/2 + lam (1 - 1/(1 + mu b^2)), with the minimizer near the origin reported as 0.
%
%   [b, C] = CMP_LSELO_THRESH(u, lam, mu)
%   b = CMP_LSELO_THRESH(u, lam, mu, C)    C: constants from an earlier call
if nargin < 4 || isempty(C), C = lselo_const(lam, mu); end
b = zeros(size(u));
for k = 1:numel(u)
    a = abs(u(k));
    if a == 0, continue; end
    if ~C.two
        b(k) = sign(u(k)) * root_increasing(a, C);
        continue
    end
    if a < C.g2, continue; end
    ro = outer_root(a, C);
    if a > C.g1
        b(k) = sign(u(k)) * ro;
        continue
    end
    ri = inner_root(a, C);
    phio = 0.5 * (ro - a) ^ 2 + C.lam * (1 - 1 / (1 + C.mu * ro ^ 2));
    phii = 0.5 * (ri - a) ^ 2 + C.lam * (1 - 1 / (1 + C.mu * ri ^ 2));
    if phio < phii, b(k) = sign(u(k)) * ro; end
end
end

function C = lselo_const(lam, mu)
A = 2 * lam * mu;
C = struct('lam', lam, 'mu', mu, 'A', A, 'two', A > 4, ...
           'b1', NaN, 'b2', NaN, 'g1', NaN, 'g2', NaN);
if ~C.two, return; end
c = 1 / A;
h = @(s) (3 * s - 1) / (1 + s) ^ 3 - c;
s1 = bisect(h, 1 / 3, 1);
hi = 3;
while h(hi) > 0, hi = 2 * hi; end
s2 = bisect(h, 1, hi);
C.b1 = sqrt(s1 / mu);
C.b2 = sqrt(s2 / mu);
C.g1 = C.b1 * (1 + A / (1 + s1) ^ 2);
C.g2 = C.b2 * (1 + A / (1 + s2) ^ 2);
end

function x = bisect(f, lo, hi)
% root of f in [lo, hi], f(lo) and f(hi) of opposite signs
flo = f(lo);
for it = 1:200
    mid = 0.5 * (lo + hi);
    if mid <= lo || mid >= hi, break; end
    fm = f(mid);
    if fm == 0, lo = mid; hi = mid; break; end
    if (fm > 0) == (flo > 0)
        lo = mid;  flo = fm;
    else
        hi = mid;
    end
end
x = 0.5 * (lo + hi);
end

function r = outer_root(a, C)
% root of g(b) = a in [b2, a] (g increasing and convex there): Newton's method from b = a
r = a;
lo = C.b2;
for it = 1:200
    s = C.mu * r ^ 2;
    f = r * (1 + C.A / (1 + s) ^ 2) - a;
    if f <= 0, break; end
    d = 1 + C.A * (1 - 3 * s) / (1 + s) ^ 3;
    rn = r - f / d;
    if ~(d > 0) || ~(rn < r) || rn < lo
        rn = 0.5 * (r + lo);
    end
    if r - rn <= 4 * eps(r), r = rn; break; end
    r = rn;
end
end

function r = inner_root(a, C)
% root of g(b) = a in [0, b1] (g increasing and concave there): Newton's method from b = 0
r = 0;
hi = C.b1;
for it = 1:200
    s = C.mu * r ^ 2;
    f = r * (1 + C.A / (1 + s) ^ 2) - a;
    if f >= 0, break; end
    d = 1 + C.A * (1 - 3 * s) / (1 + s) ^ 3;
    rn = r - f / d;
    if ~(d > 0) || ~(rn > r) || rn > hi
        rn = 0.5 * (r + hi);
    end
    if rn - r <= 4 * eps(max(rn, realmin)), r = rn; break; end
    r = rn;
end
end

function r = root_increasing(a, C)
% unique root of g(b) = a in [0, a] when g is increasing
g = @(x) x * (1 + C.A / (1 + C.mu * x ^ 2) ^ 2) - a;
if g(a) == 0, r = a; return; end
r = bisect(g, 0, a);
end
