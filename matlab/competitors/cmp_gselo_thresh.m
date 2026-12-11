function [b, C] = cmp_gselo_thresh(u, lam, theta, C)
%CMP_GSELO_THRESH  GSELO thresholding rule (penalty of Liu and Wang, 2024): elementwise in u, the
%   global minimizer of
%       (1/2) (b - u)^2 + lam * (1 - exp(-theta b^2)),
%   with the minimizer in the basin of the origin reported as 0.  The penalty is smooth at 0, so
%   that minimizer is a small nonzero value of order u / (lam theta); reporting it as 0 makes the
%   rule a thresholding rule like those of SELO, SCAD and MCP, and lets GSELO be fitted by the same
%   coordinate descent (CMP_NCV).
%
%   [b, C] = CMP_GSELO_THRESH(u, lam, theta)       lam > 0 and theta > 0 scalars
%   b = CMP_GSELO_THRESH(u, lam, theta, C)         C: the constants of (lam, theta) from an earlier
%                                                  call, which are not recomputed
%
%   The stationary points solve u = g(b) = b (1 + A exp(-theta b^2)), A = 2 lam theta.  When
%   A > e^1.5 / 2, g has a local maximum at b1 and a local minimum at b2, with theta b^2 = s1 in
%   (0.5, 1.5) and s2 > 1.5 the roots of (2 s - 1) exp(-s) = 1 / A; they separate the basin of the
%   origin (local minimizer in [0, b1], present when |u| <= g(b1)) from the outer basin (local
%   minimizer in [b2, |u|], present when |u| >= g(b2)), and the one with the smaller objective is
%   the global minimizer (ties: the origin).  Otherwise g is increasing and the unique stationary
%   point is returned.  Roots: bisection for s1 and s2, Newton's method for the minimizers (g is
%   convex on [b2, inf) and concave on [0, b1], so the iterations from |u| and from 0 are
%   monotone), safeguarded by bisection.
if nargin < 4 || isempty(C), C = gselo_const(lam, theta); end
b = zeros(size(u));
for k = 1:numel(u)
    a = abs(u(k));
    if a == 0, continue; end
    if ~C.two
        b(k) = sign(u(k)) * root_increasing(a, C);
        continue
    end
    if a < C.g2, continue; end                    % only the basin of the origin
    ro = outer_root(a, C);
    if a > C.g1
        b(k) = sign(u(k)) * ro;                   % only the outer basin
        continue
    end
    ri = inner_root(a, C);
    phio = 0.5 * (ro - a) ^ 2 + C.lam * (1 - exp(-C.theta * ro ^ 2));
    phii = 0.5 * (ri - a) ^ 2 + C.lam * (1 - exp(-C.theta * ri ^ 2));
    if phio < phii, b(k) = sign(u(k)) * ro; end
end
end


function C = gselo_const(lam, theta)
A = 2 * lam * theta;
C = struct('lam', lam, 'theta', theta, 'A', A, 'two', A > exp(1.5) / 2, ...
           'b1', NaN, 'b2', NaN, 'g1', NaN, 'g2', NaN);
if ~C.two, return; end
c = 1 / A;
h = @(s) (2 * s - 1) * exp(-s) - c;
s1 = bisect(h, 0.5, 1.5);                         % h increasing on [0.5, 1.5]: h(0.5) < 0 < h(1.5)
hi = 3;
while h(hi) > 0, hi = 2 * hi; end
s2 = bisect(h, 1.5, hi);                          % h decreasing beyond 1.5
C.b1 = sqrt(s1 / theta);
C.b2 = sqrt(s2 / theta);
C.g1 = C.b1 * (1 + A * exp(-s1));
C.g2 = C.b2 * (1 + A * exp(-s2));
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
    e = exp(-C.theta * r ^ 2);
    f = r * (1 + C.A * e) - a;
    if f <= 0, break; end
    d = 1 + C.A * e * (1 - 2 * C.theta * r ^ 2);
    rn = r - f / d;
    if ~(d > 0) || ~(rn < r) || rn < lo
        rn = 0.5 * (r + lo);                       % safeguard: bisection step towards b2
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
    e = exp(-C.theta * r ^ 2);
    f = r * (1 + C.A * e) - a;
    if f >= 0, break; end
    d = 1 + C.A * e * (1 - 2 * C.theta * r ^ 2);
    rn = r - f / d;
    if ~(d > 0) || ~(rn > r) || rn > hi
        rn = 0.5 * (r + hi);                       % safeguard: bisection step towards b1
    end
    if rn - r <= 4 * eps(max(rn, realmin)), r = rn; break; end
    r = rn;
end
end


function r = root_increasing(a, C)
% unique root of g(b) = a in [0, a] when g is increasing
g = @(x) x * (1 + C.A * exp(-C.theta * x ^ 2)) - a;
if g(a) == 0, r = a; return; end
r = bisect(g, 0, a);
end
