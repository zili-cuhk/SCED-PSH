function out = sced_certify(Z, F, S, lam, gams, opt)
%SCED_CERTIFY  Explicit ranges of the shape parameters gamma and kappa (Proposition 5(a) of the
%   paper) for the model S, computed from the unpenalized refit on S.
%
%   out = SCED_CERTIFY(Z, F, S, lam, gams)
%   out = SCED_CERTIFY(Z, F, S, lam, gams, opt)
%     S     indices of the covariates of the model, all penalized (s = numel(S) >= 1)
%     lam   penalty level lambda = log(n0)
%     gams  values of gamma (1 x ng)
%     opt.tstar   lower bound t_* of the step parameters of the update (8) (default 1, the t0 of
%                 Algorithm 1, whose step parameters are at least t0)
%     opt.b       unpenalized refit on S (p x 1, zero outside S); default PSH_NEWTON on Z(:, S)
%     opt.ngrid   number of points of the grid of r in (0, D) (default 4000)
%
%   With the refit b, D = min_{j in S} |b_j|, T = max_{k not in S} |grad_k l(b)|, c the smallest
%   eigenvalue of the Hessian of l on S at b, h = max_{k not in S} of the curvature d2 l / d b_k^2
%   at b, K = max_i ||Z_{iS}||_2,
%       Psi1(u) = (2 g^2/u^3)(1 + g/(2u)),  Psi2(u) = (6 g^2/u^4)(1 + g/u + g^2/(3u^2)),
%       mu_r = exp(-2 K r) c - lam Psi2(D - r),  rho_r = exp(2 K r) lam s^(1/2) Psi1(D - r) / c,
%   condition (W1) of Proposition 5 is  2 lam s^(1/2) Psi1(D) < r mu_r,  and (W2) is
%       T + exp(2 K r) (c h)^(1/2) rho_r  <  lam kappa  <  tstar (D - rho_r).
%   For each gamma the function takes the smallest r with (W1) (the window of (W2) shrinks as r
%   grows): first the grid D*logspace(-9, log10(1 - 1e-9), ngrid), then 80 bisection steps between
%   the last grid point without (W1) and the first with it, keeping a point where (W1) holds.  For
%   every kappa with klo < kappa < khi the conclusions of Proposition 5(a) hold (kappa*gamma < 1
%   is enforced through khi <= 1/gamma): the SCED objective restricted to S has a unique
%   stationary point within r of the refit, with support S and the signs of the refit, at distance
%   at most rho_r from it, which is a strict local minimizer of (7) and a fixed point of the
%   update (8) for all step parameters >= tstar.  khi_curv is the upper end for the coordinate-wise
%   step parameters t_j >= h_j of SCED_FIT_CURV, for which t_* = exp(-2 K r) min_{j in S} h_j(b).
%
%   out.b (p x 1), out.D, out.T, out.c, out.h, out.K, out.s, out.hS (s x 1, curvatures of l in the
%   coordinates of S at b), out.tstar; for each gamma (1 x ng): out.r (NaN when (W1) fails for
%   every grid point), out.rho, out.klo, out.khi, out.khi_curv (NaN with out.r); out.gbar, the
%   largest gamma for which (W1) holds at a grid point (60 bisection steps on (0, D]).
if nargin < 6 || isempty(opt), opt = struct(); end
tstar = getopt(opt, 'tstar', 1);
ngrid = getopt(opt, 'ngrid', 4000);
p = size(Z, 2);
S = S(:);
s = numel(S);
N = setdiff((1:p)', S);
if isfield(opt, 'b') && ~isempty(opt.b)
    b = opt.b(:);
else
    b = zeros(p, 1);
    b(S) = psh_newton(Z(:, S), F);
end
[~, g] = fg_loss_grad(b, Z, F);
[~, v, S0, e] = fg_core(Z * b, F);
hd = fg_diag_curv(Z, F, v, S0, e);
[~, ~, HS] = fg_hess(b(S), Z(:, S), F);
HS = (HS + HS') / 2;
D = min(abs(b(S)));
if isempty(N), T = 0; h = 0; else, T = max(abs(g(N))); h = max(hd(N)); end
c = min(eig(HS));
K = max(sqrt(sum(Z(:, S) .^ 2, 2)));
hS = diag(HS);
ng = numel(gams);
out = struct('b', b, 'D', D, 'T', T, 'c', c, 'h', h, 'K', K, 's', s, 'hS', hS, 'tstar', tstar, ...
             'r', nan(1, ng), 'rho', nan(1, ng), 'klo', nan(1, ng), 'khi', nan(1, ng), ...
             'khi_curv', nan(1, ng), 'gbar', NaN);
if ~(D > 0) || ~(c > 0), return; end
rr = D * logspace(-9, log10(1 - 1e-9), ngrid);
for ig = 1:ng
    gm = gams(ig);
    r = smallest_r(gm, rr, D, c, K, s, lam);
    if isnan(r), continue; end
    rho = exp(2 * K * r) * lam * sqrt(s) * psi1(D - r, gm) / c;
    out.r(ig) = r;
    out.rho(ig) = rho;
    out.klo(ig) = (T + exp(2 * K * r) * sqrt(c * h) * rho) / lam;
    out.khi(ig) = min(tstar * (D - rho) / lam, 1 / gm);
    out.khi_curv(ig) = min(exp(-2 * K * r) * min(hS) * (D - rho) / lam, 1 / gm);
end
% the largest gamma for which (W1) holds at a grid point
lo = 0;
hi = D;
while feasible(hi, rr, D, c, K, s, lam) && hi < 1e6 * D
    lo = hi;
    hi = 2 * hi;
end
for it = 1:60
    mid = (lo + hi) / 2;
    if feasible(mid, rr, D, c, K, s, lam), lo = mid; else, hi = mid; end
end
out.gbar = lo;
end


function f = fr1(r, gm, D, c, K, s, lam)
% r*mu_r - 2*lam*s^(1/2)*Psi1(D): (W1) holds where f > 0
f = r .* (exp(-2 * K * r) * c - lam * psi2(D - r, gm)) - 2 * lam * sqrt(s) * psi1(D, gm);
end


function r = smallest_r(gm, rr, D, c, K, s, lam)
f = fr1(rr, gm, D, c, K, s, lam);
i = find(f > 0, 1, 'first');
if isempty(i), r = NaN; return; end
if i == 1, r = rr(1); return; end
lo = rr(i - 1);
hi = rr(i);
for it = 1:80
    mid = (lo + hi) / 2;
    if fr1(mid, gm, D, c, K, s, lam) > 0, hi = mid; else, lo = mid; end
end
r = hi;
end


function tf = feasible(gm, rr, D, c, K, s, lam)
tf = any(fr1(rr, gm, D, c, K, s, lam) > 0);
end


function y = psi1(u, gm)
% upper bound of psi'(u) for kappa*gamma <= 1 (Lemma A1(e) of the Supplementary Material)
y = (2 * gm ^ 2 ./ u .^ 3) .* (1 + gm ./ (2 * u));
end


function y = psi2(u, gm)
% upper bound of |psi''(u)| for kappa*gamma <= 1 (Lemma A1(e) of the Supplementary Material)
y = (6 * gm ^ 2 ./ u .^ 4) .* (1 + gm ./ u + gm ^ 2 ./ (3 * u .^ 2));
end


function v = getopt(o, name, default)
if isfield(o, name) && ~isempty(o.(name)), v = o.(name); else, v = default; end
end
