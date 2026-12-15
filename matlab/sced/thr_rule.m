function b = thr_rule(z, lam, kap, th, t)
%THR_RULE  One-coordinate thresholding rule of Proposition 1 of the paper.
%
%   b = THR_RULE(z, lam, kap, th, t) is the limit of the iteration (8) of the paper for the loss
%   t*(beta - z)^2/2, started at beta = z (th = 1/gamma^2, t defaults to 1):
%     - with kap > 0 (SCED), b = 0 when |t*z| <= lam*kap (the screening step);
%     - otherwise b is the largest root in (0, |z|] of g(u) = u + (lam/t)*psi'(u) = |z|, with the
%       sign of z.  By Proposition 1 the iterates decrease to this root.
%   kap = 0 gives the LSELO iteration, which has no screening step: its limit is never zero.
%   g is increasing below gamma/sqrt(3), decreasing and then increasing above it; the largest root
%   lies above the local minimum of g on [gamma, |z|] when g is at most |z| there (the large
%   branch) and below gamma otherwise (the small branch).  z may be a vector.

if nargin < 5, t = 1; end
b = zeros(size(z));
gam = 1 / sqrt(th);
opt = optimset('TolX', 1e-14);
for i = 1:numel(z)
    az = abs(z(i));
    if az == 0 || (kap > 0 && t * az <= lam * kap)
        continue
    end
    g = @(u) u + (lam / t) * sced_dpsi(u, kap, th) - az;
    r = NaN;
    if az > gam
        [um, gm] = fminbnd(g, gam, az, opt);
        if gm <= 0
            r = fzero(g, [um, az]);                    % large branch
        end
    end
    if isnan(r)
        hi = min(az, gam);                             % small branch: g(0+) < 0 < g(hi)
        r = fzero(g, [1e-14 * hi, hi]);
    end
    b(i) = sign(z(i)) * r;
end
end
