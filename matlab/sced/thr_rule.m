function b = thr_rule(z, lam, kap, th, t)
%THR_RULE  One-coordinate thresholding rule of Proposition 1.
%
%   b = THR_RULE(z, lam, kap, th, t)    t defaults to 1; kap = 0 gives the LSELO iteration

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
            r = fzero(g, [um, az]);
        end
    end
    if isnan(r)
        hi = min(az, gam);
        r = fzero(g, [1e-14 * hi, hi]);
    end
    b(i) = sign(z(i)) * r;
end
end
