function b = cmp_selo_thresh(u, lam, tau)
%CMP_SELO_THRESH  SELO thresholding rule (Dicker, Huang and Lin, 2013): the global minimizer of
%       (1/2) (b - u)^2 + P(|b|),   P(t) = lam / log(2) * log((2 t + tau) / (t + tau)),
%   elementwise in u (lam scalar or of the size of u).  The stationary points solve a cubic; b = 0
%   is returned without root finding when |u| is below a bound that guarantees it
%   (log(1 + x) >= x / (1 + x) gives P(t) >= lam/log(2) * t / (2 t + tau)).
b = zeros(size(u));
if isscalar(lam), lam = lam * ones(size(u)); end
lp = lam / log(2);
au = abs(u);
gmin = lp / tau;
small = 0.5 < 2 * lp / tau ^ 2;
gmin(small) = sqrt(lp(small)) - tau / 4;
todo = find(au > gmin);
for k = todo(:)'
    uk = au(k);
    lk = lp(k);
    r = roots([2, 3 * tau - 2 * uk, tau ^ 2 - 3 * tau * uk, lk * tau - tau ^ 2 * uk]);
    r = real(r(abs(imag(r)) <= 1e-10 * max(1, abs(real(r))) & real(r) > 0));
    cand = [0; r(:)];
    phi = 0.5 * (cand - uk) .^ 2 + lk * log((2 * cand + tau) ./ (cand + tau));
    [~, i] = min(phi);
    b(k) = sign(u(k)) * cand(i);
end
end
