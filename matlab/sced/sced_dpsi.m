function y = sced_dpsi(u, kap, th)
%SCED_DPSI  Derivative of SCED_PSI with respect to u = |beta| (eq. 6, core part).
y = (kap + 2 .* th .* u) ./ (1 + kap .* u + th .* u.^2).^2;
end
