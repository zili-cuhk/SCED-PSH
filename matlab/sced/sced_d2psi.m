function y = sced_d2psi(u, kap, th)
%SCED_D2PSI  Second derivative of SCED_PSI with respect to u = |beta| (core part of eq. 6):
%       psi''(u) = {h''(u) (1 + h(u)) - 2 h'(u)^2} / (1 + h(u))^3,
%   with h(u) = kap*u + th*u^2, h'(u) = kap + 2*th*u and h''(u) = 2*th (th = 1/gamma^2).
%   Used by FG_SANDWICH for the Jacobian of the penalized estimating equation.
h = kap .* u + th .* u .^ 2;
h1 = kap + 2 .* th .* u;
y = (2 .* th .* (1 + h) - 2 .* h1 .^ 2) ./ (1 + h) .^ 3;
end
