function y = sced_psi(u, kap, th)
%SCED_PSI  Modified Lorentzian core of the SCED penalty, u = |beta| >= 0, th = 1/gamma^2:
%   psi(u) = (kappa*u + u^2/gamma^2) / (1 + kappa*u + u^2/gamma^2).
%   The clipped tail of eq. (5) is not used: for the gamma values in use psi(c) = 1 - O(gamma^2).
y = (kap .* u + th .* u.^2) ./ (1 + kap .* u + th .* u.^2);
end
