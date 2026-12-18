function y = sced_psi(u, kap, th)
%SCED_PSI  Core of the SCED penalty: (kappa u + th u^2)/(1 + kappa u + th u^2), th = 1/gamma^2.
y = (kap .* u + th .* u.^2) ./ (1 + kap .* u + th .* u.^2);
end
