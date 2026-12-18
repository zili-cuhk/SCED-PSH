function y = sced_d2psi(u, kap, th)
%SCED_D2PSI  Second derivative of SCED_PSI with respect to u = |beta|.
h = kap .* u + th .* u .^ 2;
h1 = kap + 2 .* th .* u;
y = (2 .* th .* (1 + h) - 2 .* h1 .^ 2) ./ (1 + h) .^ 3;
end
