function [f, g, H, aux] = fg_hess(beta, Z, F)
%FG_HESS  Loss, gradient and Hessian of l = -2 l_n/n.
%
%   [f, g, H, aux] = FG_HESS(beta, Z, F)
%     aux.Zb (weighted risk-set means), aux.S0, aux.e, aux.r   reused by FG_SANDWICH

n = F.n;
p = size(Z, 2);
[f, v, S0, e, r] = fg_core(Z * beta, F);

ez = e .* Z;
A1 = flipud(cumsum(flipud(full(F.M * ez)), 1));
S1 = A1;
for l = 1:F.L
    c1 = full(F.M * (F.icompS(:, l) .* ez));
    B1 = [zeros(1, p); cumsum(c1(1:end-1, :), 1)];
    S1 = S1 + F.Gleft(:, l) .* B1;
end
Zb = S1 ./ S0;

g = -(2 / n) * (sum(Z(F.ev, :), 1)' - Z' * v);
H = (2 / n) * (Z' * (v .* Z) - Zb' * (F.cnt .* Zb));
H = (H + H') / 2;
aux = struct('Zb', Zb, 'S0', S0, 'e', e, 'r', r, 'v', v);
end
