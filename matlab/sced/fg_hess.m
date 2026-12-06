function [f, g, H, aux] = fg_hess(beta, Z, F)
%FG_HESS  Loss, gradient and Hessian of l(beta) = -2*l_n(beta)/n (normalized scale).
%   aux.Zb is the K x p matrix of weighted risk-set means Zbar(ux(k)); aux.S0, aux.e, aux.r
%   are reused by FG_SANDWICH.  Cost O(n p^2).

n = F.n;
p = size(Z, 2);
[f, v, S0, e, r] = fg_core(Z * beta, F);

ez = e .* Z;                                            % n x p
A1 = flipud(cumsum(flipud(full(F.M * ez)), 1));        % K x p
c1 = full(F.M * (F.icomp .* ez));
B1 = [zeros(1, p); cumsum(c1(1:end-1, :), 1)];
S1 = A1 + F.Gleft .* B1;                                % K x p
Zb = S1 ./ S0;                                          % K x p

g = -(2 / n) * (sum(Z(F.ev, :), 1)' - Z' * v);
H = (2 / n) * (Z' * (v .* Z) - Zb' * (F.cnt .* Zb));
H = (H + H') / 2;
aux = struct('Zb', Zb, 'S0', S0, 'e', e, 'r', r, 'v', v);
end
