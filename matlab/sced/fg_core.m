function [f, v, S0, e, r] = fg_core(eta, F)
%FG_CORE  Normalized Fine-Gray loss l = -2 l_n/n at the linear predictor eta, in O(n).
%
%   [f, v, S0, e, r] = FG_CORE(eta, F)
%     f   the loss
%     v   n x 1, the gradient of l is -(2/n) (sum(Z(F.ev, :), 1)' - Z' v)
%     S0, e, r   risk-set sums on the scale exp(-max(eta)), reused by FG_HESS

n = F.n;
m = max(eta);
e = exp(eta - m);

eg = F.M * e;
A0 = flipud(cumsum(flipud(eg)));
cg = F.M * (F.icompS .* e);
B0 = [zeros(1, F.L); cumsum(cg(1:end-1, :), 1)];
S0 = A0 + sum(F.Gleft .* B0, 2);

f = -(2 / n) * (sum(eta(F.ev)) - sum(log(S0(F.gev))) - F.n1 * m);

if nargout > 1
    r = zeros(F.K, 1);
    pos = F.cnt > 0;
    r(pos) = F.cnt(pos) ./ S0(pos);
    a = cumsum(r);
    bincl = flipud(cumsum(flipud(r .* F.Gleft), 1));
    b = [bincl(2:end, :); zeros(1, F.L)];
    v = e .* a(F.g) + F.icomp .* e .* b(F.gs);
end
end
