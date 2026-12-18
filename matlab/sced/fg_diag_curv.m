function h = fg_diag_curv(Z, F, v, S0, e, Z2)
%FG_DIAG_CURV  Diagonal of the Hessian of l = -2 l_n/n, in O(n p).
%
%   h = FG_DIAG_CURV(Z, F, v, S0, e)
%   h = FG_DIAG_CURV(Z, F, v, S0, e, Z2)    Z2 = Z.^2
%     v, S0, e   outputs of FG_CORE at the current estimate

if nargin < 6 || isempty(Z2), Z2 = Z .^ 2; end
p = size(Z, 2);
ez = e .* Z;
A1 = flipud(cumsum(flipud(full(F.M * ez)), 1));
S1 = A1;
for l = 1:F.L
    c1 = full(F.M * (F.icompS(:, l) .* ez));
    B1 = [zeros(1, p); cumsum(c1(1:end-1, :), 1)];
    S1 = S1 + F.Gleft(:, l) .* B1;
end
Zb = S1 ./ S0;
h = (2 / F.n) * (Z2' * v - (sum(F.cnt .* Zb .^ 2, 1))');
end
