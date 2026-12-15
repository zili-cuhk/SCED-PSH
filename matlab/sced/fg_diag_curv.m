function h = fg_diag_curv(Z, F, v, S0, e, Z2)
%FG_DIAG_CURV  Diagonal of the Hessian of l = -2 l_n/n, in O(n p), from the outputs of FG_CORE.
%
%   h = FG_DIAG_CURV(Z, F, v, S0, e)
%   h = FG_DIAG_CURV(Z, F, v, S0, e, Z2)      Z2 = Z.^2 (passed when it is reused)
%     [f, v, S0, e] = FG_CORE(Z*beta, F) at the current estimate; h(j) is the curvature of l in
%     coordinate j, (2/n) * (sum_i v_i Z_ij^2 - sum_k cnt_k Zbar_kj^2), the diagonal of the
%     Hessian of FG_HESS.  Used for the coordinate-wise step parameters of SCED_FIT_CURV.

if nargin < 6 || isempty(Z2), Z2 = Z .^ 2; end
p = size(Z, 2);
ez = e .* Z;
A1 = flipud(cumsum(flipud(full(F.M * ez)), 1));        % K x p
c1 = full(F.M * (F.icomp .* ez));
B1 = [zeros(1, p); cumsum(c1(1:end-1, :), 1)];
Zb = (A1 + F.Gleft .* B1) ./ S0;                        % K x p risk-set means
h = (2 / F.n) * (Z2' * v - (sum(F.cnt .* Zb .^ 2, 1))');
end
