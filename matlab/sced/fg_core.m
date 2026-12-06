function [f, v, S0, e, r] = fg_core(eta, F)
%FG_CORE  Normalized Fine-Gray loss at the linear predictor eta, in O(n).
%
%   [f, v] = FG_CORE(eta, F)
%     f : l(beta) = -2 * l_n(beta) / n, the normalized log pseudo-partial likelihood of
%         equation (2)-(3) of the manuscript, with the IPCW risk sets described in FG_PREPARE.
%     v : n x 1 vector such that  sum over cause-1 events i of Zbar(X_i) = Z' * v,
%         hence the gradient of l is  -(2/n) * (sum(Z(F.ev,:),1)' - Z' * v).
%   S0, e, r are returned on the common scale exp(-max(eta)) for reuse by FG_HESS.

n = F.n;
m = max(eta);
e = exp(eta - m);

eg = F.M * e;                               % sum of exp(eta) within each time group
A0 = flipud(cumsum(flipud(eg)));            % sum over X_j >= ux(k)
cg = F.M * (F.icomp .* e);
B0 = [0; cumsum(cg(1:end-1))];              % sum over competing events with X_j < ux(k)
S0 = A0 + F.Gleft .* B0;                    % weighted risk-set sum at ux(k)

f = -(2 / n) * (sum(eta(F.ev)) - sum(log(S0(F.gev))) - F.n1 * m);

if nargout > 1
    r = zeros(F.K, 1);
    pos = F.cnt > 0;
    r(pos) = F.cnt(pos) ./ S0(pos);         % Breslow increments (up to the common scale)
    a = cumsum(r);                          % sum over event times <= X_j
    bincl = flipud(cumsum(flipud(r .* F.Gleft)));
    b = [bincl(2:end); 0];                  % sum over event times > X_j, times G(t-)
    v = e .* a(F.g) + F.icomp .* e .* b(F.g);
end
end
