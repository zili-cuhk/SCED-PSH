function [A, U] = fg_scores(Z, F, b)
%FG_SCORES  Information matrix and IPCW score contributions of the Fine-Gray model at b, on the
%   sum scale, without the inversion of FG_SANDWICH (A is singular when p exceeds the number of
%   cause-1 events).
%
%   [A, U] = FG_SCORES(Z, F, b)
%     A : p x p, (n/2) times the Hessian of l = -2 l_n/n at b (the information of -l_n)
%     U : n x p, U_i = eta_i + psi_i, the IPCW martingale contribution of subject i and the
%         correction for the Kaplan-Meier estimate of the censoring distribution (Fine and Gray,
%         1999), so that U'*U is the middle matrix of the sandwich covariance
%   The arithmetic is that of FG_SANDWICH(Z, F, b) (unpenalized, psi_term = true), whose aux.A and
%   aux.U it reproduces; used by SCED_KKT_THRESHOLD for all covariates at a refit on a pilot model.

[n, s] = size(Z);
b = b(:);
[~, ~, H, ax] = fg_hess(b, Z, F);
Zb = ax.Zb; e = ax.e; r = ax.r;                  % common scale cancels in e.*r products
A = (n / 2) * H;

gi = F.g;
a = cumsum(r);                                   % sum_{event groups k <= g}  dLambda
Abar = cumsum(r .* Zb, 1);                       % sum_{k <= g} Zbar_k dLambda
rG = r .* F.Gleft;
bincl = flipud(cumsum(flipud(rG)));
bb = [bincl(2:end); 0];                          % sum_{k > g} G_k dLambda
Bincl = flipud(cumsum(flipud(rG .* Zb), 1));
Bbar = [Bincl(2:end, :); zeros(1, s)];           % sum_{k > g} G_k Zbar_k dLambda

eta_i = double(F.ev) .* (Z - Zb(gi, :)) ...
      - e .* (a(gi) .* Z - Abar(gi, :) + F.icomp .* (bb(gi) .* Z - Bbar(gi, :)));

ce0 = full(F.M * (F.icomp .* e));
ce1 = full(F.M * ((F.icomp .* e) .* Z));
C0 = [0; cumsum(ce0(1:end-1))];                   % competing events strictly before ux(k)
C1 = [zeros(1, s); cumsum(ce1(1:end-1, :), 1)];
Qk = bb .* C1 - Bbar .* C0;                       % q(u) of Fine and Gray (sum scale)
R = F.atrisk;
jump = Qk ./ R;
cumQ = cumsum((F.dC ./ R.^2) .* Qk, 1);
psi_i = double(F.cens) .* jump(gi, :) - cumQ(gi, :);
U = eta_i + psi_i;
end
