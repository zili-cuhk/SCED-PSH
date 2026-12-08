function [V, aux] = fg_sandwich(ZS, F, bS, lam, kap, th, penS, psi_term, curv)
%FG_SANDWICH  Fine and Gray (1999) robust covariance of the coefficients in ZS.
%
%   V = FG_SANDWICH(ZS, F, bS)                       % unpenalized (e.g. refitted / oracle) fit
%   V = FG_SANDWICH(ZS, F, bS, lam, kap, th, penS)   % SCED fit on its selected set (S1.5)
%   V = FG_SANDWICH(..., penS, psi_term, curv)       % curv = 'lqa' (default) or 'ee'
%
%     V = A^{-1} * sum_i (eta_i + psi_i)(eta_i + psi_i)' * A^{-1}        (sum scale)
%     A = I_n(b) + (n/2) * lam * diag(c_j)   with the curvature of the penalty on the sum scale
%         (Q*n/2 = -l_n + (n/2)*lam*sum psi):
%           curv = 'lqa'  c_j = psi'(|b_j|)/|b_j|  (local quadratic approximation, Algorithm 1;
%                         the standard errors of the paper)
%           curv = 'ee'   c_j = psi''(|b_j|)       (Jacobian of the penalized estimating
%                         equation; Supplementary Section S3.10)
%     eta_i : IPCW martingale contribution  int (Z_i - Zbar(u)) w_i(u) dM_i(u)
%     psi_i : correction for the Kaplan-Meier estimate of G (psi_term = true, default)
%   Validated by Monte Carlo under a true PSH model: coverage 0.94-0.96 (see README).

[n, s] = size(ZS);
if nargin < 4 || isempty(lam), lam = 0; end
if nargin < 5 || isempty(kap), kap = 0; end
if nargin < 6 || isempty(th), th = 0; end
if nargin < 7 || isempty(penS), penS = true(s, 1); end
if nargin < 8 || isempty(psi_term), psi_term = true; end
if nargin < 9 || isempty(curv), curv = 'lqa'; end
bS = bS(:);
penS = logical(penS(:));

[~, ~, H, ax] = fg_hess(bS, ZS, F);
Zb = ax.Zb; e = ax.e; r = ax.r;                  % common scale cancels in e.*r products
A = (n / 2) * H;
if lam > 0
    w = zeros(s, 1);
    ab = abs(bS(penS));
    switch lower(curv)
        case 'lqa'
            w(penS) = (n / 2) * lam * sced_dpsi(ab, kap, th) ./ max(ab, 1e-8);
        case 'ee'
            w(penS) = (n / 2) * lam * sced_d2psi(ab, kap, th);
        otherwise
            error('fg_sandwich:curv', 'curv must be ''lqa'' or ''ee''.');
    end
    A = A + diag(w);
end

gi = F.g;
a = cumsum(r);                                   % sum_{event groups k <= g}  dLambda
Abar = cumsum(r .* Zb, 1);                       % sum_{k <= g} Zbar_k dLambda
rG = r .* F.Gleft;
bincl = flipud(cumsum(flipud(rG)));
b = [bincl(2:end); 0];                           % sum_{k > g} G_k dLambda
Bincl = flipud(cumsum(flipud(rG .* Zb), 1));
Bbar = [Bincl(2:end, :); zeros(1, s)];           % sum_{k > g} G_k Zbar_k dLambda

eta_i = double(F.ev) .* (ZS - Zb(gi, :)) ...
      - e .* (a(gi) .* ZS - Abar(gi, :) + F.icomp .* (b(gi) .* ZS - Bbar(gi, :)));
U = eta_i;

if psi_term
    ce0 = full(F.M * (F.icomp .* e));
    ce1 = full(F.M * ((F.icomp .* e) .* ZS));
    C0 = [0; cumsum(ce0(1:end-1))];               % competing events strictly before ux(k)
    C1 = [zeros(1, s); cumsum(ce1(1:end-1, :), 1)];
    Qk = b .* C1 - Bbar .* C0;                    % q(u) of Fine and Gray (sum scale)
    R = F.atrisk;
    jump = Qk ./ R;
    cumQ = cumsum((F.dC ./ R.^2) .* Qk, 1);
    psi_i = double(F.cens) .* jump(gi, :) - cumQ(gi, :);
    U = eta_i + psi_i;
end

Bm = U' * U;
V = (A \ Bm) / A';
V = (V + V') / 2;
aux = struct('A', A, 'B', Bm, 'U', U, 'eta', eta_i);
end
