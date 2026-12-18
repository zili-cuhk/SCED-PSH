function [V, aux] = fg_sandwich(ZS, F, bS, lam, kap, th, penS, psi_term, curv)
%FG_SANDWICH  Fine-Gray robust covariance of the coefficients in ZS.
%
%   V = FG_SANDWICH(ZS, F, bS)                       unpenalized fit
%   V = FG_SANDWICH(ZS, F, bS, lam, kap, th, penS)   SCED fit on its selected set
%   V = FG_SANDWICH(..., penS, psi_term, curv)
%     psi_term   correction for the Kaplan-Meier estimate of the censoring distribution
%                (default true)
%     curv       curvature of the penalty: 'lqa' (default) or 'ee'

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
Zb = ax.Zb; e = ax.e; r = ax.r;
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
a = cumsum(r);
Abar = cumsum(r .* Zb, 1);
rG = r .* F.Gleft;
bincl = flipud(cumsum(flipud(rG), 1));
b = [bincl(2:end, :); zeros(1, F.L)];
Bbar = cell(F.L, 1);
T = zeros(n, s);
for l = 1:F.L
    Bincl = flipud(cumsum(flipud(rG(:, l) .* Zb), 1));
    Bbar{l} = [Bincl(2:end, :); zeros(1, s)];
    il = F.strata == l;
    T(il, :) = F.icomp(il) .* (b(gi(il), l) .* ZS(il, :) - Bbar{l}(gi(il), :));
end

eta_i = double(F.ev) .* (ZS - Zb(gi, :)) ...
      - e .* (a(gi) .* ZS - Abar(gi, :) + T);
U = eta_i;

if psi_term
    psi_i = zeros(n, s);
    for l = 1:F.L
        ce = F.icompS(:, l) .* e;
        ce0 = full(F.M * ce);
        ce1 = full(F.M * (ce .* ZS));
        C0 = [0; cumsum(ce0(1:end-1))];
        C1 = [zeros(1, s); cumsum(ce1(1:end-1, :), 1)];
        Qk = b(:, l) .* C1 - Bbar{l} .* C0;
        R = F.atrisk(:, l);
        R(R == 0) = Inf;
        jump = Qk ./ R;
        cumQ = cumsum((F.dC(:, l) ./ R.^2) .* Qk, 1);
        il = F.strata == l;
        psi_i(il, :) = double(F.cens(il)) .* jump(gi(il), :) - cumQ(gi(il), :);
    end
    U = eta_i + psi_i;
end

Bm = U' * U;
V = (A \ Bm) / A';
V = (V + V') / 2;
aux = struct('A', A, 'B', Bm, 'U', U, 'eta', eta_i);
end
