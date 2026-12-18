function [A, U] = fg_scores(Z, F, b)
%FG_SCORES  Information matrix and IPCW score contributions of the Fine-Gray model, sum scale.
%
%   [A, U] = FG_SCORES(Z, F, b)
%     A   p x p information of -l_n at b
%     U   n x p score contributions with the Kaplan-Meier correction (U'U is the middle matrix
%         of the sandwich)

[n, s] = size(Z);
b = b(:);
[~, ~, H, ax] = fg_hess(b, Z, F);
Zb = ax.Zb; e = ax.e; r = ax.r;
A = (n / 2) * H;

gi = F.g;
a = cumsum(r);
Abar = cumsum(r .* Zb, 1);
rG = r .* F.Gleft;
bincl = flipud(cumsum(flipud(rG), 1));
bb = [bincl(2:end, :); zeros(1, F.L)];
Bbar = cell(F.L, 1);
T = zeros(n, s);
for l = 1:F.L
    Bincl = flipud(cumsum(flipud(rG(:, l) .* Zb), 1));
    Bbar{l} = [Bincl(2:end, :); zeros(1, s)];
    il = F.strata == l;
    T(il, :) = F.icomp(il) .* (bb(gi(il), l) .* Z(il, :) - Bbar{l}(gi(il), :));
end

eta_i = double(F.ev) .* (Z - Zb(gi, :)) ...
      - e .* (a(gi) .* Z - Abar(gi, :) + T);

psi_i = zeros(n, s);
for l = 1:F.L
    ce = F.icompS(:, l) .* e;
    ce0 = full(F.M * ce);
    ce1 = full(F.M * (ce .* Z));
    C0 = [0; cumsum(ce0(1:end-1))];
    C1 = [zeros(1, s); cumsum(ce1(1:end-1, :), 1)];
    Qk = bb(:, l) .* C1 - Bbar{l} .* C0;
    R = F.atrisk(:, l);
    R(R == 0) = Inf;
    jump = Qk ./ R;
    cumQ = cumsum((F.dC(:, l) ./ R.^2) .* Qk, 1);
    il = F.strata == l;
    psi_i(il, :) = double(F.cens(il)) .* jump(gi(il), :) - cumQ(gi(il), :);
end
U = eta_i + psi_i;
end
