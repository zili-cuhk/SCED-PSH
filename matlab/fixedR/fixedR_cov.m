function Sig = fixedR_cov(Z, F, S, bS)
%FIXEDR_COV  Covariance L*B*L' of the statistic W = (W_S, W_N) (N = complement of S, both
%   ascending), computed exactly as in SI_SCED: A and B are the Fine-Gray information and the
%   covariance of the IPCW score with the Kaplan-Meier correction (sum scale, FG_SANDWICH) at the
%   refit (bS on S, 0 elsewhere), and
%       L = [A_SS^{-1}, 0; (2/n) A_NS A_SS^{-1}, -(2/n) I].
[n, p] = size(Z);
S = S(:);
N = setdiff((1:p)', S);
m = numel(S);
q = numel(N);
full = zeros(p, 1);
full(S) = bS;
[~, aux] = fg_sandwich(Z, F, full);
idx = [S; N];
A = aux.A(idx, idx);
B = aux.B(idx, idx);
AinvSS = inv(A(1:m, 1:m));
L = zeros(m + q);
L(1:m, 1:m) = AinvSS;
L(m+1:end, 1:m) = (2 / n) * A(m+1:end, 1:m) * AinvSS;
L(m+1:end, m+1:end) = -(2 / n) * eye(q);
Sig = L * B * L';
Sig = (Sig + Sig') / 2;
end
