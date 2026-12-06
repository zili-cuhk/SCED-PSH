function c = sced_ebic(loss, df, n, p, xi)
%SCED_EBIC  Extended BIC of Chen and Chen (2008), eq. (10) of the paper, halved:
%       EBIC_xi / 2 = -l_n(beta_hat)/n + df*(log(n) + 2*xi*log(p))/(2n),
%   with loss = l(beta_hat) = -2 l_n(beta_hat)/n of FG_CORE and df the number of nonzero
%   coefficients; xi = 0 gives the usual BIC.  SCED selects (gamma, kappa) by this criterion
%   with xi = 1 on the candidate set of SCED_DEFAULT_CFG (both fixed by the pilot study,
%   PILOT_GRID_SUMMARY).  The competing methods keep the criterion of the original code
%   (SCED_IC).
%
%   c = SCED_EBIC(loss, df, n, p)        xi = 1
%   c = SCED_EBIC(loss, df, n, p, xi)

if nargin < 5 || isempty(xi), xi = 1; end
c = loss / 2 + df .* (log(n) + 2 * xi * log(p)) / (2 * n);
end
