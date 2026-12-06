function ic = sced_ic(loss, df, n, p, xi)
%SCED_IC  The criterion of the original code, used for the tuning parameters of the competing
%   methods (SCED itself uses the EBIC of SCED_EBIC):
%
%       IC = -l_n(beta_hat)/n + df*log(n)/n,
%
%   l_n = log pseudo-likelihood (eq. 2), df = number of nonzero coefficients.  The fitting
%   routines return the loss l(beta) = -2*l_n(beta)/n of eq. (3), so  IC = loss/2 + df*log(n)/n.
%   xi > 0 adds 2*xi*df*log(p)/n (EBIC-type choices on the same paths); default xi = 0.
%   loss and df may be arrays of the same size.
if nargin < 5 || isempty(xi), xi = 0; end
ic = loss / 2 + df .* (log(n) + 2 * xi * log(p)) / n;
end
