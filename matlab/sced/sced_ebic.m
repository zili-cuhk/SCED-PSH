function c = sced_ebic(loss, df, n, p, xi)
%SCED_EBIC  Extended BIC of eq. (10), halved: -l_n/n + df (log(n) + 2 xi log(p))/(2n).
%
%   c = SCED_EBIC(loss, df, n, p)        xi = 1
%   c = SCED_EBIC(loss, df, n, p, xi)

if nargin < 5 || isempty(xi), xi = 1; end
c = loss / 2 + df .* (log(n) + 2 * xi * log(p)) / (2 * n);
end
