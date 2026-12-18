function ic = sced_ic(loss, df, n, p, xi)
%SCED_IC  The criterion (9): -l_n/n + df log(n)/n, plus 2 xi df log(p)/n when xi > 0.
%
%   ic = SCED_IC(loss, df, n, p, xi)
if nargin < 5 || isempty(xi), xi = 0; end
ic = loss / 2 + df .* (log(n) + 2 * xi * log(p)) / n;
end
