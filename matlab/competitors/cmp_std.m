function [Zs, mu, sd] = cmp_std(Z, ddof)
%CMP_STD  Centered and scaled columns, sum(Zs.^2)/(n - ddof) = 1 (ddof = 0 by default).
if nargin < 2, ddof = 0; end
n = size(Z, 1);
mu = mean(Z, 1);
Zs = Z - mu;
sd = sqrt(sum(Zs .^ 2, 1) / (n - ddof));
sd(sd == 0) = 1;
Zs = Zs ./ sd;
mu = mu(:);
sd = sd(:);
end
