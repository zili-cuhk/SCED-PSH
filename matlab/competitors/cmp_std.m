function [Zs, mu, sd] = cmp_std(Z, ddof)
%CMP_STD  Centered and scaled columns: mean 0 and sum(Zs.^2)/(n - ddof) = 1.
%   ddof = 0 as in crrp/ncvreg (default); ddof = 1 as R's scale(), used by coxphMIC.
%   mu and sd are returned as column vectors; beta on the original scale = beta_std ./ sd.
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
