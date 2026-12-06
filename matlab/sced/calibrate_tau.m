function tau = calibrate_tau(beta1, beta2, model, p0, Sigma, target, nbig, seed)
%CALIBRATE_TAU  Upper bound tau of C ~ U(0, tau) giving censoring rate P(T > C) = target,
%   by bisection on one large simulated sample (private random stream; the global stream is
%   not touched).  Only the covariates with a nonzero coefficient are simulated, which gives
%   the exact distribution of the linear predictors and keeps memory small when p is large.

if nargin < 7 || isempty(nbig), nbig = 2e5; end
if nargin < 8 || isempty(seed), seed = 12345; end
s = RandStream('mt19937ar', 'Seed', seed);
S = find(beta1(:) ~= 0 | beta2(:) ~= 0);
if isempty(S), S = 1; end
Zs = randn(s, nbig, numel(S)) * chol(Sigma(S, S));
eta1 = Zs * beta1(S);
eta2 = Zs * beta2(S);
U1 = rand(s, nbig, 1); U2 = rand(s, nbig, 1); U3 = rand(s, nbig, 1);
switch lower(model)
    case 'psh'
        e1 = exp(eta1);
        P1 = 1 - (1 - p0) .^ e1;
        c1 = U1 < P1;
        T = zeros(nbig, 1);
        T(c1)  = -log(1 - (1 - (1 - U2(c1) .* P1(c1)) .^ (1 ./ e1(c1))) / p0);
        T(~c1) = -log(1 - U2(~c1)) ./ exp(eta2(~c1));
    otherwise
        T = -log(1 - U2) ./ (exp(eta1) + exp(eta2));
end
lo = 0.01; hi = 20;
while mean(T > hi * U3) > target          % make sure the bracket contains the target
    hi = 2 * hi;
end
for it = 1:60
    mid = (lo + hi) / 2;
    if mean(T > mid * U3) > target
        lo = mid;
    else
        hi = mid;
    end
end
tau = (lo + hi) / 2;
end
