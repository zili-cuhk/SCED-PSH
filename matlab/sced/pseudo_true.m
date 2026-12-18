function bstar = pseudo_true(beta1, beta2, model, p0, Sigma, tau, nbig, seed)
%PSEUDO_TRUE  Large-sample limit of the Fine-Gray estimator under the given design (beta1 for
%   model = 'psh'), from one large simulated sample (private random stream).

if strcmpi(model, 'psh')
    bstar = beta1(:);
    return;
end
if nargin < 7 || isempty(nbig), nbig = 2e5; end
if nargin < 8 || isempty(seed), seed = 54321; end
p = size(Sigma, 1);
use = find(beta1(:) ~= 0 | beta2(:) ~= 0);
s = RandStream('mt19937ar', 'Seed', seed);
prev = RandStream.setGlobalStream(s);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
Zu = randn(nbig, numel(use)) * chol(Sigma(use, use));
[X, Delta, Iota] = gen_cr_data(Zu, beta1(use), beta2(use), model, p0, tau);
F = fg_prepare(X, Delta, Iota);
b = psh_newton(Zu, F);
bstar = zeros(p, 1);
bstar(use) = b;
end
