function bstar = pseudo_true(beta1, beta2, model, p0, Sigma, tau, nbig, seed)
%PSEUDO_TRUE  Large-sample limit of the Fine-Gray estimator under the given design.
%   For model = 'psh' (the design of Section 3.1) this is beta1.  For model = 'csh'
%   (cause-specific hazards, Supplementary Section S3.7) the PSH model is misspecified and the
%   Fine-Gray estimator converges to a
%   pseudo-true value.  In the paper's design beta2 = -beta1 and Z is Gaussian, so both hazards
%   depend on Z only through beta1'Z and the limit is proportional to beta1 (as for misspecified
%   single-index models, Li and Duan, 1989; a fit with all covariates to 2e5 subjects gives the
%   other coordinates within Monte Carlo error of zero).  It is computed by fitting the
%   unpenalized PSH model with the covariates in the support of beta1 to one large simulated
%   sample (nbig subjects, private random stream); in Case A it is about 1.18 * beta1.

if strcmpi(model, 'psh')
    bstar = beta1(:);
    return;
end
if nargin < 7 || isempty(nbig), nbig = 2e5; end
if nargin < 8 || isempty(seed), seed = 54321; end
p = size(Sigma, 1);
use = find(beta1(:) ~= 0 | beta2(:) ~= 0);
s = RandStream('mt19937ar', 'Seed', seed);
prev = RandStream.setGlobalStream(s);              % gen_cr_data draws from the global stream
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
Zu = randn(nbig, numel(use)) * chol(Sigma(use, use));
[X, Delta, Iota] = gen_cr_data(Zu, beta1(use), beta2(use), model, p0, tau);
F = fg_prepare(X, Delta, Iota);
b = psh_newton(Zu, F);
bstar = zeros(p, 1);
bstar(use) = b;
end
