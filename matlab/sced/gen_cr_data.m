function [X, Delta, Iota] = gen_cr_data(Z, beta1, beta2, model, p0, tau)
%GEN_CR_DATA  Competing-risks data with independent censoring C ~ U(0, tau).
%
%   model = 'psh' : design of Fine and Gray (1999, Sec. 5), the main design of the paper (Section
%                   3.1).  The cause-1 subdistribution hazard
%                   is proportional with coefficient beta1 exactly:
%                     P(T <= t, cause 1 | Z) = 1 - [1 - p0*(1 - exp(-t))]^exp(Z*beta1),
%                   and given cause 2, T is exponential with rate exp(Z*beta2).
%   model = 'csh' : exponential cause-specific hazards exp(Z*beta1) and exp(Z*beta2) (the design
%                   of Supplementary Section S3.7 and of the pilot study, Section S3.4).  The
%                   PSH model is then misspecified and the
%                   Fine-Gray estimator targets a pseudo-true value (see PSEUDO_TRUE).
%   Iota = 1 for cause 1, 0 for cause 2 and for censored subjects.  Uses the global stream.

n = size(Z, 1);
switch lower(model)
    case 'psh'
        e1 = exp(Z * beta1);
        P1 = 1 - (1 - p0) .^ e1;                  % P(cause 1 | Z)
        c1 = rand(n, 1) < P1;
        U = rand(n, 1);
        T = zeros(n, 1);
        T(c1)  = -log(1 - (1 - (1 - U(c1) .* P1(c1)) .^ (1 ./ e1(c1))) / p0);
        T(~c1) = -log(1 - U(~c1)) ./ exp(Z(~c1, :) * beta2);
        Iota = double(c1);
    case 'csh'
        l1 = exp(Z * beta1);
        l2 = exp(Z * beta2);
        T = -log(1 - rand(n, 1)) ./ (l1 + l2);
        Iota = double(rand(n, 1) < l1 ./ (l1 + l2));
    otherwise
        error('gen_cr_data: unknown model "%s".', model);
end
C = tau * rand(n, 1);
Delta = double(T <= C);
X = min(T, C);
Iota(Delta == 0) = 0;
end
