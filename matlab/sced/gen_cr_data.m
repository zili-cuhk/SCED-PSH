function [X, Delta, Iota] = gen_cr_data(Z, beta1, beta2, model, p0, tau)
%GEN_CR_DATA  Competing-risks data with censoring C ~ U(0, tau).
%
%   [X, Delta, Iota] = GEN_CR_DATA(Z, beta1, beta2, model, p0, tau)
%     model   'psh' (Fine and Gray, 1999, Section 5) or 'csh' (cause-specific hazards)
%     Iota    1 for cause 1, 0 otherwise

n = size(Z, 1);
switch lower(model)
    case 'psh'
        e1 = exp(Z * beta1);
        P1 = 1 - (1 - p0) .^ e1;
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
