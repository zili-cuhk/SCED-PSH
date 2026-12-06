function [beta, it] = psh_newton(Z, F, beta0, ridge, tol, maxit)
%PSH_NEWTON  Unpenalized PSH (Fine-Gray) estimator, or ridge-PSH when ridge > 0, by damped
%   Newton steps on l(beta) + ridge*||beta||^2.  Used as the initial value when p is small
%   relative to the number of cause-1 events.
%
%   [beta, it] = PSH_NEWTON(Z, F)               % unpenalized MLE from 0
%   [beta, it] = PSH_NEWTON(Z, F, beta0, ridge, tol, maxit)

p = size(Z, 2);
if nargin < 3 || isempty(beta0), beta0 = zeros(p, 1); end
if nargin < 4 || isempty(ridge), ridge = 0; end
if nargin < 5 || isempty(tol),   tol = 1e-9; end
if nargin < 6 || isempty(maxit), maxit = 100; end

beta = beta0(:);
[f, g, H] = fg_hess(beta, Z, F);
obj = f + ridge * (beta' * beta);
it = 0;
for it = 1:maxit
    gr = g + 2 * ridge * beta;
    Hr = H + 2 * ridge * eye(p);
    step = Hr \ gr;
    s = 1;
    while true                                  % Armijo backtracking
        nb = beta - s * step;
        fn = fg_core(Z * nb, F) + ridge * (nb' * nb);
        if fn <= obj - 1e-4 * s * (gr' * step) || s < 1e-10
            break;
        end
        s = s / 2;
    end
    beta = nb;
    [f, g, H] = fg_hess(beta, Z, F);
    obj = f + ridge * (beta' * beta);
    if max(abs(s * step)) < tol
        break;
    end
end
end
