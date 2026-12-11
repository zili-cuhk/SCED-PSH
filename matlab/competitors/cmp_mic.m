function out = cmp_mic(Z, F, stream, opt)
%CMP_MIC  MIC (Su, Wijayasinghe, Fan and Zhang, 2016) for the PSH model, implemented as the R
%   package coxphMIC (Nabi and Su, 2017) with the Fine-Gray pseudo-likelihood in place of the Cox
%   partial likelihood:
%     - covariates standardized as R's scale() (scale.x = TRUE);
%     - objective  Q(gamma) = -2 l_n(beta(gamma)) + lambda0 * sum_j tanh(a gamma_j^2),
%       beta_j = gamma_j * tanh(a gamma_j^2), a = n0, lambda0 = log(n0) (method = "BIC");
%     - start at the MPLE (method.beta0 = "MPLE"); the ridge estimate with theta0 = 1 (coxph
%       ridge penalty theta/2 * ||beta||^2) when p >= n1 or the MPLE diverges;
%     - R's optim: SANN (maxit.global = 300, temp = 10, tmax = 10), then BFGS from the SANN point
%       (maxit.local = 100, reltol = sqrt(eps), finite-difference gradient with ndeps = 1e-3);
%     - coefficients with |beta| < opt.thr = 1e-5 (standardized scale) set to zero, the zero
%       threshold of the competing methods; zeros = not selected.
%   n0 is the number of uncensored subjects, as for SCED's lambda = log(n0).  stream: RandStream for
%   SANN (kept separate from the data-generating stream).  Returns beta on the original scale.
%   opt.a_mult and opt.lam0 change a to a_mult * n0 and lambda0 (Supplementary Table S15;
%   defaults 1 and log(n0)).
[n, p] = size(Z);
if nargin < 4, opt = struct(); end
def = struct('maxit_global', 300, 'maxit_local', 100, 'thr', 1e-5, 'ndeps', 1e-3, ...
             'reltol', sqrt(eps), 'temp', 10, 'tmax', 10, 'a_mult', 1, 'lam0', []);
for f = fieldnames(def)'
    if ~isfield(opt, f{1}) || isempty(opt.(f{1})), opt.(f{1}) = def.(f{1}); end
end
[Zs, ~, sd] = cmp_std(Z, 1);
a = opt.a_mult * F.n0;
if isempty(opt.lam0), lam0 = log(F.n0); else, lam0 = opt.lam0; end
start = 'mple';
b0 = [];
if p < F.n1
    b0 = psh_newton(Zs, F);
    if any(~isfinite(b0)) || max(abs(b0)) > 20, b0 = []; end
end
if isempty(b0)
    start = 'ridge';
    b0 = psh_newton(Zs, F, [], 1 / n);
end
fn = @(g) mic_obj(g, Zs, F, a, lam0);
g1 = b0;
if opt.maxit_global > 0
    g1 = samin(fn, b0, stream, opt.maxit_global, opt.tmax, opt.temp);
end
[g2, y2, it] = vmmin(fn, @(g) numgrad(fn, g, opt.ndeps), g1, opt.maxit_local, opt.reltol);
beta_std = g2 .* tanh(a * g2 .^ 2);
beta_std(abs(beta_std) < opt.thr) = 0;
out = struct('method', 'mic', 'beta', beta_std ./ sd, 'beta_ebic', beta_std ./ sd, ...
             'lambda', lam0, 'lambda_ebic', lam0, 'gamma', g2, 'obj', y2, 'obj_start', fn(b0), ...
             'iter', it, 'start', start, 'beta_std', beta_std);
end


function q = mic_obj(g, Z, F, a, lam0)
tg = tanh(a * g .^ 2);
q = F.n * fg_core(Z * (g .* tg), F) + lam0 * sum(tg);
end


function g = numgrad(fn, x, h)
% optim's finite-difference gradient: central differences with step ndeps
g = zeros(size(x));
for i = 1:numel(x)
    xp = x;  xp(i) = xp(i) + h;
    xm = x;  xm(i) = xm(i) - h;
    g(i) = (fn(xp) - fn(xm)) / (2 * h);
end
end


function [pb, yb] = samin(fn, x0, stream, maxit, tmax, ti)
% optim(method = "SANN") with the default Gaussian Markov kernel (R src/appl/optim.c, samin)
E1 = 1.7182818;
big = 1.0e35;
pb = x0;
yb = fn(pb);
if ~isfinite(yb), yb = big; end
pc = pb;
y = yb;
scale = 1 / ti;
its = 1;
while its < maxit
    t = ti / log(its + E1);
    k = 1;
    while k <= tmax && its < maxit
        ptry = pc + scale * t * randn(stream, numel(pc), 1);
        ytry = fn(ptry);
        if ~isfinite(ytry), ytry = big; end
        dy = ytry - y;
        if dy <= 0 || rand(stream) < exp(-dy / t)
            pc = ptry;
            y = ytry;
            if y <= yb
                pb = pc;
                yb = y;
            end
        end
        its = its + 1;
        k = k + 1;
    end
end
end


function [b, Fmin, it] = vmmin(fn, gr, b, maxit, reltol)
% optim(method = "BFGS") (R src/appl/optim.c, vmmin), abstol = -Inf
stepredn = 0.2;
acctol = 0.0001;
reltest = 10.0;
n = numel(b);
f = fn(b);
if ~isfinite(f), error('cmp_mic: initial value in vmmin is not finite'); end
Fmin = f;
g = gr(b);
it = 1;
gradcount = 1;
ilast = gradcount;
B = eye(n);
while true
    if ilast == gradcount
        B = eye(n);
    end
    X = b;
    c = g;
    t = -B * g;
    gradproj = t' * g;
    if gradproj < 0
        steplength = 1.0;
        accpoint = false;
        while true
            bn = X + steplength * t;
            count = sum(reltest + X == reltest + bn);
            b = bn;
            if count < n
                f = fn(b);
                accpoint = isfinite(f) && (f <= Fmin + gradproj * steplength * acctol);
                if ~accpoint
                    steplength = steplength * stepredn;
                end
            end
            if count == n || accpoint
                break
            end
        end
        enough = (f > -Inf) && abs(f - Fmin) > reltol * (abs(Fmin) + reltol);
        if ~enough
            count = n;
            Fmin = f;
        end
        if count < n
            Fmin = f;
            g = gr(b);
            gradcount = gradcount + 1;
            it = it + 1;
            t = steplength * t;
            c = g - c;
            D1 = t' * c;
            if D1 > 0
                Xv = B * c;
                D2 = 1.0 + (Xv' * c) / D1;
                B = B + (D2 * (t * t') - Xv * t' - t * Xv') / D1;
            else
                ilast = gradcount;
            end
        else
            if ilast < gradcount
                count = 0;
                ilast = gradcount;
            end
        end
    else
        count = 0;
        if ilast == gradcount
            count = n;
        else
            ilast = gradcount;
        end
    end
    if it >= maxit
        break
    end
    if gradcount - ilast > 2 * n
        ilast = gradcount;
    end
    if ~(count ~= n || ilast ~= gradcount)
        break
    end
end
end
