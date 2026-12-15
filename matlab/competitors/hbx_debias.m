function o = hbx_debias(X, Delta, Iota, Z, folds_lasso, folds_node, opt)
%HBX_DEBIAS  Debiased confidence intervals of Hou, Bradic and Xu (2019, Electronic Journal of
%   Statistics 13:4449-4507) for every coefficient of the Fine-Gray model (Supplementary Section
%   S3.16 and Table S22).
%
%   o = HBX_DEBIAS(X, Delta, Iota, Z, folds_lasso, folds_node)
%   o = HBX_DEBIAS(..., opt)
%
%   Their Section 2, with both tuning parameters chosen by 10-fold cross-validation as in their data
%   analysis (their simulations do not report the values):
%   1. lasso on the log pseudo-likelihood: l(b) + mu*||b||_1 with l = -2 l_n/n (FG_CORE; their
%      lambda = mu/2); mu from opt.nlam (20) values from mu_max to opt.ratio (0.02)*mu_max, chosen by
%      cross-validation over the folds folds_lasso (n x 1 labels) of the log pseudo-likelihood as
%      in Verweij and van Houwelingen: CVL(mu) = sum_k {L(b_-k) - L_-k(b_-k)}, L the log
%      pseudo-likelihood on the sum scale with the IPCW weights of the data it is computed on;
%   2. nodewise lasso, their (2.20)-(2.23), on U_i = int (Z_i - Zbar(t, b)) dN_i(t): for each j,
%      gamma_j minimizes (1/n)||U_j - U_-j gamma||^2 + 2 lam_j ||gamma||_1, lam_j from opt.nlam_node
%      (20) values from lam_max_j to opt.ratio_node (1e-3)*lam_max_j, chosen by cross-validation of
%      the squared error over folds_node; tau_j^2 = Gamma_j(gamma_j) + lam_j ||gamma_j||_1,
%      Theta_jj = 1/tau_j^2, Theta_jk = -gamma_jk/tau_j^2;
%   3. one step b = b_lasso + Theta * mdot(b_lasso), mdot = -grad l / 2, their (2.2);
%   4. V = (1/n) sum_i (eta_i + psi_i)(eta_i + psi_i)' at b (FG_SANDWICH; their 'SE corrected'
%      plug-in of Section 5), and intervals b_j -/+ z_{0.975} sqrt((Theta V Theta')_jj / n), their
%      (2.11).
%   The paper does not specify the algorithms: the lasso is computed by proximal Newton with
%   coordinate descent on the exact Hessian, along the path with warm starts, and the nodewise
%   problems by covariance-update coordinate descent, all j at once.
%
%   o: b, se, lo, hi (p x 1), b_lasso, mu, lam_node (p x 1), tau2 (p x 1), Theta, cvl.
if nargin < 7, opt = struct(); end
opt = set_default(opt, 'nlam', 20);
opt = set_default(opt, 'ratio', 0.02);
opt = set_default(opt, 'nlam_node', 20);
opt = set_default(opt, 'ratio_node', 1e-3);
X = X(:);  Delta = Delta(:);  Iota = Iota(:);
folds_lasso = folds_lasso(:);  folds_node = folds_node(:);
[bl, mu, F, cvl, mus] = lasso_cv(X, Delta, Iota, Z, folds_lasso, opt.nlam, opt.ratio);
n = F.n;
[~, g, ~, ax] = fg_hess(bl, Z, F);
Uh = double(F.ev) .* (Z - ax.Zb(F.g, :));        % their (2.20)
[Theta, lamj, tau2] = nodewise_cv(Uh, folds_node, opt.nlam_node, opt.ratio_node);
b = bl + Theta * (-g / 2);
[~, aux] = fg_sandwich(Z, F, b);
V = aux.U' * aux.U / n;
se = sqrt(max(diag(Theta * V * Theta'), 0) / n);
z = 1.959963984540054;
o = struct('b', b, 'se', se, 'lo', b - z * se, 'hi', b + z * se, 'b_lasso', bl, 'mu', mu, ...
           'lam_node', lamj(:), 'tau2', tau2(:), 'Theta', Theta, 'cvl', cvl, 'mus', mus);
end


function s = set_default(s, f, v)
if ~isfield(s, f) || isempty(s.(f)), s.(f) = v; end
end


function beta = lasso_prox_newton(Z, F, mu, beta, tol, maxit, sweeps)
% argmin l(b) + mu*||b||_1 from the start beta: proximal Newton with the exact Hessian
if nargin < 5, tol = 1e-8; end
if nargin < 6, maxit = 100; end
if nargin < 7, sweeps = 200; end
p = size(Z, 2);
[f, g, H] = fg_hess(beta, Z, F);
obj = f + mu * sum(abs(beta));
for it = 1:maxit
    x = beta;
    Hd = diag(H);
    Hd(Hd <= 0) = 1e-12;
    for sw = 1:sweeps
        dmax = 0;
        for k = 1:p
            gk = g(k) + H(k, :) * (x - beta);
            zk = x(k) - gk / Hd(k);
            nk = sign(zk) * max(abs(zk) - mu / Hd(k), 0);
            if nk ~= x(k)
                dmax = max(dmax, abs(nk - x(k)));
                x(k) = nk;
            end
        end
        if dmax < 1e-12, break; end
    end
    d = x - beta;
    if max(abs(d)) < tol
        beta = x;
        break;
    end
    delta = g' * d + mu * (sum(abs(x)) - sum(abs(beta)));
    s = 1;
    while true
        nb = beta + s * d;
        fn = fg_core(Z * nb, F) + mu * sum(abs(nb));
        if fn <= obj + 1e-4 * s * delta || s < 1e-8
            break;
        end
        s = s / 2;
    end
    beta = nb;
    [f, g, H] = fg_hess(beta, Z, F);
    obj = f + mu * sum(abs(beta));
    if max(abs(s * d)) < tol
        break;
    end
end
end


function B = lasso_path(Z, F, mus)
p = size(Z, 2);
B = zeros(p, numel(mus));
beta = zeros(p, 1);
for m = 1:numel(mus)
    beta = lasso_prox_newton(Z, F, mus(m), beta);
    B(:, m) = beta;
end
end


function [bl, mu, F, cvl, mus] = lasso_cv(X, Delta, Iota, Z, folds, nlam, ratio)
F = fg_prepare(X, Delta, Iota);
n = F.n;
p = size(Z, 2);
[~, g0] = fg_loss_grad(zeros(p, 1), Z, F);
mus = max(abs(g0)) * logspace(0, log10(ratio), nlam);
cvl = zeros(1, nlam);
for k = unique(folds)'
    tr = folds ~= k;
    Ft = fg_prepare(X(tr), Delta(tr), Iota(tr));
    Bt = lasso_path(Z(tr, :), Ft, mus);
    for m = 1:nlam
        b = Bt(:, m);
        cvl(m) = cvl(m) - (n / 2) * fg_core(Z * b, F) + (Ft.n / 2) * fg_core(Z(tr, :) * b, Ft);
    end
end
[~, mb] = max(cvl);
B = lasso_path(Z, F, mus(1:mb));
bl = B(:, mb);
mu = mus(mb);
end


function B = nodewise_cd(G, lam, B, sweeps, tol)
% all nodewise problems at once: column j of B minimizes
% G_jj - 2 G(:,j)'B(:,j) + B(:,j)'G B(:,j) + 2 lam_j ||B(:,j)||_1 with B(j,j) = 0
if nargin < 4, sweeps = 1000; end
if nargin < 5, tol = 1e-10; end
p = size(G, 1);
for sw = 1:sweeps
    dmax = 0;
    for k = 1:p
        Gkk = G(k, k);
        if Gkk <= 0, continue; end
        r = G(k, :) - G(k, :) * B + Gkk * B(k, :);
        nw = sign(r) .* max(abs(r) - lam, 0) / Gkk;
        nw(k) = 0;
        dmax = max(dmax, max(abs(nw - B(k, :))));
        B(k, :) = nw;
    end
    if dmax < tol, break; end
end
end


function [Theta, lam, tau2] = nodewise_cv(U, folds, nlam, ratio)
[n, p] = size(U);
G = U' * U / n;
off = abs(G - diag(diag(G)));
lmax = max(off, [], 1);
lmax(lmax <= 0) = 1e-12;
rel = logspace(0, log10(ratio), nlam);
err = zeros(nlam, p);
for k = unique(folds)'
    tr = folds ~= k;
    va = ~tr;
    Gt = U(tr, :)' * U(tr, :) / sum(tr);
    B = zeros(p);
    for m = 1:nlam
        B = nodewise_cd(Gt, lmax * rel(m), B);
        R = U(va, :) - U(va, :) * B;
        err(m, :) = err(m, :) + sum(R .^ 2, 1);
    end
end
[~, mbest] = min(err, [], 1);
lam = lmax .* rel(mbest);
B = zeros(p);
for m = 1:max(mbest)
    lam_m = lam;
    idx = m <= mbest;
    lam_m(idx) = lmax(idx) * rel(m);
    B = nodewise_cd(G, lam_m, B);
end
Gam = diag(G)' - 2 * sum(G .* B, 1) + sum(B .* (G * B), 1);
tau2 = Gam + lam .* sum(abs(B), 1);
Theta = (eye(p) - B') ./ tau2(:);
end
