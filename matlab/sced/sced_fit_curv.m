function [beta, info] = sced_fit_curv(Z, F, beta0, lam, kap, th, opt)
%SCED_FIT_CURV  SCED fit for fixed (lambda, kappa, theta = 1/gamma^2) with coordinate-wise step
%   parameters equal to the curvature of the loss (Section 2.7 of the paper: the rule with the
%   KKT-calibrated threshold).
%
%   The update (8) of SCED_FIT with the common step parameter t replaced by t_j = tau * h_j, h_j
%   the curvature of l = -2 l_n/n in coordinate j at the current estimate (the diagonal of its
%   Hessian, FG_DIAG_CURV, bounded below by opt.hmin):
%       beta_tilde_j = beta_j - grad_j l(beta) / t_j
%       beta_j <- 0                                        if |t_j * beta_tilde_j| <= lambda*kappa
%       beta_j <- t_j*beta_tilde_j / (t_j + lambda*w_j)    otherwise,
%   w_j = psi'(|beta_j|) / max(|beta_j|, epsb), all coordinates updated together; in every sweep
%   tau = 1 first and tau is doubled until Q decreases by at least (ups/2)*sum_j t_j*step_j^2.
%   With t_j = h_j a coefficient at zero stays at zero exactly when |grad_j l| <= lambda*kappa, and
%   a nonzero coefficient is kept when |t_j beta_j - grad_j l| > lambda*kappa, so that both
%   conditions compare the same quantity with lambda*kappa to first order: there is no band of
%   values in which a zero and a nonzero coefficient are both fixed points, which with a common t
%   larger than h_j is lambda*kappa*h_j/t < |grad_j l at 0| <= lambda*kappa.
%   Unpenalized coordinates (opt.pen = false) take the step beta_tilde_j.
%
%   [beta, info] = SCED_FIT_CURV(Z, F, beta0, lam, kap, th)
%   [beta, info] = SCED_FIT_CURV(Z, F, beta0, lam, kap, th, opt)
%   opt.pen, opt.tol, opt.kkt_tol, opt.maxit, opt.df_max, opt.ups, opt.epsb, opt.tmax as in
%   SCED_FIT (full-coordinate update only); opt.hmin (default 1e-6).
%   info as in SCED_FIT: iter, converged, kkt, loss, dense, t (p x 1: the step parameters t_j of
%   the last screening, for SI_SCED), supp1 (support after the first sweep), t1 (step parameters
%   of the first sweep).

[n, p] = size(Z);
if nargin < 7, opt = struct(); end
opt = set_default(opt, 'pen', true(p, 1));
opt = set_default(opt, 'tol', 1e-5);
opt = set_default(opt, 'kkt_tol', Inf);
opt = set_default(opt, 'maxit', 2000);
opt = set_default(opt, 'df_max', inf);
opt = set_default(opt, 'ups', 0.5);
opt = set_default(opt, 'epsb', 1e-8);
opt = set_default(opt, 'tmax', 1e12);
opt = set_default(opt, 'hmin', 1e-6);

pen = logical(opt.pen(:));
beta = beta0(:);
eta = Z * beta;
sZev = sum(Z(F.ev, :), 1)';
Z2 = Z .^ 2;
[f, v, S0, e] = fg_core(eta, F);
tco = ones(p, 1);
t1co = ones(p, 1);
supp1 = beta ~= 0;
converged = false;
dense = false;
it = 0;
for it = 1:opt.maxit
    bold = beta;
    g = -(2 / n) * (sZev - Z' * v);
    h = max(fg_diag_curv(Z, F, v, S0, e, Z2), opt.hmin);
    q = f + lam * sum(sced_psi(abs(beta(pen)), kap, th));
    tau = 1;
    while true
        t = tau * h;
        bt = beta - g ./ t;
        newb = bt;                                      % unpenalized coordinates: step bt
        keep = pen & (abs(t .* bt) > lam * kap);        % KKT zero-screening
        newb(pen & ~keep) = 0;
        om = sced_dpsi(abs(beta(keep)), kap, th) ./ max(abs(beta(keep)), opt.epsb);
        newb(keep) = t(keep) .* bt(keep) ./ (t(keep) + lam * om);   % diagonal LQA shrinkage
        d = newb - beta;
        if ~any(d)                                      % nothing moves
            break;
        end
        etaN = Z * newb;
        [fN, vN, S0N, eN] = fg_core(etaN, F);
        qN = fN + lam * sum(sced_psi(abs(newb(pen)), kap, th));
        if qN <= q - 0.5 * opt.ups * sum(t .* d .^ 2) + 1e-12 * (1 + abs(q))   % sufficient descent
            beta = newb;
            eta = etaN;
            f = fN;
            v = vN;
            S0 = S0N;
            e = eN;
            break;
        end
        if tau >= opt.tmax                              % no acceptable step: keep the estimate
            break;
        end
        tau = 2 * tau;
    end
    tco = t;
    if it == 1
        t1co = t;
        supp1 = beta ~= 0;
    end
    if nnz(beta) > opt.df_max
        dense = true;
        break;
    end
    dd = beta - bold;
    if dd' * dd <= opt.tol * max(bold' * bold, 1)
        [~, kkt] = sced_kkt(Z, F, beta, eta, sZev, lam, kap, th, pen);
        if kkt <= opt.kkt_tol
            converged = true;
            break;
        end
    end
end
[f, kkt] = sced_kkt(Z, F, beta, eta, sZev, lam, kap, th, pen);
info = struct('iter', it, 'converged', converged, 'kkt', kkt, 'loss', f, 'dense', dense, ...
              't', tco, 'supp1', supp1, 't1', t1co);
end


function [f, kkt] = sced_kkt(Z, F, beta, eta, sZev, lam, kap, th, pen)
% Largest violation of the coordinate-wise KKT conditions of Q (as in SCED_FIT).
[f, v] = fg_core(eta, F);
g = -(2 / F.n) * (sZev - Z' * v);
viol = zeros(numel(beta), 1);
z  = pen & (beta == 0);
nz = pen & (beta ~= 0);
viol(z)  = max(abs(g(z)) - lam * kap, 0);
viol(nz) = abs(g(nz) + lam * sced_dpsi(abs(beta(nz)), kap, th) .* sign(beta(nz)));
viol(~pen) = abs(g(~pen));
kkt = max(viol);
end


function s = set_default(s, name, val)
if ~isfield(s, name) || isempty(s.(name))
    s.(name) = val;
end
end
