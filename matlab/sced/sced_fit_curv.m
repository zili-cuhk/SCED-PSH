function [beta, info] = sced_fit_curv(Z, F, beta0, lam, kap, th, opt)
%SCED_FIT_CURV  SCED fit with coordinate-wise step parameters equal to the curvature of the loss
%   (Section 2.7).
%
%   [beta, info] = SCED_FIT_CURV(Z, F, beta0, lam, kap, th, opt)
%     opt as in SCED_FIT (full-coordinate update), and opt.hmin (default 1e-6)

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
        newb = bt;
        keep = pen & (abs(t .* bt) > lam * kap);
        newb(pen & ~keep) = 0;
        om = sced_dpsi(abs(beta(keep)), kap, th) ./ max(abs(beta(keep)), opt.epsb);
        newb(keep) = t(keep) .* bt(keep) ./ (t(keep) + lam * om);
        d = newb - beta;
        if ~any(d)
            break;
        end
        etaN = Z * newb;
        [fN, vN, S0N, eN] = fg_core(etaN, F);
        qN = fN + lam * sum(sced_psi(abs(newb(pen)), kap, th));
        if qN <= q - 0.5 * opt.ups * sum(t .* d .^ 2) + 1e-12 * (1 + abs(q))
            beta = newb;
            eta = etaN;
            f = fN;
            v = vN;
            S0 = S0N;
            e = eN;
            break;
        end
        if tau >= opt.tmax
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
