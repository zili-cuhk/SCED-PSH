function [beta, info] = sced_fit(Z, F, beta0, lam, kap, th, opt)
%SCED_FIT  SCED fit for fixed (lambda, kappa, theta = 1/gamma^2) by Algorithm 1.
%
%   [beta, info] = SCED_FIT(Z, F, beta0, lam, kap, th, opt)
%     opt.blocks  cell array of index blocks (default {1:p})
%     opt.pen     p x 1 logical, false for unpenalized covariates
%     opt.t0      initial step parameter (default 1)
%     opt.tol     stopping tolerance (default 1e-5)
%     opt.kkt_tol largest KKT violation at convergence (default Inf)
%     opt.maxit   maximum number of sweeps (default 2000)
%     opt.df_max  abandon the fit above this size (default Inf)
%     opt.ups (0.5), opt.epsb (1e-8), opt.tmax (1e12)
%     opt.stream  random order of the blocks in every sweep (default [])

[n, p] = size(Z);
if nargin < 7, opt = struct(); end
opt = set_default(opt, 'blocks', {(1:p)'});
opt = set_default(opt, 'pen', true(p, 1));
opt = set_default(opt, 't0', 1);
opt = set_default(opt, 'tol', 1e-5);
opt = set_default(opt, 'kkt_tol', Inf);
opt = set_default(opt, 'maxit', 2000);
opt = set_default(opt, 'df_max', inf);
opt = set_default(opt, 'ups', 0.5);
opt = set_default(opt, 'epsb', 1e-8);
opt = set_default(opt, 'tmax', 1e12);
opt = set_default(opt, 'stream', []);

pen = logical(opt.pen(:));
blocks = opt.blocks;
nb = numel(blocks);
beta = beta0(:);
eta = Z * beta;
sZev = sum(Z(F.ev, :), 1)';
tb = opt.t0 * ones(nb, 1);
tlast = tb;
t1 = tb;
supp1 = beta ~= 0;
converged = false;
dense = false;
[f, v] = fg_core(eta, F);
dg = struct('nls', 0, 'ntrial', 0, 'nre_try', 0, 'nre_fail', 0, 'nre_acc', 0, 'nre_coef', 0, ...
            'nfail', 0, 'nslack', 0, 'tacc_max', 0, 'nbig', 0);
it = 0;
for it = 1:opt.maxit
    bold = beta;
    if isempty(opt.stream), order = 1:nb; else, order = randperm(opt.stream, nb); end
    for k = order
        J = blocks{k}(:);
        gJ = -(2 / n) * (sZev(J) - Z(:, J)' * v);
        pJ = pen(J);
        bJ = beta(J);
        q = f + lam * sum(sced_psi(abs(bJ(pJ)), kap, th));
        t = tb(k);
        tstart = t;
        dg.nls = dg.nls + 1;
        while true
            bt = bJ - gJ / t;
            newJ = bt;
            keep = pJ & (abs(t * bt) > lam * kap);
            newJ(pJ & ~keep) = 0;
            om = sced_dpsi(abs(bJ(keep)), kap, th) ./ max(abs(bJ(keep)), opt.epsb);
            newJ(keep) = t * bt(keep) ./ (t + lam * om);
            d = newJ - bJ;
            if ~any(d)
                break;
            end
            dg.ntrial = dg.ntrial + 1;
            re = pJ & (bJ == 0) & (newJ ~= 0);
            if any(re), dg.nre_try = dg.nre_try + 1; end
            etaN = eta + Z(:, J) * d;
            [fN, vN] = fg_core(etaN, F);
            qN = fN + lam * sum(sced_psi(abs(newJ(pJ)), kap, th));
            qstrict = q - 0.5 * opt.ups * t * (d' * d);
            if qN <= qstrict + 1e-12 * (1 + abs(q))
                if qN > qstrict, dg.nslack = dg.nslack + 1; end
                if any(re)
                    dg.nre_acc = dg.nre_acc + 1;
                    dg.nre_coef = dg.nre_coef + sum(re);
                end
                dg.tacc_max = max(dg.tacc_max, t);
                if t >= 1024 * tstart, dg.nbig = dg.nbig + 1; end
                beta(J) = newJ;
                eta = etaN;
                f = fN;
                v = vN;
                break;
            end
            if any(re), dg.nre_fail = dg.nre_fail + 1; end
            if t >= opt.tmax
                dg.nfail = dg.nfail + 1;
                break;
            end
            t = 2 * t;
        end
        tlast(k) = t;
        if it == 1, t1(k) = t; end
        tb(k) = max(t / 2, opt.t0);
    end
    if it == 1, supp1 = beta ~= 0; end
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
[f, kkt, viol] = sced_kkt(Z, F, beta, eta, sZev, lam, kap, th, pen);
tco = zeros(p, 1);
t1co = zeros(p, 1);
for k = 1:nb
    tco(blocks{k}(:)) = tlast(k);
    t1co(blocks{k}(:)) = t1(k);
end
z0 = pen & (beta == 0);
nz0 = pen & (beta ~= 0);
kkt0 = max([0; viol(z0)]);
kkt1 = max([0; viol(nz0 | ~pen)]);
if any(nz0), minnz = min(abs(beta(nz0))); else, minnz = Inf; end
info = struct('iter', it, 'converged', converged, 'kkt', kkt, 'loss', f, 'dense', dense, ...
              't', tco, 'supp1', supp1, 't1', t1co, 'kkt0', kkt0, 'kkt1', kkt1, 'minnz', minnz, ...
              'diag', dg);
end

function [f, kkt, viol] = sced_kkt(Z, F, beta, eta, sZev, lam, kap, th, pen)
% Largest violation of the coordinate-wise KKT conditions of Q.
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
