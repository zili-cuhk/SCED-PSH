function [beta, info] = sced_fit(Z, F, beta0, lam, kap, th, opt)
%SCED_FIT  One SCED fit for fixed (lambda, kappa, theta = 1/gamma^2).
%
%   Minimizes  Q(beta) = l(beta) + lambda * sum_{penalized j} psi(|beta_j|; kappa, theta),
%   l(beta) = -2*l_n(beta)/n, with the update of the manuscript (eq. 8):
%       beta_tilde = beta - grad l(beta) / t
%       beta_j <- 0                                   if |t * beta_tilde_j| <= lambda*kappa
%       beta_j <- t*beta_tilde_j / (t + lambda*w_j)    otherwise,
%       w_j = psi'(|beta_j|) / max(|beta_j|, epsb),
%   where t is doubled until Q decreases by at least (ups/2)*t*||step||^2 (Algorithm 1).
%   Unpenalized coordinates (opt.pen = false) take a plain gradient step.
%
%   opt.blocks  cell array of index vectors (default {1:p}: full-coordinate update). Blocks are
%               updated cyclically and the score is recomputed after every block that moved,
%               i.e. a genuine block-coordinate descent.
%   opt.pen     p x 1 logical, true = penalized (default all true; e.g. false for age).
%   opt.t0      initial step parameter t (default 1).  The first update zeroes every penalized
%               coefficient with |beta_tilde_j| <= lambda*kappa/t0, so t0 must stay fixed and be
%               reported together with the kappa grid.
%   opt.tol     stop when ||beta_new - beta||^2 <= tol*max(||beta||^2,1)   (default 1e-5, the
%               stopping rule of Algorithm 1 with eps = 1e-5)
%   opt.kkt_tol ... and the largest KKT violation is <= kkt_tol             (default Inf: no
%               KKT requirement; the tests use tol = 1e-12, kkt_tol = 1e-6)
%   opt.maxit   maximum number of sweeps (default 2000)
%   opt.df_max  abandon the fit once more than df_max coefficients are nonzero (default Inf);
%               such fits are flagged info.dense = true and ignored by SCED_TUNE.
%   opt.ups (0.5), opt.epsb (1e-8), opt.tmax (1e12)
%   opt.stream  RandStream: blocks are visited in a random order in every sweep (as in the
%               sensitivity analysis (c) of the real data); [] (default): in the given order
%
%   info.iter, info.converged, info.kkt (largest KKT violation), info.loss = l(beta_hat),
%   info.dense, info.t (p x 1: the step parameter t of the last screening of each coordinate's
%   block, so that coordinate j is zero exactly when |t_j*beta_tilde_j| <= lambda*kappa in the
%   last sweep; SI_SCED), info.supp1 (p x 1 logical: the nonzero coefficients after the first
%   sweep) and info.t1 (p x 1: the step parameter accepted in the first sweep for each coordinate's
%   block; SCED_CALIB_THRESHOLD).
%   info.kkt0 and info.kkt1: the largest KKT violation over the zero and over the nonzero
%   penalized coefficients; info.minnz: the smallest nonzero |beta_j| of a penalized coefficient
%   (Inf if none).  info.diag counts the events of the line search (bookkeeping only; the
%   computation is the same with and without it): nls (line searches), ntrial (trial updates),
%   nre_try (trials in which a zero coefficient is nonzero: re-entry), nre_fail (such trials that
%   failed the descent condition), nre_acc (accepted steps with a re-entry) and nre_coef (the
%   coefficients that re-entered in them), nfail (line searches that reached t = tmax without an
%   acceptable step, after which the block is left unchanged: the failure rule), nslack (steps
%   accepted only because of the rounding allowance 1e-12*(1 + |Q|) of the descent condition),
%   tacc_max (largest accepted t) and nbig (steps accepted with t >= 1024 times the starting t).
%
%   Remark.  psi''(0) = 2*(theta - kappa^2) > 0, so the penalty is convex on [0, gamma/sqrt(3)].
%   A zero coefficient whose score exceeds lambda*kappa therefore moves to a tiny stationary
%   value (about (|score|/lambda - kappa)/(2*theta)), not to a sizeable one; such coefficients
%   count as selected.  Coefficients can become sizeable only if they are sizeable initially.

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
tlast = tb;                                          % t of the last screening of each block
t1 = tb;                                             % t accepted in the first sweep
supp1 = beta ~= 0;
converged = false;
dense = false;
[f, v] = fg_core(eta, F);                            % loss and score vector at the current beta
dg = struct('nls', 0, 'ntrial', 0, 'nre_try', 0, 'nre_fail', 0, 'nre_acc', 0, 'nre_coef', 0, ...
            'nfail', 0, 'nslack', 0, 'tacc_max', 0, 'nbig', 0);    % line-search bookkeeping
it = 0;
for it = 1:opt.maxit
    bold = beta;
    if isempty(opt.stream), order = 1:nb; else, order = randperm(opt.stream, nb); end
    for k = order
        J = blocks{k}(:);
        gJ = -(2 / n) * (sZev(J) - Z(:, J)' * v);      % block of the gradient at the current beta
        pJ = pen(J);
        bJ = beta(J);
        q = f + lam * sum(sced_psi(abs(bJ(pJ)), kap, th));
        t = tb(k);
        tstart = t;
        dg.nls = dg.nls + 1;
        while true
            bt = bJ - gJ / t;
            newJ = bt;                                  % unpenalized coordinates: gradient step
            keep = pJ & (abs(t * bt) > lam * kap);      % KKT zero-screening
            newJ(pJ & ~keep) = 0;
            om = sced_dpsi(abs(bJ(keep)), kap, th) ./ max(abs(bJ(keep)), opt.epsb);
            newJ(keep) = t * bt(keep) ./ (t + lam * om); % diagonal LQA shrinkage
            d = newJ - bJ;
            if ~any(d)                                  % nothing moves (e.g. a block of zeros)
                break;
            end
            dg.ntrial = dg.ntrial + 1;
            re = pJ & (bJ == 0) & (newJ ~= 0);          % zero coefficients re-entering in this trial
            if any(re), dg.nre_try = dg.nre_try + 1; end
            etaN = eta + Z(:, J) * d;
            [fN, vN] = fg_core(etaN, F);
            qN = fN + lam * sum(sced_psi(abs(newJ(pJ)), kap, th));
            qstrict = q - 0.5 * opt.ups * t * (d' * d);
            if qN <= qstrict + 1e-12 * (1 + abs(q))     % sufficient descent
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
            if t >= opt.tmax                            % no acceptable step: keep the block
                dg.nfail = dg.nfail + 1;
                break;
            end
            t = 2 * t;
        end
        tlast(k) = t;
        if it == 1, t1(k) = t; end
        tb(k) = max(t / 2, opt.t0);                     % let the step grow back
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
% Largest violation of the coordinate-wise KKT conditions of Q (and the violation of each
% coordinate).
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
