function [beta, it] = cmp_ncv(Z, F, type, gam, lam, beta, wt, eps_rel, max_iter, tau)
%CMP_NCV  Penalized PSH fit at one lambda by the coordinate descent of crrp (Fu, Parikh and Zhou,
%   2017), which extends ncvreg (Breheny and Huang, 2011) to the PSH model.
%
%   Minimizes approximately  L(beta) + sum_j P(|beta_j|; lam * wt_j),  L = -l_n/n, with Z already
%   standardized.  Each iteration recomputes the IRLS weights h and working residuals r at the
%   current beta (CMP_IRLS_WEIGHTS) and makes one coordinate sweep over the active set with
%       u_j = sum_i h_i Z_ij r_i + v_j beta_j,   v_j = sum_i h_i Z_ij^2,
%       beta_j <- (linear-model thresholding rule of u_j) / v_j     (ncvreg's adaptive rescaling);
%   iterations stop when no coefficient changes by more than eps_rel relative to its previous value
%   and the support is unchanged (crrp's rule, default eps = 0.001); then the inactive coordinates
%   are checked and violators enter the active set.
%   type: 'lasso' | 'alasso' (lam*wt_j, wt_j = Inf keeps beta_j = 0) | 'scad' (a = gam) |
%         'mcp' (gamma = gam) | 'selo' (tau; global univariate minimizer, CMP_SELO_THRESH) |
%         'gselo' (theta = gam; global univariate minimizer, CMP_GSELO_THRESH; weights wt = 1).
[~, p] = size(Z);
if nargin < 8 || isempty(eps_rel), eps_rel = 1e-3; end
if nargin < 9 || isempty(max_iter), max_iter = 1000; end
if nargin < 10 || isempty(tau), tau = 0.01; end
excl = ~isfinite(wt);
lj = lam * wt;
lj(excl) = Inf;
Cg = [];
if strcmp(type, 'gselo')
    if any(wt ~= 1), error('cmp_ncv: GSELO is fitted with unit weights.'); end
    [~, Cg] = cmp_gselo_thresh(0, lam, gam);      % constants of (lam, theta), once per lambda
end
active = beta ~= 0;
it = 0;
while it < max_iter
    while it < max_iter
        it = it + 1;
        eta = Z * beta;
        [~, ~, h, y] = cmp_irls_weights(eta, F);
        r = y - eta;
        bold = beta;
        for j = find(active)'
            zj = Z(:, j);
            v = h' * (zj .^ 2);
            if v <= 0, continue; end
            u = (h .* zj)' * r + v * beta(j);
            bj = thresh(u, lj(j), type, gam, v, tau, Cg);
            d = bj - beta(j);
            if d ~= 0
                r = r - d * zj;
                beta(j) = bj;
            end
        end
        if converged(beta, bold, eps_rel), break; end
    end
    eta = Z * beta;
    [~, ~, h, y] = cmp_irls_weights(eta, F);
    r = y - eta;
    inact = find(~active & ~excl);
    viol = false(p, 1);
    if ~isempty(inact)
        uu = Z(:, inact)' * (h .* r);
        if strcmp(type, 'selo')
            viol(inact) = cmp_selo_thresh(uu, lj(inact), tau) ~= 0;
        elseif strcmp(type, 'gselo')
            viol(inact) = cmp_gselo_thresh(uu, lam, gam, Cg) ~= 0;
        else
            viol(inact) = abs(uu) > lj(inact);
        end
    end
    if ~any(viol), break; end
    active = active | viol;
end
end


function b = thresh(u, l1, type, gam, v, tau, Cg)
% ncvreg's univariate updates (alpha = 1), divided by v.
if strcmp(type, 'selo')
    b = cmp_selo_thresh(u, l1, tau) / v;
    return
end
if strcmp(type, 'gselo')
    b = cmp_gselo_thresh(u, l1, gam, Cg) / v;
    return
end
s = sign(u);
au = abs(u);
if au <= l1
    b = 0;
    return
end
switch type
    case {'lasso', 'alasso'}
        b = s * (au - l1) / v;
    case 'mcp'
        if au <= gam * l1
            b = s * (au - l1) / (v * (1 - 1 / gam));
        else
            b = u / v;
        end
    case 'scad'
        if au <= 2 * l1
            b = s * (au - l1) / v;
        elseif au <= gam * l1
            b = s * (au - gam * l1 / (gam - 1)) / (v * (1 - 1 / (gam - 1)));
        else
            b = u / v;
        end
    otherwise
        error('cmp_ncv: unknown penalty "%s".', type);
end
end


function ok = converged(b, bold, eps_rel)
ok = true;
for j = 1:numel(b)
    if b(j) ~= 0 && bold(j) ~= 0
        if abs((b(j) - bold(j)) / bold(j)) > eps_rel
            ok = false;
            return
        end
    elseif (b(j) == 0) ~= (bold(j) == 0)
        ok = false;
        return
    end
end
end
