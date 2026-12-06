function out = cmp_fit(Z, F, method, init, opt)
%CMP_FIT  LASSO, ALASSO, SCAD, MCP or SELO for the PSH model, lambda chosen by SCED_IC.
%
%   out = CMP_FIT(Z, F, method)            method: 'lasso' | 'scad' | 'mcp' | 'selo'
%   out = CMP_FIT(Z, F, 'alasso', init)    init: initial estimate on the original scale
%   out = CMP_FIT(..., opt)                options (defaults below)
%
%   As in crrp (Fu, Parikh and Zhou, 2017): covariates standardized; coordinate descent along a
%   decreasing path of 50 lambda values down to 0.001 * lambda_max with warm starts (CMP_PATH,
%   CMP_NCV); SCAD a = 3.7 and MCP gamma = 1.01 (Section 3.1 of the paper; opt.scad_a and
%   opt.mcp_gamma change them); convergence eps = 0.001;
%   lambda by the criterion used for SCED, IC = -l_n/n + df log(n)/n (SCED_IC, eq. 9 of the
%   paper).  ALASSO: weights 1/|init_j| on the standardized scale (Zou, 2006; Zhang and Lu,
%   2007); coefficients with init_j = 0 stay 0.  SELO: tau = 0.01 (Dicker, Huang and Lin, 2013).
%   The path stops when df > max(10, floor(n1/2)), the bound used for SCED.  The selection by
%   IC + 2 xi df log(p)/n with xi = 0.5 (EBIC, eq. 10) on the same path is also returned.
%
%   out.beta, out.beta_ebic : p x 1 estimates on the original scale (IC, EBIC xi = 0.5)
%   out.lambda, out.lambda_ebic, out.k, out.k_ebic, out.path (on the standardized scale)
[n, p] = size(Z);
if nargin < 4, init = []; end
if nargin < 5, opt = struct(); end
def = struct('nlam', 50, 'ratio', 1e-3, 'eps', 1e-3, 'max_iter', 1000, 'tau', 0.01, ...
             'scad_a', 3.7, 'mcp_gamma', 1.01, 'thr', 1e-5, ...
             'df_max', max(10, floor(F.n1 / 2)), 'xi', 0.5);
for f = fieldnames(def)'
    if ~isfield(opt, f{1}) || isempty(opt.(f{1})), opt.(f{1}) = def.(f{1}); end
end
[Zs, ~, sd] = cmp_std(Z, 0);
wt = ones(p, 1);
gam = 0;
switch method
    case 'scad'
        gam = opt.scad_a;
    case 'mcp'
        gam = opt.mcp_gamma;
    case 'alasso'
        bt = init(:) .* sd;
        wt = inf(p, 1);
        nz = bt ~= 0;
        wt(nz) = 1 ./ abs(bt(nz));
    case {'lasso', 'selo'}
    otherwise
        error('cmp_fit: unknown method "%s".', method);
end
[~, v0] = fg_core(zeros(n, 1), F);
g0 = -(sum(Zs(F.ev, :), 1)' - Zs' * v0) / n;          % gradient of L = l/2 at beta = 0
if strcmp(method, 'selo')
    % smallest lambda on a doubling grid at which beta = 0 solves every univariate problem
    lam_start = max(max(g0 .^ 2) / 2, 1e-12);
    for k = 1:60
        if ~any(cmp_selo_thresh(-g0, lam_start, opt.tau)), break; end
        lam_start = 2 * lam_start;
    end
else
    ok = isfinite(wt);
    if any(ok)
        lam_start = max(abs(g0(ok)) ./ wt(ok));
    else
        lam_start = 1;
    end
end
P = cmp_path(Zs, F, method, gam, wt, lam_start, opt);
out = struct('method', method, 'beta', zeros(p, 1), 'beta_ebic', zeros(p, 1), ...
             'lambda', NaN, 'lambda_ebic', NaN, 'k', 0, 'k_ebic', 0, 'lam_start', lam_start, ...
             'path', P);
if isempty(P.lambda)
    return
end
[~, k] = min(P.ic);
[~, ke] = min(P.ic + 2 * opt.xi * P.df * log(p) / n);
out.beta = P.beta(:, k) ./ sd;
out.beta_ebic = P.beta(:, ke) ./ sd;
out.lambda = P.lambda(k);
out.lambda_ebic = P.lambda(ke);
out.k = k;
out.k_ebic = ke;
end
