function out = cmp_fit(Z, F, method, init, opt)
%CMP_FIT  LASSO, ALASSO, SCAD, MCP, SELO, GSELO or LSELO for the PSH model by coordinate descent
%   along a lambda path, as in crrp (Fu, Parikh and Zhou, 2017); lambda chosen by SCED_IC.
%
%   out = CMP_FIT(Z, F, method)            'lasso', 'scad', 'mcp', 'selo', 'gselo' or 'lselo'
%   out = CMP_FIT(Z, F, 'alasso', init)    init: initial estimate on the original scale
%   out = CMP_FIT(..., opt)
%     out.beta, out.beta_ebic   estimates on the original scale (criterion (9), EBIC xi = 0.5)
[n, p] = size(Z);
if nargin < 4, init = []; end
if nargin < 5, opt = struct(); end
def = struct('nlam', 50, 'ratio', 1e-3, 'eps', 1e-3, 'max_iter', 1000, 'tau', 0.01, ...
             'scad_a', 3.7, 'mcp_gamma', 2.7, 'gselo_tau', 0.01, 'lselo_tau', 0.01, ...
             'alasso_nu', 1, 'thr', 1e-5, ...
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
        if opt.alasso_nu == 1
            wt(nz) = 1 ./ abs(bt(nz));
        else
            wt(nz) = abs(bt(nz)) .^ (-opt.alasso_nu);
        end
    case 'gselo'
        gam = 2 * log(2) / opt.gselo_tau ^ 2;
    case 'lselo'
        gam = 2 / opt.lselo_tau ^ 2;
    case {'lasso', 'selo'}
    otherwise
        error('cmp_fit: unknown method "%s".', method);
end
[~, v0] = fg_core(zeros(n, 1), F);
g0 = -(sum(Zs(F.ev, :), 1)' - Zs' * v0) / n;
if strcmp(method, 'selo')
    lam_start = max(max(g0 .^ 2) / 2, 1e-12);
    for k = 1:60
        if ~any(cmp_selo_thresh(-g0, lam_start, opt.tau)), break; end
        lam_start = 2 * lam_start;
    end
elseif strcmp(method, 'gselo')
    lam_start = max(max(g0 .^ 2) / 2, 1e-12);
    for k = 1:60
        if ~any(cmp_gselo_thresh(-g0, lam_start, gam)), break; end
        lam_start = 2 * lam_start;
    end
elseif strcmp(method, 'lselo')
    lam_start = max(max(g0 .^ 2) / 2, 1e-12);
    for k = 1:60
        if ~any(cmp_lselo_thresh(-g0, lam_start, gam)), break; end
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
