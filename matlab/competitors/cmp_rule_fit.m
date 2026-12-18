function B = cmp_rule_fit(Z, F, method, h, crits, sann, sub)
%CMP_RULE_FIT  A competing method with the value h of its constant and its tuning parameter chosen
%   by each criterion of crits (TUNING_GRID), on one data set.
%
%   B = CMP_RULE_FIT(Z, F, method, h, crits, sann, sub)    B: p x numel(crits)
[n, p] = size(Z);
R = tuning_grid(method);
crits = crits(:)';
K = numel(crits);
xi = R.xi(crits);
B = zeros(p, K);
switch R.method
    case {'LASSO', 'SCAD', 'MCP', 'SELO', 'ALASSO'}
        opt = struct();
        init = [];
        switch R.method
            case 'SCAD', opt.scad_a = h;
            case 'MCP', opt.mcp_gamma = h;
            case 'SELO', opt.tau = h;
            case 'ALASSO'
                opt.alasso_nu = h;
                init = alasso_init(Z, F);
        end
        o = cmp_fit(Z, F, lower(R.method), init, opt);
        P = o.path;
        if isempty(P.lambda), return; end
        [~, ~, sd] = cmp_std(Z, 0);
        hl = P.ic - P.df * log(n) / n;
        for q = 1:K
            [~, k] = min(crit_values(P.ic, hl, P.df, xi(q), n, p));
            B(:, q) = P.beta(:, k) ./ sd;
        end
    case 'GSELO'
        cfg = sced_default_cfg();
        b0 = sced_init(Z, F, 'auto', cfg.init_ratio);
        og = cmp_gselo(Z, F, b0, struct('theta', h * R.theta0));
        dfg = sum(og.path.beta ~= 0, 1);
        hl = og.path.bic - dfg * log(n) / n;
        for q = 1:K
            v = crit_values(og.path.bic, hl, dfg, xi(q), n, p);
            k = find(v == min(v), 1, 'last');
            B(:, q) = og.path.beta(:, k);
        end
    case 'LSELO'
        cfg = sced_default_cfg();
        b0 = sced_init(Z, F, 'auto', cfg.init_ratio);
        ol = cmp_lselo(Z, F, b0, struct('mu', h * R.mu0));
        dfl = sum(ol.path.beta ~= 0, 1);
        hl = ol.path.bic - dfl * log(n) / n;
        for q = 1:K
            v = crit_values(ol.path.bic, hl, dfl, xi(q), n, p);
            k = find(v == min(v), 1, 'last');
            B(:, q) = ol.path.beta(:, k);
        end
    case 'MIC'
        for q = 1:K
            if isnan(xi(q))
                lam0 = 2 * log(F.n0);
            elseif xi(q) == 0
                lam0 = log(F.n0);
            else
                lam0 = log(F.n0) + 2 * xi(q) * log(p);
            end
            if ~isempty(sann), sann.Substream = sub; end
            o = cmp_mic(Z, F, sann, struct('a_mult', h, 'lam0', lam0));
            B(:, q) = o.beta;
        end
    otherwise
        error('cmp_rule_fit:method', 'SCED is tuned by TUNED_RULES and RUN_TUNED_CELL.');
end
end

function v = crit_values(ic9, hl, df, xi, n, p)
% the criterion along a path: (9) itself (xi = NaN) or the EBIC with xi, from loss/2 = hl
if isnan(xi)
    v = ic9;
else
    v = hl + df .* (log(n) + 2 * xi * log(p)) / (2 * n);
end
end

function b0 = alasso_init(Z, F)
% the initial estimate of the adaptive LASSO in RUN_COMPETITORS_CELL
p = size(Z, 2);
b0 = [];
if p < F.n1
    b0 = psh_newton(Z, F);
    if any(~isfinite(b0)) || max(abs(b0)) > 20, b0 = []; end
end
if isempty(b0)
    ol = cmp_fit(Z, F, 'lasso');
    b0 = ol.beta;
end
end
