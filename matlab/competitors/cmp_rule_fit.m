function B = cmp_rule_fit(Z, F, method, h, crits, sann, sub)
%CMP_RULE_FIT  A competing method with the value h of its own constant and its tuning parameter
%   chosen by each of the criteria crits, on one data set (Supplementary Section S3.11, Table
%   S15; the rules are those of TUNING_GRID).
%
%   B = CMP_RULE_FIT(Z, F, method, h, crits, sann, sub)
%     method  'LSELO', 'GSELO', 'MIC', 'SELO', 'SCAD', 'MCP', 'ALASSO' or 'LASSO'
%     h       value of the method's constant (TUNING_GRID; ignored for LASSO)
%     crits   positions of the criteria in TUNING_GRID (1-5: the EBIC with xi = 0, 0.25, 0.5,
%             0.75, 1; 6: the criterion (9))
%     sann    MIC's random stream for the simulated annealing; it is set to substream sub before
%             every MIC fit, as in RUN_COMPETITORS_CELL ([] for the other methods)
%   B : p x numel(crits), the estimates on the original scale.
%
%   Each method is fitted as in RUN_COMPETITORS_CELL with its constant set to h: SELO with tau = h,
%   SCAD with a = h, MCP with gamma = h, ALASSO with the weights 1/|init_j|^h (the initial
%   estimate as there), GSELO on the authors' theta grid and LSELO on the mu grid of CMP_LSELO,
%   each multiplied by h, from SCED's initial value (SCED_INIT), MIC with a = h n0.  The path
%   methods are fitted once, and the tuning parameter is chosen on the same path by each criterion
%   (the first minimum as in CMP_FIT; GSELO and LSELO: the last minimum as in CMP_GSELO and
%   CMP_LSELO).  MIC is fitted once for each criterion, with the lambda0 of TUNING_GRID.  With the
%   constant and the criterion of Tables 1-2 the estimate is the one of RUN_COMPETITORS_CELL.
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
        if isempty(P.lambda), return; end                 % no fit on the path: all zero (CMP_FIT)
        [~, ~, sd] = cmp_std(Z, 0);
        hl = P.ic - P.df * log(n) / n;                    % loss/2 along the path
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
                lam0 = 2 * log(F.n0);                     % criterion (9)
            elseif xi(q) == 0
                lam0 = log(F.n0);                         % MIC's own value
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
