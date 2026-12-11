function [b0, used] = sced_init(Z, F, rule, ratio, pen)
%SCED_INIT  Initial value of SCED, computed from the analysis data alone.
%
%   [b0, used] = SCED_INIT(Z, F, rule, ratio)
%   [b0, used] = SCED_INIT(Z, F, rule, ratio, pen)
%     rule  : 'auto' (default): the unpenalized PSH estimate (PSH_NEWTON) when p <= ratio * n1
%             and its Newton iteration converges, otherwise the relaxed LASSO estimate
%             (PSH_LASSO); 'mle', 'lasso' or 'zero' force one choice; 'auto_ebic' and
%             'lasso_ebic' are 'auto' and 'lasso' with the support of the relaxed LASSO chosen
%             by the EBIC with xi = 1 instead of the BIC (PSH_LASSO)
%     ratio : switch point of 'auto' (default 1; n1 = number of cause-1 events)
%     pen   : p x 1 logical, false for unpenalized covariates (passed to PSH_LASSO; default
%             all true)
%     used  : 1 = unpenalized PSH estimate, 2 = relaxed LASSO, 3 = relaxed LASSO because the
%             Newton iteration for the unpenalized estimate did not converge, 0 = zero vector
%   As in Section 2.4 of the paper: the unpenalized PSH estimator when it is available (p <= n1
%   and the Newton iteration converges), otherwise a stable alternative (relaxed LASSO).

if nargin < 3 || isempty(rule), rule = 'auto'; end
if nargin < 4 || isempty(ratio), ratio = 1; end
p = size(Z, 2);
if nargin < 5 || isempty(pen), pen = true(p, 1); end
rule = lower(rule);
xi = [];
if any(strcmp(rule, {'auto_ebic', 'lasso_ebic'}))
    xi = 1;
    rule = strrep(rule, '_ebic', '');
end
if strcmp(rule, 'auto')
    if p <= ratio * F.n1, rule = 'mle'; else, rule = 'lasso'; end
end
switch rule
    case 'mle'
        b0 = psh_newton(Z, F);
        used = 1;
        ok = all(isfinite(b0));
        if ok
            [~, g] = fg_loss_grad(b0, Z, F);
            ok = all(isfinite(g)) && max(abs(g)) <= 1e-6;
        end
        if ~ok
            b0 = psh_lasso(Z, F, [], [], [], [], [], [], pen, xi);
            used = 3;
        end
    case 'lasso'
        b0 = psh_lasso(Z, F, [], [], [], [], [], [], pen, xi);
        used = 2;
    case 'zero'
        b0 = zeros(p, 1);
        used = 0;
    otherwise
        error('sced_init: unknown rule "%s".', rule);
end
end
