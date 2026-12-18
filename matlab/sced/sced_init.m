function [b0, used] = sced_init(Z, F, rule, ratio, pen)
%SCED_INIT  Initial value of SCED.
%
%   [b0, used] = SCED_INIT(Z, F, rule, ratio, pen)
%     rule   'auto' (default): unpenalized PSH estimate when p <= ratio*n1 and Newton converges,
%            otherwise relaxed LASSO; 'mle', 'lasso', 'zero', 'auto_ebic', 'lasso_ebic',
%            'auto_max', 'lasso_max', or a p x 1 vector
%     used   1 unpenalized, 2 relaxed LASSO, 3 relaxed LASSO after Newton failed, 4 relaxed LASSO
%            on the largest support, 0 zero, 5 and 6 a given vector with p <= ratio*n1 and above

if nargin < 3 || isempty(rule), rule = 'auto'; end
if nargin < 4 || isempty(ratio), ratio = 1; end
p = size(Z, 2);
if nargin < 5 || isempty(pen), pen = true(p, 1); end
if isnumeric(rule)
    if numel(rule) ~= p || ~all(isfinite(rule(:)))
        error('sced_init: a numeric initial value must have p = %d finite entries.', p);
    end
    b0 = double(rule(:));
    used = 5 + (p > ratio * F.n1);
    return;
end
rule = lower(rule);
xi = [];
pick = 'ic';
if any(strcmp(rule, {'auto_ebic', 'lasso_ebic'}))
    xi = 1;
    rule = strrep(rule, '_ebic', '');
elseif any(strcmp(rule, {'auto_max', 'lasso_max'}))
    pick = 'max';
    rule = strrep(rule, '_max', '');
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
            b0 = psh_lasso(Z, F, [], [], [], [], [], [], pen, xi, pick);
            used = 3;
        end
    case 'lasso'
        b0 = psh_lasso(Z, F, [], [], [], [], [], [], pen, xi, pick);
        if strcmp(pick, 'max'), used = 4; else, used = 2; end
    case 'zero'
        b0 = zeros(p, 1);
        used = 0;
    otherwise
        error('sced_init: unknown rule "%s".', rule);
end
end
