function R = tuning_grid(method)
%TUNING_GRID  The tuning rules compared for one method: five values of its constant x six
%   criteria (LASSO: the six criteria).
%
%   R = TUNING_GRID(method)
R = struct('method', upper(char(method)), 'name', '', 'h', NaN, 'hlab', {{''}}, 'h_def', 1, ...
           'xi', [0 0.25 0.5 0.75 1 NaN], 'clab', {{}}, 'c_def', 6);
R.clab = {'BIC', 'EBIC xi = 0.25', 'EBIC xi = 0.5', 'EBIC xi = 0.75', 'EBIC xi = 1', '(9)'};
f = @(fmt, v) arrayfun(@(x) sprintf(fmt, x), v, 'UniformOutput', false);
switch R.method
    case 'SCED'
        R.name = 'kappa_max';
        R.h = [0.07 0.10 0.15 0.20 0.30];
        R.hlab = f('kappa <= %.2f', R.h);
        R.h_def = 1;
        def = sced_default_cfg();
        R.c_def = find(abs(R.xi - def.ebic_xi) < 1e-12);
        if numel(R.c_def) ~= 1
            error('tuning_grid:xi', 'The xi of SCED''s default rule (%g) is not among the criteria.', ...
                  def.ebic_xi);
        end
    case 'LSELO'
        R.name = 'mu factor';
        R.h = [0.25 0.5 1 2 4];
        R.hlab = {'mu x 1/4', 'mu x 1/2', 'mu x 1', 'mu x 2', 'mu x 4'};
        R.h_def = 3;
        R.mu0 = round(logspace(log10(26325), log10(6250), 25));
    case 'GSELO'
        R.name = 'theta factor';
        R.h = [0.25 0.5 1 2 4];
        R.hlab = {'theta x 1/4', 'theta x 1/2', 'theta x 1', 'theta x 2', 'theta x 4'};
        R.h_def = 3;
        R.theta0 = (1350:-2:900) / 10;
    case 'MIC'
        R.name = 'a/n0';
        R.h = [0.25 0.5 1 2 4];
        R.hlab = {'a = n0/4', 'a = n0/2', 'a = n0', 'a = 2 n0', 'a = 4 n0'};
        R.h_def = 3;
        R.clab = {'lambda0 = log n0', 'lambda0 = log n0 + 0.5 log p', 'lambda0 = log n0 + log p', ...
                  'lambda0 = log n0 + 1.5 log p', 'lambda0 = log n0 + 2 log p', 'lambda0 = 2 log n0'};
        R.c_def = 1;
    case 'SELO'
        R.name = 'tau';
        R.h = [0.001 0.003 0.01 0.03 0.1];
        R.hlab = f('tau = %g', R.h);
        R.h_def = 3;
    case 'SCAD'
        R.name = 'a';
        R.h = [2.5 3 3.7 5 8];
        R.hlab = f('a = %g', R.h);
        R.h_def = 3;
    case 'MCP'
        R.name = 'gamma';
        R.h = [1.01 1.5 2 2.7 3.7];
        R.hlab = f('gamma = %g', R.h);
        R.h_def = 4;
    case 'ALASSO'
        R.name = 'nu';
        R.h = [0.25 0.5 1 2 4];
        R.hlab = {'nu = 1/4', 'nu = 1/2', 'nu = 1', 'nu = 2', 'nu = 4'};
        R.h_def = 3;
    case 'LASSO'
        R.name = '';
        R.h = NaN;
        R.hlab = {''};
        R.h_def = 1;
    otherwise
        error('tuning_grid:method', 'Unknown method ''%s''.', method);
end
end
