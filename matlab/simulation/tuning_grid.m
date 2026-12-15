function R = tuning_grid(method)
%TUNING_GRID  The tuning rules compared for one method in each simulation setting on the
%   pre-test data of that setting (SCED: the rule of the main results, RUN_MAIN_CELL; every method:
%   Supplementary Section S3.11, Table S15).  The same principle is used for every method: a rule
%   combines a value of the method's own fixed constant (five values, one of them the value of its
%   own rule) with one of six criteria for the method's tuning parameter.  LASSO has no such
%   constant (6 rules); every other method has 5 x 6 = 30 rules.
%
%   R = TUNING_GRID(method)    method: 'SCED', 'LSELO', 'GSELO', 'MIC', 'SELO', 'SCAD', 'MCP',
%                              'ALASSO' or 'LASSO'
%
%   The constant (values R.h; * = the own rule: Section 3.1, for SCED the default rule):
%     SCED    upper limit of kappa in the candidate set, which is gamma (the 4 values of the
%             paper) x the values of PRETEST_KAPPA_GRID up to the limit: 0.07*, 0.10, 0.15,
%             0.20, 0.30
%     LSELO   factor applied to the mu grid of CMP_LSELO (26325, ..., 6250): 1/4, 1/2, 1*, 2, 4
%     GSELO   factor applied to the authors' theta grid (135, 134.8, ..., 90): 1/4, 1/2, 1*, 2, 4
%     MIC     a / n0, the sharpness of the approximation of the L0 norm: 1/4, 1/2, 1*, 2, 4
%     SELO    tau: 0.001, 0.003, 0.01*, 0.03, 0.1
%     SCAD    a: 2.5, 3, 3.7*, 5, 8
%     MCP     gamma: 1.01, 1.5, 2, 2.7*, 3.7
%     ALASSO  exponent nu of the weights 1/|beta_init_j|^nu: 1/4, 1/2, 1*, 2, 4
%     LASSO   none
%   The criteria (R.xi), on the scale of eq. (9), with loss = -2 l_n/n and df the number of
%   nonzero coefficients:
%     EBIC with xi = 0 (the BIC), 0.25, 0.5, 0.75, 1:   loss/2 + df {log(n) + 2 xi log(p)}/(2n)
%     criterion (9) (R.xi = NaN):                       loss/2 + df log(n)/n
%   SCED's default rule uses the EBIC with xi = 1; the rule of LSELO, GSELO, SELO, SCAD, MCP, ALASSO
%   and LASSO in Section 3.1 uses (9).  MIC has no tuning parameter; for MIC the six criteria set its penalty per
%   selected covariate on the scale of -2 l_n: lambda0 = log(n0) + 2 xi log(p) for the EBIC with
%   xi (xi = 0: lambda0 = log(n0), MIC's own value) and lambda0 = 2 log(n0) for (9), with n0 the
%   number of uncensored subjects as in MIC's own lambda0.
%
%   R fields: method, name (of the constant), h (1 x H values), hlab (1 x H labels), h_def
%   (position of the value of the own rule), xi (1 x 6), clab (1 x 6 labels of the criteria),
%   c_def (position of the criterion of the own rule); GSELO also theta0 (the authors' grid),
%   LSELO also mu0 (the grid of CMP_LSELO).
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
        R.c_def = 5;
    case 'LSELO'
        R.name = 'mu factor';
        R.h = [0.25 0.5 1 2 4];
        R.hlab = {'mu x 1/4', 'mu x 1/2', 'mu x 1', 'mu x 2', 'mu x 4'};
        R.h_def = 3;
        R.mu0 = round(logspace(log10(26325), log10(6250), 25));   % the grid of CMP_LSELO
    case 'GSELO'
        R.name = 'theta factor';
        R.h = [0.25 0.5 1 2 4];
        R.hlab = {'theta x 1/4', 'theta x 1/2', 'theta x 1', 'theta x 2', 'theta x 4'};
        R.h_def = 3;
        R.theta0 = (1350:-2:900) / 10;            % the grid of CMP_GSELO (the authors' code)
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
