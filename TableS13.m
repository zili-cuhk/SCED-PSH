function TableS13(mode)
%TABLES13  Supplementary Table S13: SCED with lambda = C log(n0) for C = 1/4, 1/2, 1, 2, 4, with
%   the candidate set of (gamma, kappa) rescaled to (gamma / sqrt(C), kappa / C), which keeps
%   lambda*kappa and lambda*gamma^2 (Supplementary Remark S7), and with the candidate set of the
%   paper; and SCED with the relaxed LASSO as initial value instead of the unpenalized PSH
%   estimator (Supplementary Section S3.9).  Settings of Tables 1-2 with rho = 0.25 (cells 13, 14,
%   17, 18, 21, 22, 25, 26, 29, 30, 33, 34, 37, 38, 41, 42 of PAPER_CELLS; data from the PSH model,
%   200 replications).  SCED uses its default rule (kappa <= 0.07, EBIC with xi = 1); C = 1 with
%   the candidate set and initial value of the paper is SCED with the default rule (RUN_SCED_CELL).
%
%   TableS13            writes output/tableS13_lambda_init.tex and .csv (every setting)
%   TableS13('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_LAM_CELL (9 variants) and RUN_SCED_CELL in 16 settings; about 25 minutes on
%   one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('lam');
run_units(o, 'sced', ids);
run_units(o, 'lam', ids);
C = load_cells(o.sim);
ldir = fullfile(o.sim, 'lam');
rows = {};  cs = '';  T = cell(0, 12);
for k = 1:numel(C)
    f = fullfile(ldir, [C(k).tag '_lam.mat']);
    if exist(f, 'file') ~= 2, continue; end
    rows{end + 1} = load(f); %#ok<AGROW>
    rows{end}.main = C(k).a;
    cs(end + 1) = C(k).case_; %#ok<AGROW>
end
if isempty(rows)
    error('TableS13:noFiles', 'no results (cell*_lam.mat) in %s', ldir);
end
nc = numel(rows);
Cv = rows{1}.C;  resc = rows{1}.rescaled;  init = rows{1}.init;
nv = numel(Cv);
% variants in the order of the table: C = 1, rescaled C = 1/4, 1/2, 2, 4, unchanged
% C = 1/4, 1/2, 2, 4, relaxed LASSO initial value
vlab = cell(1, nv + 1);
vlab{1} = 'C = 1';
for v = 1:nv
    if strcmp(init{v}, 'lasso')
        vlab{v + 1} = 'relaxed lasso initial value';
    elseif resc(v)
        vlab{v + 1} = sprintf('C = %g, rescaled', Cv(v));
    else
        vlab{v + 1} = sprintf('C = %g, unchanged', Cv(v));
    end
end
PC = nan(nc, nv + 1);  FP = PC;  FN = PC;  MSE = PC;  CONV = PC;
for k = 1:nc
    a = rows{k};
    for v = 0:nv
        if v == 0
            B = a.main.beta_hat;  cv = mean(a.main.converged);
        else
            B = a.beta(:, :, v);  cv = mean(a.converged(:, v));
        end
        s = sel_metrics(B, a.truth, a.act, a.rho);
        PC(k, v + 1) = s.Pcorr;  FP(k, v + 1) = s.FP;  FN(k, v + 1) = s.FN;
        MSE(k, v + 1) = s.MSE;  CONV(k, v + 1) = 100 * cv;
        T(end + 1, :) = {a.cell, a.case_, a.n, a.p, a.rho, round(100 * a.target_cr), vlab{v + 1}, ...
                         s.Pcorr, s.FP, s.FN, s.MSE, 100 * cv}; %#ok<AGROW>
    end
end
base = fullfile(o.out, 'tableS13_lambda_init');
write_csv([base '.csv'], {'cell', 'Case', 'n', 'p', 'rho', 'censoring', 'variant', 'Pcorr', 'FP', ...
                          'FN', 'MSE', 'converged'}, T);

avg = @(X, r, v) mean(X(r, v), 'omitnan');
L = {'% Table S13. SCED with lambda = C log(n0): candidate set of (gamma, kappa) rescaled to', ...
     '% (gamma/sqrt(C), kappa/C) or unchanged; and with the relaxed LASSO as initial value.', ...
     sprintf('%% Averages over the settings of Tables 1-2 with rho = 0.25 (%d settings).', nc), ...
     '\begin{tabular}{llrrrrrrrrr}', '\toprule', ...
     ' & & \multicolumn{4}{c}{Case A} & \multicolumn{4}{c}{Case B} & \\', ...
     '\cmidrule(lr){3-6}\cmidrule(lr){7-10}', ...
     '$C$ & Candidate set & Pcorr & FP & FN & MSE & Pcorr & FP & FN & MSE & Conv. (\%) \\', ...
     '\midrule'};
order = [1, 1 + find(resc(1:nv) & Cv < 1), 1 + find(resc(1:nv) & Cv > 1), ...
         1 + find(~resc(1:nv) & Cv < 1 & ~strcmp(init, 'lasso')), ...
         1 + find(~resc(1:nv) & Cv > 1 & ~strcmp(init, 'lasso')), 1 + find(strcmp(init, 'lasso'))];
for v = order
    if v == 1
        c1 = '1';  c2 = 'unchanged';
    elseif strcmp(init{v - 1}, 'lasso')
        c1 = '1';  c2 = 'unchanged, relaxed lasso start';
    else
        c1 = rat_tex(Cv(v - 1));
        if resc(v - 1), c2 = 'rescaled'; else, c2 = 'unchanged'; end
    end
    x = [];
    for c = 'AB'
        r = (cs == c);
        x = [x, avg(PC, r, v), avg(FP, r, v), avg(FN, r, v), avg(MSE, r, v)]; %#ok<AGROW>
    end
    x = [x, mean(CONV(:, v), 'omitnan')]; %#ok<AGROW>
    L{end + 1} = sprintf('%s & %s & %s \\\\', c1, c2, strjoin(fmt_row(x, [1 3 3 4 1 3 3 4 1]), ' & ')); %#ok<AGROW>
    if v == 1 || v == order(5) || v == order(9), L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines([base '.tex'], L);
fprintf('written %s.tex and .csv\n', base);
end


function s = rat_tex(c)
if c < 1, s = sprintf('$1/%g$', 1 / c); else, s = sprintf('%g', c); end
end
