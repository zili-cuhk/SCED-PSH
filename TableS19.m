function TableS19(mode)
%TABLES19  Supplementary Table S19: why the BIC overfits (Supplementary Section S3.14).  In the 32
%   settings of Tables 1-2 (cells 13-44 of PAPER_CELLS; data from the PSH model): the design
%   effects lambda_j of the Fine-Gray score of the inactive covariates given the true model (their
%   mean and largest value), the probability that adding one inactive covariate to the true model
%   lowers the criterion (9), the BIC and the EBIC with xi = 1, P(max_j lambda_j chi^2_1 > c) with
%   the correlation of the scores taken into account (RUN_DEFF_CELL), and the percentage of data
%   sets in which SCED, tuned on its 20-point candidate set by that criterion, selects a model
%   that strictly contains the true one (FN = 0, FP > 0; the runs of Table S12).
%
%   TableS19            writes output/tableS19_design_effect.tex and .csv
%   TableS19('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_DEFF_CELL in the 32 settings (one large sample each; a few minutes), and
%   RUN_CRIT_CELL (Table S12), computed first if missing.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'deff', ids);
run_units(o, 'crit', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
L = {'% Table S19. Design effects of the score of the inactive covariates and overfitting by three criteria (SCED).', ...
     '\begin{tabular}{rrrrrrrrrrrr}', '\toprule', ...
     ' & & & & \multicolumn{2}{c}{$\lambda_j$} & \multicolumn{3}{c}{Predicted} & \multicolumn{3}{c}{Observed} \\', ...
     '\cmidrule(lr){5-6}\cmidrule(lr){7-9}\cmidrule(lr){10-12}', ...
     '$n$ & $p$ & $\rho$ & CR & Mean & Max & (9) & BIC & EBIC & (9) & BIC & EBIC \\', ...
     '\midrule'};
T = cell(0, 14);
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{12}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
    for n = [300 500]
        for p = [10 40]
            for rho = [0.25 0.5]
                for cr = [0.25 0.45]
                    id = [];
                    for k = ids
                        c = paper_cells(k);
                        if c.case_ == cases(ci) && c.n == n && c.p == p && abs(c.rho - rho) < 1e-9 && abs(c.cr - cr) < 1e-9
                            id = k;
                        end
                    end
                    if isempty(id), continue; end
                    f = unit_files(o, 'deff', id);
                    d = load(f{1});
                    f = unit_files(o, 'crit', id);
                    r = load(f{1});
                    m = find(strcmp(r.methods, 'SCED'), 1);
                    obs = nan(1, 3);
                    for q = 1:3
                        crit_q = find(strcmp(r.crit, d.crit{q}), 1);
                        nz = r.beta(:, :, m, crit_q) ~= 0;
                        act = false(size(nz, 1), 1);  act(r.act) = true;
                        over = all(nz(act, :), 1) & any(nz(~act, :), 1);
                        obs(q) = 100 * mean(over);
                    end
                    v = [mean(d.lambda), max(d.lambda), 100 * d.pred, obs];
                    L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', n, p, rho, round(100 * cr), ...
                        strjoin(fmt_row(v, [2 2 1 1 1 1 1 1]), ' & ')); %#ok<AGROW>
                    T(end + 1, :) = [{cases(ci), n, p, rho, round(100 * cr), id}, num2cell(v)]; %#ok<AGROW>
                end
            end
        end
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS19_design_effect');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'rho', 'cr', 'cell', 'lambda_mean', 'lambda_max', ...
                          'pred_ic9_pct', 'pred_bic_pct', 'pred_ebic_pct', 'obs_ic9_pct', ...
                          'obs_bic_pct', 'obs_ebic_pct'}, T);
fprintf('written %s.tex and .csv\n', base);
end
