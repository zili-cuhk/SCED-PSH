function Table4(mode)
%TABLE4  Table 4 of the paper: the Fine-Gray model with the clinical covariates and the probes
%   selected by SCED, GSE5479 bladder cancer data (Section 4).
%
%   Data: the public files in data/GSE5479 (README.md; PREPARE_GSE5479): 300 patients, event of
%   interest progression or death from bladder cancer, competing event death from another or an
%   unknown cause; 1341 probes, standardized and penalized; age (per 10 years), male sex, stage
%   T1 (vs Ta), high grade and BCG/MMC instillation unpenalized.  SCED as in the simulations with
%   larger p (GSE5479_FIT): lambda = log(n0), block-coordinate update, (gamma, kappa) on the
%   candidate set chosen by EBIC with xi = 1.  The table gives the unpenalized Fine-Gray model on
%   the clinical covariates and the selected probes, with sandwich standard errors and Wald
%   p-values (descriptive: not adjusted for the selection); gene symbols from GSE5479_GENES.
%
%   Table4            writes output/table4_gse5479.tex and .csv
%   Table4('check')   the same code on the first 200 probes (results/check)
%
%   Computation: the main analysis (GSE5479_UNIT, unit 'gse' 1; shared with Tables S8 and S9);
%   about a minute.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'gse', 1);
f = unit_files(o, 'gse', 1);
a = load(f{1});
r = a.r;
clin = {'Age (per 10 years)', 'Male', 'Stage T1 (vs Ta)', 'High grade', 'BCG/MMC instillation'};
pr = a.probe(r.sel);
gene = gse5479_genes(pr);
lab = pr;
for k = 1:numel(pr)
    if ~isempty(gene{k}), lab{k} = sprintf('%s (%s)', pr{k}, gene{k}); end
end
q = numel(clin);
T = table([clin, pr]', [repmat({''}, 1, q), gene]', [repmat({'clinical'}, 1, q), repmat({'probe'}, 1, numel(pr))]', ...
          r.b, r.se, r.p, 'VariableNames', {'Covariate', 'Gene', 'Type', 'Estimate', 'SE', 'p_value'});
disp(T);
L = {'% Table 4. Fine-Gray model with the clinical covariates and the probes selected by SCED, GSE5479 data', ...
     sprintf('%% (n = %d; %d events of interest, %d competing events). SCED: gamma = %.3g, kappa = %.3g.', ...
             a.n, a.events(1), a.events(2), r.gamma, r.kappa), ...
     '% Sandwich standard errors; p-values are descriptive (not adjusted for the selection).', ...
     '\begin{tabular}{lrrr}', '\toprule', 'Covariate & $\hat\beta$ & SE & $p$-value \\', '\midrule', ...
     '\multicolumn{4}{l}{\textit{Clinical covariates (unpenalized)}} \\'};
names = [clin, lab];
for k = 1:numel(names)
    if k == q + 1
        L = [L, {'\addlinespace', '\multicolumn{4}{l}{\textit{Probes selected by SCED}} \\'}]; %#ok<AGROW>
    end
    L{end + 1} = sprintf('%s & %s & %.3f & %s \\\\', names{k}, num3(r.b(k)), r.se(k), pfmt(r.p(k))); %#ok<AGROW>
end
if isempty(pr)
    L = [L, {'\addlinespace', '\multicolumn{4}{l}{\textit{Probes selected by SCED: none}} \\'}];
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'table4_gse5479');
write_lines([base '.tex'], L);
writetable(T, [base '.csv']);
fprintf('written %s.tex and .csv\n', base);
end


function s = num3(x)
% three decimals, a negative number in math mode
s = sprintf('%.3f', x);
if strcmp(s, '-0.000'), s = '0.000'; end
if s(1) == '-', s = ['$-' s(2:end) '$']; end
end


function s = pfmt(p)
if p < 1e-3, s = '$<10^{-3}$'; else, s = sprintf('%.3f', p); end
end
