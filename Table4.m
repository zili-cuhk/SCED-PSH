function Table4(mode)
%TABLE4  Table 4: the Fine-Gray model with the probes selected by SCED, GSE5479 data.
%
%   Table4            writes output/table4_gse5479.tex and .csv
%   Table4('check')   the same on the first 200 probes (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'gse', 1);
run_units(o, 'gsesi', 1);
f = unit_files(o, 'gse', 1);
a = load(f{1});
r = a.r;
f = unit_files(o, 'gsesi', 1);
si = load(f{1});
si = si.r;
if ~isequal(si.sel(:), r.sel(:))
    error('Table4:si', 'the selective inference refit selects other probes (%s) than the main fit (%s)', ...
          mat2str(si.sel), mat2str(r.sel));
end
fprintf('selective inference: the observed statistic satisfies the selection event: %d\n', si.in_event);
clin = {'Age (per 10 years)', 'Male', 'Stage T1 (vs Ta)', 'High grade', 'BCG/MMC instillation'};
pr = a.probe(r.sel);
gene = gse5479_genes(pr);
lab = pr;
for k = 1:numel(pr)
    if ~isempty(gene{k}), lab{k} = sprintf('%s (%s)', pr{k}, gene{k}); end
end
q = numel(clin);
T = table([clin, pr]', [repmat({''}, 1, q), gene]', [repmat({'clinical'}, 1, q), repmat({'probe'}, 1, numel(pr))]', ...
          r.b, r.se, r.p, si.lo, si.hi, si.pval, ...
          'VariableNames', {'Covariate', 'Gene', 'Type', 'Estimate', 'SE', 'p_value', 'sel_CI_lower', ...
                            'sel_CI_upper', 'sel_p_value'});
disp(T);
L = {'% Table 4. Fine-Gray model with the clinical covariates and the probes selected by SCED, GSE5479 data', ...
     sprintf('%% (n = %d; %d events of interest, %d competing events). SCED: gamma = %.3g, kappa = %.3g.', ...
             a.n, a.events(1), a.events(2), r.gamma, r.kappa), ...
     '% The screen uses the winning pair as fixed and omits the tuning search.', ...
     '\begin{tabular}{lrrrrr}', '\toprule', ...
     ' & & & & \multicolumn{2}{c}{Fixed-pair screen} \\', '\cmidrule(lr){5-6}', ...
     'Covariate & $\hat\beta$ & SE & Wald $p$ & 95\% interval & $p$-value \\', '\midrule', ...
     '\multicolumn{6}{l}{\textit{Clinical covariates (unpenalized)}} \\'};
names = [clin, lab];
for k = 1:numel(names)
    if k == q + 1
        L = [L, {'\addlinespace', '\multicolumn{6}{l}{\textit{Probes selected by SCED}} \\'}];  %#ok<AGROW>
    end
    L{end + 1} = sprintf('%s & %s & %.3f & %s & %s & %s \\\\', names{k}, num3(r.b(k)), r.se(k), pfmt(r.p(k)), ...
                         ci2(si.lo(k), si.hi(k)), pfmt(si.pval(k)));  %#ok<AGROW>
end
if isempty(pr)
    L = [L, {'\addlinespace', '\multicolumn{6}{l}{\textit{Probes selected by SCED: none}} \\'}];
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

function s = ci2(lo, hi)
% (lo, hi) with two decimals, minus signs in math mode, infinite limits as infinity
s = sprintf('(%s, %s)', lim2(lo), lim2(hi));
end

function s = lim2(x)
if isinf(x)
    if x < 0, s = '$-\infty$'; else, s = '$\infty$'; end
    return;
end
s = sprintf('%.2f', x);
if strcmp(s, '-0.00'), s = '0.00'; end
if s(1) == '-', s = ['$-' s(2:end) '$']; end
end

function s = pfmt(p)
if p < 1e-3, s = '$<10^{-3}$'; else, s = sprintf('%.3f', p); end
end
