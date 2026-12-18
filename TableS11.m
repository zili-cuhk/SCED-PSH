function TableS11(mode)
%TABLES11  Supplementary Table S11: selection results with data from cause-specific hazards.
%
%   TableS11            writes output/tableS11_selection_csh.tex and .csv
%   TableS11('check')   the same on 2 replications of a few settings (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode, 'csh');
ids = paper_cell_ids('csh');
run_units(o, 'main', ids);
run_units(o, 'comp', ids);
C = load_cells(o.main);
methods = paper_methods();
blocks = [300 10; 300 40; 500 10; 500 40];
cases = 'AB';
L = {['% Table S11. Selection results with data from cause-specific hazards ', ...
      '(rho = 0.25, censoring rate 45%).'], ...
     '\begin{tabular}{llrrrrrrrrrr}', '\toprule', ...
     ' & & \multicolumn{5}{c}{Case A} & \multicolumn{5}{c}{Case B} \\', ...
     '\cmidrule(lr){3-7}\cmidrule(lr){8-12}', ...
     '$(n, p)$ & Method & Pcorr & MSE & FP & FN & Size & Pcorr & MSE & FP & FN & Size \\', ...
     '\midrule'};
T = cell(0, 13);
for b = 1:size(blocks, 1)
    n = blocks(b, 1);  p = blocks(b, 2);
    first = true;
    for mi = 1:numel(methods)
        vals = nan(2, 5);  have = false;
        for ci = 1:2
            k = find_cell(C, cases(ci), n, p, 0.25, 0.45);
            if isempty(k), continue; end
            B = method_beta(C, k, methods{mi}, o.sim);
            if isempty(B), continue; end
            m = sel_metrics(B, C(k).a.truth, C(k).a.act, 0.25);
            vals(ci, :) = [m.Pcorr, m.MSE, m.FP, m.FN, m.Size];
            have = true;
        end
        if ~have, continue; end
        if first, lab = sprintf('$(%d, %d)$', n, p); first = false; else, lab = ''; end
        L{end + 1} = sprintf('%s & %s & %s \\\\', lab, methods{mi}, strjoin([ ...
            fmt_row(vals(1, :), [2 4 3 3 3]), fmt_row(vals(2, :), [2 4 3 3 3])], ' & '));  %#ok<AGROW>
        T(end + 1, :) = [{n, p, methods{mi}}, num2cell(vals(1, :)), num2cell(vals(2, :))];  %#ok<AGROW>
    end
    if ~first, L{end + 1} = '\addlinespace'; end  %#ok<AGROW>
end
if strcmp(L{end}, '\addlinespace'), L(end) = []; end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS11_selection_csh');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'n', 'p', 'method', 'PcorrA', 'MSEA', 'FPA', 'FNA', 'SizeA', 'PcorrB', ...
                          'MSEB', 'FPB', 'FNB', 'SizeB'}, T);
fprintf('written %s.tex and .csv\n', base);
end
