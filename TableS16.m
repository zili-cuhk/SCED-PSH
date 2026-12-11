function TableS16(mode)
%TABLES16  Supplementary Table S16: selection results of SCED and the seven competing methods in
%   the larger-dimensional settings (Cases A and B; rho = 0.25; censoring rate 45%; n = 300 with
%   p = 100, 200, 400 and n = 500 with p = 200, 400, 600; 200 replications): Pcorr (%), MSE, FP,
%   FN and Size, as in Tables 1-2.  Every method is applied as in Tables 1-2 (Section 3.1): SCED
%   with the tuning rule of each setting chosen on its pre-test data (RUN_MAIN_CELL) and the
%   block-coordinate schedule, as in Figure 3 and Tables S2 and S4; GSELO is fitted here by
%   coordinate descent (RUN_COMPETITORS_CELL).
%
%   TableS16            writes output/tableS16_selection_large_p.tex and .csv
%   TableS16('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED (RUN_MAIN_CELL, shared with Figure 3 and Tables S2 and S4) and the competing
%   methods (RUN_COMPETITORS_CELL, one method at a time) in cells 1-12 of PAPER_CELLS (data from
%   the PSH model), each saved in results/psh when finished and not recomputed.  The competing
%   methods take about a day on one core, most of it MIC, whose BFGS step uses finite-difference
%   gradients (2p evaluations of the likelihood for each gradient), as in its R implementation.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('large');
run_units(o, 'main', ids);
run_units(o, 'comp', ids);
C = load_cells(o.main);
methods = paper_methods();
blocks = [300 100; 300 200; 300 400; 500 200; 500 400; 500 600];
cases = 'AB';
L = {['% Table S16. Selection results for the PSH model in the larger-dimensional settings ', ...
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
            fmt_row(vals(1, :), [2 4 3 3 3]), fmt_row(vals(2, :), [2 4 3 3 3])], ' & ')); %#ok<AGROW>
        T(end + 1, :) = [{n, p, methods{mi}}, num2cell(vals(1, :)), num2cell(vals(2, :))]; %#ok<AGROW>
    end
    if ~first, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
if strcmp(L{end}, '\addlinespace'), L(end) = []; end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS16_selection_large_p');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'n', 'p', 'method', 'PcorrA', 'MSEA', 'FPA', 'FNA', 'SizeA', 'PcorrB', ...
                          'MSEB', 'FPB', 'FNB', 'SizeB'}, T);
fprintf('written %s.tex and .csv\n', base);
end
