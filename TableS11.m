function TableS11(mode)
%TABLES11  Supplementary Table S11: selection results with data from cause-specific hazards
%   (Supplementary Section S3.7), for which the PSH model is only a working model: SCED and the
%   eight competing methods in Cases A and B with rho = 0.25 and censoring rate 45% (n = 300, 500;
%   p = 10, 40; 200 replications): Pcorr (%), MSE, FP, FN and Size, as in Tables 1-2.  The event
%   times are generated from the cause-specific hazards exp(beta_k' Z), k = 1, 2 (design 'csh' of
%   REPRO_SETUP); MSE is computed with respect to the pseudo-true PSH coefficients (PSEUDO_TRUE).
%   SCED uses its default rule (RUN_SCED_CELL; with SCED_RULE=tuned, the rule chosen for the same
%   setting on the PSH pre-test data, RUN_MAIN_CELL), not tuned to these data; the competing methods
%   are applied as in Tables 1-2.
%
%   TableS11            writes output/tableS11_selection_csh.tex and .csv
%   TableS11('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED (RUN_SCED_CELL) and the competing methods (RUN_COMPETITORS_CELL) in the 8
%   settings (cells 14, 18, 22, 26, 30, 34, 38, 42 of PAPER_CELLS), saved in results/csh; about 15
%   minutes from scratch on one core.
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
            fmt_row(vals(1, :), [2 4 3 3 3]), fmt_row(vals(2, :), [2 4 3 3 3])], ' & ')); %#ok<AGROW>
        T(end + 1, :) = [{n, p, methods{mi}}, num2cell(vals(1, :)), num2cell(vals(2, :))]; %#ok<AGROW>
    end
    if ~first, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
if strcmp(L{end}, '\addlinespace'), L(end) = []; end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS11_selection_csh');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'n', 'p', 'method', 'PcorrA', 'MSEA', 'FPA', 'FNA', 'SizeA', 'PcorrB', ...
                          'MSEB', 'FPB', 'FNB', 'SizeB'}, T);
fprintf('written %s.tex and .csv\n', base);
end
