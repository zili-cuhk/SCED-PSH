function selection_table(C, cs, methods, res_dir, base, ttl)
%SELECTION_TABLE  Table 1 (cs = 'A') or Table 2 (cs = 'B'): Pcorr (%), MSE, FP, FN and Size of
%   every method for n = 300, 500, (rho, p) = (0.25, 10), (0.25, 40), (0.5, 10), (0.5, 40) and
%   censoring rates 25% and 45%.  Writes base.tex (needs \usepackage{booktabs}) and base.csv;
%   ttl (optional) replaces the comment in the first line of base.tex.
blocks = [0.25 10; 0.25 40; 0.5 10; 0.5 40];
crs = [0.25 0.45];
L = {sprintf('%% Table %d. Selection results for the PSH model in Case %s.', 1 + (cs == 'B'), cs), ...
     '\begin{tabular}{llrrrrrrrrrr}', '\toprule', ...
     ' & & \multicolumn{5}{c}{Censoring rate 25\%} & \multicolumn{5}{c}{Censoring rate 45\%} \\', ...
     '\cmidrule(lr){3-7}\cmidrule(lr){8-12}', ...
     '$(\rho, p)$ & Method & Pcorr & MSE & FP & FN & Size & Pcorr & MSE & FP & FN & Size \\', ...
     '\midrule'};
if nargin >= 6 && ~isempty(ttl), L{1} = ['% ' ttl]; end
T = cell(0, 14);
for n = [300 500]
    L{end + 1} = sprintf('\\multicolumn{12}{l}{$n = %d$} \\\\', n); %#ok<AGROW>
    for b = 1:size(blocks, 1)
        rho = blocks(b, 1);  p = blocks(b, 2);
        first = true;
        for mi = 1:numel(methods)
            vals = nan(2, 5);  have = false;
            for ci = 1:2
                k = find_cell(C, cs, n, p, rho, crs(ci));
                if isempty(k), continue; end
                B = method_beta(C, k, methods{mi}, res_dir);
                if isempty(B), continue; end
                m = sel_metrics(B, C(k).a.truth, C(k).a.act, rho);
                vals(ci, :) = [m.Pcorr, m.MSE, m.FP, m.FN, m.Size];
                have = true;
            end
            if ~have, continue; end
            if first, lab = sprintf('$(%g, %d)$', rho, p); first = false; else, lab = ''; end
            L{end + 1} = sprintf('%s & %s & %s \\\\', lab, methods{mi}, strjoin([ ...
                fmt_row(vals(1, :), [2 4 3 3 3]), fmt_row(vals(2, :), [2 4 3 3 3])], ' & ')); %#ok<AGROW>
            T(end + 1, :) = [{n, rho, p, methods{mi}}, num2cell(vals(1, :)), num2cell(vals(2, :))]; %#ok<AGROW>
        end
        if ~first, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
    end
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'n', 'rho', 'p', 'method', 'Pcorr25', 'MSE25', 'FP25', 'FN25', 'Size25', ...
                          'Pcorr45', 'MSE45', 'FP45', 'FN45', 'Size45'}, T);
fprintf('written %s.tex and .csv\n', base);
end
