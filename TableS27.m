function TableS27(mode)
%TABLES27  Supplementary Table S27: explicit ranges of gamma and kappa (Section 2.8 and
%   Proposition 5; Supplementary Section S3.18) in the 12 larger-dimensional settings (cells 1-12
%   of PAPER_CELLS: n = 300 with p = 100, 200, 400 and n = 500 with p = 200, 400, 600; rho = 0.25,
%   45% censoring; data from the PSH model; the same 200 data sets as Figure 3 and Tables S16 and
%   S23).  The columns are those of Table S26 (CERT_ROW).
%   output/tableS27_ranges_large_totals.csv and _pooled.csv summarize the table as for Table S26.
%
%   TableS27            writes output/tableS27_ranges_large.tex, .csv, _totals.csv and _pooled.csv
%   TableS27('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_CERT_CELL in cells 1-12 (results/psh/cert; a few minutes on one core), on the
%   data sets of SCED with the default rule (RUN_SCED_CELL) and of the KKT-calibrated rule
%   (RUN_KKT_CELL), computed first if missing.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('large');
run_units(o, 'cert', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
np = [300 100; 300 200; 300 400; 500 200; 500 400; 500 600];
L = {'% Table S27. Explicit ranges of gamma and kappa (Proposition 5), larger dimensions.', ...
     '\begin{tabular}{rrrrrrrrrrr}', '\toprule', ...
     [' & & \multicolumn{4}{c}{Window of $\kappa$ and largest $\gamma$} & & ' ...
      '\multicolumn{2}{c}{Default rule} & \multicolumn{2}{c}{KKT, $\alpha=0.05$} \\'], ...
     '\cmidrule(lr){3-6}\cmidrule(lr){8-9}\cmidrule(lr){10-11}', ...
     ['$n$ & $p$ & $\kappa_L$ & $\kappa_U$ & Window & $10^3\bar\gamma$ & Grid & ' ...
      'In & Pcorr & In & Pcorr \\'], ...
     '\midrule'};
T = cell(0, 15);
acc = zeros(0, 9);
X = zeros(1, 8);
worst = 0;
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{11}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
    for k = 1:size(np, 1)
        id = find_cell_id(ids, cases(ci), np(k, 1), np(k, 2));
        if isempty(id), continue; end
        f = unit_files(o, 'cert', id);
        d = load(f{1});
        worst = max(worst, d.check_cr);
        [v, x] = cert_row(d);
        acc(end + 1, :) = v; %#ok<AGROW>
        X = X + x;
        L{end + 1} = sprintf('%d & %d & %s \\\\', np(k, 1), np(k, 2), ...
                             strjoin(fmt_row(v, [3 3 1 2 1 1 1 1 1]), ' & ')); %#ok<AGROW>
        T(end + 1, :) = [{cases(ci), np(k, 1), np(k, 2), id}, num2cell(v), {d.N, d.check_cr}]; %#ok<AGROW>
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS27_ranges_large');
write_lines([base '.tex'], L);
hdr = {'case', 'n', 'p', 'cell', 'kappa_L', 'kappa_U', 'window', 'gbar_x1000', 'grid', ...
       'default_in', 'default_pcorr', 'kkt_in', 'kkt_pcorr', 'N', 'check_cr'};
write_csv([base '.csv'], hdr, T);
cert_totals(base, acc, X);
fprintf('written %s.tex, .csv, _totals.csv and _pooled.csv; censoring rates vs the default fits %.2g\n', ...
        base, worst);
end


function id = find_cell_id(ids, cs, n, p)
id = [];
for k = ids
    c = paper_cells(k);
    if c.case_ == cs && c.n == n && c.p == p
        id = k;
    end
end
end
