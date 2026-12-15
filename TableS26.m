function TableS26(mode)
%TABLES26  Supplementary Table S26: explicit ranges of gamma and kappa (Section 2.8 and
%   Proposition 5; Supplementary Section S3.18) in the 32 settings of Tables 1-2 (cells 13-44 of
%   PAPER_CELLS; data from the PSH model; the same 200 data sets as Tables 1-2 and S25).  For the
%   true active set S, SCED_CERTIFY computes from the unpenalized refit on S the window of kappa
%   for every gamma of the candidate set (common step t >= t0 = 1; for the KKT-calibrated rule,
%   curvature steps) and the largest gamma with condition (W1); for kappa in the window the SCED
%   estimate on S is a strict local minimizer of (7) and a fixed point of the update (8).  Columns
%   (CERT_ROW):
%     kappa_L, kappa_U   medians of the ends of the window at gamma = 5e-4
%     Window             % of data sets in which this window is not empty
%     10^3 gbar          median of the largest gamma with (W1), times 1000
%     Grid               % of data sets in which some pair of the candidate set is in its window
%     In, Pcorr          % of data sets in which the pair chosen by the rule is in its window, and
%                        in which the rule selected exactly S: the default rule, and the
%                        KKT-calibrated rule with alpha = 0.05 and curvature steps
%   output/tableS26_ranges_main_totals.csv holds the averages, smallest and largest values over the
%   settings, and tableS26_ranges_main_pooled.csv, pooled over the settings, the numbers of data
%   sets in which the chosen pair is (not) in its window and in which the rule selected S.
%
%   TableS26            writes output/tableS26_ranges_main.tex, .csv, _totals.csv and _pooled.csv
%   TableS26('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_CERT_CELL in cells 13-44 (results/psh/cert; a few minutes on one core), on the
%   data sets of SCED with the default rule (RUN_SCED_CELL) and of the KKT-calibrated rule
%   (RUN_KKT_CELL), computed first if missing.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'cert', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
L = {'% Table S26. Explicit ranges of gamma and kappa (Proposition 5) in the settings of Tables 1-2.', ...
     '\begin{tabular}{rrrrrrrrrrrrr}', '\toprule', ...
     [' & & & & \multicolumn{4}{c}{Window of $\kappa$ and largest $\gamma$} & & ' ...
      '\multicolumn{2}{c}{Default rule} & \multicolumn{2}{c}{KKT, $\alpha=0.05$} \\'], ...
     '\cmidrule(lr){5-8}\cmidrule(lr){10-11}\cmidrule(lr){12-13}', ...
     ['$n$ & $p$ & $\rho$ & CR & $\kappa_L$ & $\kappa_U$ & Window & $10^3\bar\gamma$ & Grid & ' ...
      'In & Pcorr & In & Pcorr \\'], ...
     '\midrule'};
T = cell(0, 17);
acc = zeros(0, 9);
X = zeros(1, 8);
worst = 0;
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{13}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
    for n = [300 500]
        for p = [10 40]
            for rho = [0.25 0.5]
                for cr = [0.25 0.45]
                    id = find_main_cell(ids, cases(ci), n, p, rho, cr);
                    if isempty(id), continue; end
                    f = unit_files(o, 'cert', id);
                    d = load(f{1});
                    worst = max(worst, d.check_cr);
                    [v, x] = cert_row(d);
                    acc(end + 1, :) = v; %#ok<AGROW>
                    X = X + x;
                    L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', n, p, rho, round(100 * cr), ...
                        strjoin(fmt_row(v, [3 3 1 2 1 1 1 1 1]), ' & ')); %#ok<AGROW>
                    T(end + 1, :) = [{cases(ci), n, p, rho, round(100 * cr), id}, num2cell(v), ...
                                     {d.N, d.check_cr}]; %#ok<AGROW>
                end
            end
        end
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS26_ranges_main');
write_lines([base '.tex'], L);
hdr = {'case', 'n', 'p', 'rho', 'cr', 'cell', 'kappa_L', 'kappa_U', 'window', 'gbar_x1000', 'grid', ...
       'default_in', 'default_pcorr', 'kkt_in', 'kkt_pcorr', 'N', 'check_cr'};
write_csv([base '.csv'], hdr, T);
cert_totals(base, acc, X);
fprintf('written %s.tex, .csv, _totals.csv and _pooled.csv; censoring rates vs the default fits %.2g\n', ...
        base, worst);
end


function id = find_main_cell(ids, cs, n, p, rho, cr)
id = [];
for k = ids
    c = paper_cells(k);
    if c.case_ == cs && c.n == n && c.p == p && abs(c.rho - rho) < 1e-9 && abs(c.cr - cr) < 1e-9
        id = k;
    end
end
end
