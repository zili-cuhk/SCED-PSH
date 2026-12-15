function TableS24(mode)
%TABLES24  Supplementary Table S24: selective inference after SCED with the default rule and with
%   the KKT-calibrated threshold and curvature steps (alpha = 0.05 and 0.2; Supplementary Section
%   S3.17) in the 12 larger-dimensional settings (cells 1-12 of PAPER_CELLS; the data sets of
%   Table S23).  95% selective intervals of SI_SCED, conditional on the selection event of the
%   KKT screening at the selected (gamma, kappa), in the data sets whose selected model contains
%   the true active set.  Columns, for each rule:
%     FP No.    number of inactive covariates selected in these data sets (over the 200 data sets)
%     FP Cov.   coverage (%) of 0 by their selective intervals
%     Sig. Cov. coverage (%) of the true coefficients by the selective intervals of the selected
%               signals in the same data sets
%   Unbounded selective intervals count as covering.  The .csv file also holds the coverage of 0
%   by the naive intervals of the false positives and the number of data sets used.
%
%   TableS24            writes output/tableS24_kkt_inference.tex and .csv
%   TableS24('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_KKT_CELL in cells 1-12 (results/psh/kkt), shared with Table S23.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('large');
run_units(o, 'kkt', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
np = [300 100; 300 200; 300 400; 500 200; 500 400; 500 600];
L = {'% Table S24. Selective inference after SCED, larger dimensions.', ...
     '\begin{tabular}{rrrrrrrrrrr}', '\toprule', ...
     [' & & \multicolumn{3}{c}{Default rule} & \multicolumn{3}{c}{$\alpha=0.05$} & ' ...
      '\multicolumn{3}{c}{$\alpha=0.2$} \\'], ...
     '\cmidrule(lr){3-5}\cmidrule(lr){6-8}\cmidrule(lr){9-11}', ...
     [' & & \multicolumn{2}{c}{FP} & Sig. & \multicolumn{2}{c}{FP} & Sig. & ' ...
      '\multicolumn{2}{c}{FP} & Sig. \\'], ...
     '\cmidrule(lr){3-4}\cmidrule(lr){6-7}\cmidrule(lr){9-10}', ...
     '$n$ & $p$ & No. & Cov. & Cov. & No. & Cov. & Cov. & No. & Cov. & Cov. \\', ...
     '\midrule'};
T = cell(0, 20);
tot = zeros(3, 3);                 % rules x (false positives, covered by selective, by naive)
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{11}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
    for k = 1:size(np, 1)
        id = find_cell_id(ids, cases(ci), np(k, 1), np(k, 2));
        if isempty(id), continue; end
        f = unit_files(o, 'kkt', id);
        d = load(f{1});
        R = zeros(3, 6);           % rules x (No., Cov., Sig. cov., naive cov., covered, naive covered)
        nused = zeros(1, 3);
        [R(1, :), nused(1)] = simetrics(d.def_est, d.def_lo, d.def_hi, d.def_nlo, d.def_nhi, ...
                                        d.def_target, d.def_contains & d.def_done, d.act);
        for ia = 1:2
            [R(1 + ia, :), nused(1 + ia)] = simetrics(d.kkt_est(:, :, ia), d.kkt_lo(:, :, ia), ...
                d.kkt_hi(:, :, ia), d.kkt_nlo(:, :, ia), d.kkt_nhi(:, :, ia), d.kkt_target(:, :, ia), ...
                d.kkt_contains(:, ia) & d.kkt_done(:, ia), d.act);
        end
        tot = tot + [R(:, 1), R(:, 5), R(:, 6)];
        v = reshape(R(:, 1:3)', 1, []);
        L{end + 1} = sprintf('%d & %d & %s \\\\', np(k, 1), np(k, 2), ...
                             strjoin(fmt_row(v, repmat([0 1 1], 1, 3)), ' & ')); %#ok<AGROW>
        T(end + 1, :) = [{cases(ci), np(k, 1), np(k, 2), id}, num2cell(v), ...
                         num2cell(R(:, 4)'), num2cell(nused), {d.N}]; %#ok<AGROW>
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS24_kkt_inference');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'cell', 'fp_number_default', 'fp_cp_default', ...
                          'signal_cp_default', 'fp_number_a05', 'fp_cp_a05', 'signal_cp_a05', ...
                          'fp_number_a20', 'fp_cp_a20', 'signal_cp_a20', 'fp_cp_naive_default', ...
                          'fp_cp_naive_a05', 'fp_cp_naive_a20', 'datasets_default', 'datasets_a05', ...
                          'datasets_a20', 'N'}, T);
lab = {'default rule', 'alpha = 0.05', 'alpha = 0.2'};
fprintf('written %s.tex and .csv; false positives over the settings, with the coverage of 0:\n', base);
for k = 1:3
    fprintf('  %-13s %5d   selective %5.1f%%   naive %5.1f%%\n', lab{k}, tot(k, 1), ...
            100 * tot(k, 2) / max(tot(k, 1), 1), 100 * tot(k, 3) / max(tot(k, 1), 1));
end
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


function [m, nds] = simetrics(est, lo, hi, nlo, nhi, target, use, act)
% m = [number of false positives, % of them covering 0 (selective), % coverage of the selected
%      signals, % of the false positives covering 0 (naive), number covered (selective), number
%      covered (naive)] over the data sets in use (1 x N or N x 1 logical); nds = number of them.
p = size(est, 1);
isact = false(p, 1);
isact(act) = true;
use = reshape(logical(use), 1, []);
sel = ~isnan(est) & use;
cov = lo <= target & target <= hi;
covn = nlo <= target & target <= nhi;
fp = sel & ~isact;
sg = sel & isact;
nfp = sum(fp(:));
m = [nfp, 100 * mean(cov(fp)), 100 * mean(cov(sg)), 100 * mean(covn(fp)), sum(cov(fp)), sum(covn(fp))];
if nfp == 0
    m([2 4]) = NaN;
end
if ~any(sg(:))
    m(3) = NaN;
end
nds = sum(use);
end
