function TableS20(mode)
%TABLES20  Supplementary Table S20: selective inference after SCED with the error-calibrated
%   screening threshold (Proposition 3 and Theorem 3; Supplementary Section S3.14), compared with
%   the default rule (Table S17), in the 32 settings of Tables 1-2 (cells 13-44 of PAPER_CELLS;
%   data from the PSH model; 200 replications).  The selective intervals condition on the selection
%   event of the KKT screening at the selected (gamma, kappa) (SI_SCED); the naive intervals are
%   W_j -/+ 1.96 SE_j with the same estimate and standard error.  Columns:
%     Signals     coverage (%) of the true coefficients of the selected signals by the naive and the
%                 selective intervals after the calibrated rule with alpha = 0.2, in the data sets
%                 whose selected model contains the true active set
%     False pos.  the selected inactive covariates in these data sets: their number over the 200
%                 data sets and the coverage (%) of the true value 0 by the selective intervals, for
%                 the default rule (as in Table S17) and the calibrated rule with alpha = 0.05 and
%                 0.2; for alpha = 0.2 also the coverage by the naive intervals and the percentage
%                 with a selective p-value below 0.05
%   Selective intervals are counted only when they were computed (SI_VALID): a limit that is
%   infinite is a failed inversion (INVERSIONCHECK); such intervals are left out of the
%   coverages, and the .csv file gives their number (failed_*).  The numbers of false
%   positives count every selected inactive covariate.
%
%   TableS20            writes output/tableS20_calibrated_inference.tex and .csv
%   TableS20('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_CALIB_CELL (shared with Table S19) and RUN_SI_CELL (shared with Tables S17
%   and S18) in the 32 settings.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'si', ids);
run_units(o, 'cal', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
L = {'% Table S20. Selective inference after SCED with the error-calibrated threshold.', ...
     '\begin{tabular}{rrrrrrrrrrrrrr}', '\toprule', ...
     [' & & & & \multicolumn{2}{c}{Signals, $0.2$} & \multicolumn{8}{c}{False positives} \\'], ...
     '\cmidrule(lr){5-6}\cmidrule(lr){7-14}', ...
     [' & & & & & & \multicolumn{2}{c}{Default} & \multicolumn{2}{c}{$0.05$} & ' ...
      '\multicolumn{4}{c}{$0.2$} \\'], ...
     '\cmidrule(lr){7-8}\cmidrule(lr){9-10}\cmidrule(lr){11-14}', ...
     ['$n$ & $p$ & $\rho$ & CR & Naive & Sel. & No. & Sel. & No. & Sel. & No. & Naive & Sel. & ' ...
      '$P<0.05$ \\'], ...
     '\midrule'};
T = cell(0, 22);
nfail = zeros(3, 2);       % rules x [signals, false positives] not computed
tot = zeros(3, 3);           % rows: default, 0.05, 0.2; columns: FP number, covered, computed
nsig = zeros(1, 2);  csig = zeros(1, 2);
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{14}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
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
                    fs = unit_files(o, 'si', id);
                    s = load(fs{1});
                    fc = unit_files(o, 'cal', id);
                    b = load(fc{1});
                    d = fp_summary(s.est, s.lo, s.hi, s.naive_lo, s.naive_hi, s.pval, s.target, ...
                                   s.contains_truth, s.act, s.in_event);
                    a1 = fp_summary(b.est(:, :, 1), b.lo(:, :, 1), b.hi(:, :, 1), b.naive_lo(:, :, 1), ...
                                    b.naive_hi(:, :, 1), b.pval(:, :, 1), b.target(:, :, 1), ...
                                    b.contains_truth(:, 1)', b.act, b.in_event(:, 1));
                    a2 = fp_summary(b.est(:, :, 2), b.lo(:, :, 2), b.hi(:, :, 2), b.naive_lo(:, :, 2), ...
                                    b.naive_hi(:, :, 2), b.pval(:, :, 2), b.target(:, :, 2), ...
                                    b.contains_truth(:, 2)', b.act, b.in_event(:, 2));
                    v = [a2.sig_naive, a2.sig_sel, d.fp_n, d.fp_sel, a1.fp_n, a1.fp_sel, a2.fp_n, ...
                         a2.fp_naive, a2.fp_sel, a2.fp_p05];
                    nfail = nfail + [d.sig_fail, d.fp_fail; a1.sig_fail, a1.fp_fail; a2.sig_fail, a2.fp_fail];
                    tot(1, :) = tot(1, :) + [d.fp_n, d.fp_cov_n, d.fp_valid_n];
                    tot(2, :) = tot(2, :) + [a1.fp_n, a1.fp_cov_n, a1.fp_valid_n];
                    tot(3, :) = tot(3, :) + [a2.fp_n, a2.fp_cov_n, a2.fp_valid_n];
                    nsig = nsig + [a1.sig_n, a2.sig_n];
                    csig = csig + [a1.sig_cov_n, a2.sig_cov_n];
                    L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', n, p, rho, round(100 * cr), ...
                        strjoin(fmt_row(v, [1 1 0 1 0 1 0 1 1 1]), ' & ')); %#ok<AGROW>
                    T(end + 1, :) = [{cases(ci), n, p, rho, round(100 * cr), id}, num2cell(v), ...
                                     {d.sig_fail, d.fp_fail, a1.sig_fail, a1.fp_fail, a2.sig_fail, ...
                                      a2.fp_fail}]; %#ok<AGROW>
                end
            end
        end
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS20_calibrated_inference');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'rho', 'cr', 'cell', 'signal_cp_naive_a20', ...
                          'signal_cp_sel_a20', 'fp_number_default', 'fp_cp_sel_default', ...
                          'fp_number_a05', 'fp_cp_sel_a05', 'fp_number_a20', 'fp_cp_naive_a20', ...
                          'fp_cp_sel_a20', 'fp_sel_p05_pct_a20', 'failed_signals_default', ...
                          'failed_fp_default', 'failed_signals_a05', 'failed_fp_a05', ...
                          'failed_signals_a20', 'failed_fp_a20'}, T);
fprintf(['written %s.tex and .csv; false positives (of them with a computed selective interval) covered ', ...
         'by it: default %d (%d) %d, alpha 0.05 %d (%d) %d, alpha 0.2 %d (%d) %d; signals covered: ', ...
         'alpha 0.05 %d of %d, alpha 0.2 %d of %d\n'], base, tot(1, 1), tot(1, 3), tot(1, 2), ...
        tot(2, 1), tot(2, 3), tot(2, 2), tot(3, 1), tot(3, 3), tot(3, 2), csig(1), nsig(1), csig(2), nsig(2));
fprintf(['intervals not computed (failed inversions), signals / false positives: default %d / %d, ', ...
         'alpha 0.05 %d / %d, alpha 0.2 %d / %d (left out of the coverages above)\n'], nfail');
end


function s = fp_summary(est, lo, hi, nlo, nhi, pval, target, contains, act, in_event)
% coverage summaries of one rule: signals and false positives in the data sets whose selected model
% contains the true active set; the coverages over the computed selective intervals (SI_VALID)
[p, N] = size(est);
sel = ~isnan(est);
isact = false(p, 1);  isact(act) = true;
cont = repmat(logical(contains(:))', p, 1);
ok = si_valid(lo, hi, in_event);
cn = nlo <= target & target <= nhi;
cs = lo <= target & target <= hi;
sig = sel & cont & repmat(isact, 1, N);
fp = sel & cont & repmat(~isact, 1, N);
sigv = sig & ok;  fpv = fp & ok;
s = struct('sig_naive', NaN, 'sig_sel', NaN, 'sig_n', sum(sigv(:)), 'sig_cov_n', sum(cs(sigv)), ...
           'fp_n', sum(fp(:)), 'fp_cov_n', sum(cs(fpv)), 'fp_valid_n', sum(fpv(:)), 'fp_naive', NaN, ...
           'fp_sel', NaN, 'fp_p05', NaN, 'sig_fail', sum(sig(:) & ~ok(:)), 'fp_fail', sum(fp(:) & ~ok(:)));
if any(sigv(:))
    s.sig_naive = 100 * mean(cn(sigv));  s.sig_sel = 100 * mean(cs(sigv));
end
if any(fpv(:))
    s.fp_naive = 100 * mean(cn(fpv));  s.fp_sel = 100 * mean(cs(fpv));  s.fp_p05 = 100 * mean(pval(fpv) < 0.05);
end
end
