function TableS17(mode)
%TABLES17  Supplementary Table S17: selective inference after SCED (Section 2.6 and Supplementary
%   Section S3.12): naive and selective 95% confidence intervals for the coefficients of the model
%   selected by SCED with the default rule, in the 32 settings of Tables 1-2 (cells 13-44 of
%   PAPER_CELLS; data from the PSH model; 200 replications).  The selective intervals condition on
%   the selection event of the KKT screening at the selected (gamma, kappa), treated as fixed
%   (SI_SCED); the naive intervals are W_j -/+ 1.96 SE_j with the same estimate and standard error.
%   Columns:
%     Cont.       % of data sets whose selected model contains the true active set
%     Signals     coverage (%) of the true coefficients of the selected signals, naive and
%                 selective, in the data sets of Cont.; Ratio: median width of the selective
%                 interval divided by that of the naive interval
%     False pos.  the selected inactive covariates in the data sets of Cont.: Valid/total, the
%                 number with a computed selective interval over their number (over the 200
%                 data sets), the coverage (%) of the true value 0, naive and selective,
%                 and the percentage with a selective p-value below 0.05 (the naive p-value is
%                 below 0.05 whenever the naive interval excludes 0)
%     All         every selected coefficient in every data set, with the coefficient of the PSH
%                 working model with the selected covariates as the target when a signal is
%                 missed (RUN_SI_CELL); coverage (%), naive and selective
%   Selective intervals are counted only when they were computed (SI_VALID): a limit that is
%   infinite is a failed inversion (INVERSIONCHECK), and such intervals, and those of the fits
%   whose observed statistic lies outside the selection event, are left out of the coverages;
%   the .csv file gives their number (failed_*).  The number of false positives (total of
%   Valid/total; fp_number in the .csv file) counts every selected inactive covariate.
%
%   TableS17            writes output/tableS17_selective_inference.tex and .csv
%   TableS17('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_SI_CELL in the 32 settings on the fits of SCED with the default rule
%   (RUN_SCED_CELL; computed first if missing), saved in results/psh/si; about 15 minutes on
%   one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'si', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
L = {'% Table S17. Naive and selective 95% confidence intervals after selection by SCED (default rule).', ...
     '\begin{tabular}{rrrrrrrrrrrrrr}', '\toprule', ...
     ' & & & & & \multicolumn{3}{c}{Signals} & \multicolumn{4}{c}{False positives} & \multicolumn{2}{c}{All} \\', ...
     '\cmidrule(lr){6-8}\cmidrule(lr){9-12}\cmidrule(lr){13-14}', ...
     '$n$ & $p$ & $\rho$ & CR & Cont. & Naive & Sel. & Ratio & Valid/total & Naive & Sel. & $P<0.05$ & Naive & Sel. \\', ...
     '\midrule'};
T = cell(0, 24);
nfail = zeros(1, 3);
worst = [0 0];  nout = 0;  nfit = 0;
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
                    f = unit_files(o, 'si', id);
                    a = load(f{1});
                    worst = max(worst, [a.check_beta, a.check_cr]);
                    nout = nout + sum(a.done & ~a.in_event);  nfit = nfit + sum(a.done);
                    [v, nf] = si_summary(a);
                    nfail = nfail + nf;
                    s = fmt_row(v, [1 1 1 2 0 1 1 1 1 1]);
                    s{5} = sprintf('%d/%d', v(5) - nf(2), v(5));      % false positives: valid/total
                    L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', n, p, rho, round(100 * cr), ...
                        strjoin(s, ' & ')); %#ok<AGROW>
                    T(end + 1, :) = [{cases(ci), n, p, rho, round(100 * cr), id}, num2cell(v), ...
                                     {a.N, sum(a.done), sum(a.done & ~a.in_event), a.check_beta, a.check_cr}, ...
                                     num2cell(nf)]; %#ok<AGROW>
                end
            end
        end
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS17_selective_inference');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'rho', 'cr', 'cell', 'contains_pct', 'signal_cp_naive', ...
                          'signal_cp_sel', 'signal_width_ratio', 'fp_number', 'fp_cp_naive', 'fp_cp_sel', ...
                          'fp_sel_p05_pct', 'all_cp_naive', 'all_cp_sel', 'N', 'fits', ...
                          'observed_outside_event', 'check_beta', 'check_cr', 'failed_signals', ...
                          'failed_fp', 'failed_all'}, T);
fprintf(['written %s.tex and .csv; refitted vs saved estimates %.2g, censoring rates %.2g; ', ...
         'observed statistic outside the selection event in %d of %d fits; intervals not computed ', ...
         '(failed inversions): %d of the signals, %d of the false positives, %d in all\n'], base, ...
        worst(1), worst(2), nout, nfit, nfail(1), nfail(2), nfail(3));
end


function [v, nf] = si_summary(a)
% [Cont., signals CP naive, CP sel., width ratio, FP number, FP CP naive, FP CP sel.,
%  FP selective P < 0.05, all CP naive, all CP sel.] of one setting (percentages); the coverages
%  over the computed selective intervals (SI_VALID); nf = number of intervals not computed
%  [signals, false positives, all]
sel = ~isnan(a.est);
act = false(a.p, 1);  act(a.act) = true;
cont = repmat(a.contains_truth, a.p, 1);
ok = si_valid(a.lo, a.hi, a.in_event);
cn = a.naive_lo <= a.target & a.target <= a.naive_hi;
cs = a.lo <= a.target & a.target <= a.hi;
wn = a.naive_hi - a.naive_lo;
ws = a.hi - a.lo;
sig = sel & cont & repmat(act, 1, a.N);
fp = sel & cont & repmat(~act, 1, a.N);
sigv = sig & ok;  fpv = fp & ok;  selv = sel & ok;
nf = [sum(sig(:) & ~ok(:)), sum(fp(:) & ~ok(:)), sum(sel(:) & ~ok(:))];
v = nan(1, 10);
v(1) = 100 * mean(a.contains_truth(a.fitok));
if any(sigv(:))
    v(2) = 100 * mean(cn(sigv));  v(3) = 100 * mean(cs(sigv));
    v(4) = median(ws(sigv)) / median(wn(sigv));
end
v(5) = sum(fp(:));
if any(fpv(:))
    v(6) = 100 * mean(cn(fpv));  v(7) = 100 * mean(cs(fpv));  v(8) = 100 * mean(a.pval(fpv) < 0.05);
end
if any(selv(:))
    v(9) = 100 * mean(cn(selv));  v(10) = 100 * mean(cs(selv));
end
end
