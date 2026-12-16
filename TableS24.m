function TableS24(mode)
%TABLES24  Supplementary Table S24: SCED with the KKT-calibrated threshold and curvature steps
%   (Section 2.7 and Proposition 4; Supplementary Section S3.16) in the 32 settings of Tables 1-2
%   (cells 13-44 of PAPER_CELLS; data from the PSH model; the same 200 data sets and initial values
%   as Tables 1-2 and S19), at alpha = 0.05 and 0.2.  Columns:
%     No FP     % of data sets without a false positive
%     Pcorr     % of data sets in which exactly the true active set is selected
%     FN        average number of missed signals
%     FP Cov.   coverage (%) of 0 by the selective intervals of the false positives, in the data sets
%               whose selected model contains the true active set
%   The rows match those of Table S19 (the threshold of Proposition 3 and the default rule on the
%   same data sets).  The .csv file also holds Oracle, the % of data sets in which the refit on the
%   true active set meets every zero condition at the threshold (Proposition 4).
%   output/tableS24_kkt_main_totals.csv holds the averages over the settings of
%   No FP and Pcorr for both thresholds and the numbers of false positives with the coverage of 0
%   by their selective intervals for the default rule and both thresholds.  Selective intervals
%   are counted only when they were computed (SI_VALID): a limit that is infinite is a failed
%   inversion (INVERSIONCHECK); such intervals are left out of the coverages, and the totals file
%   gives their number (fp_failed).
%
%   TableS24            writes output/tableS24_kkt_main.tex and .csv, and tableS24_kkt_main_totals.csv
%   TableS24('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_KKT_CELL in cells 13-44 (results/psh/kkt; about an hour on one core) and
%   RUN_CALIB_CELL (shared with Tables S19 and S20).
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'kkt', ids);
run_units(o, 'cal', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
L = {'% Table S24. SCED with the KKT-calibrated threshold in the settings of Tables 1-2.', ...
     '\begin{tabular}{rrrrrrrrrrrr}', '\toprule', ...
     [' & & & & \multicolumn{2}{c}{No FP} & \multicolumn{2}{c}{Pcorr} & ' ...
      '\multicolumn{2}{c}{FN} & \multicolumn{2}{c}{FP Cov.} \\'], ...
     '\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}\cmidrule(lr){11-12}', ...
     ['$n$ & $p$ & $\rho$ & CR & $0.05$ & $0.2$ & $0.05$ & $0.2$ & $0.05$ & $0.2$ & $0.05$ & $0.2$ \\'], ...
     '\midrule'};
T = cell(0, 22);
acc = zeros(0, 8);                 % per setting: No FP and Pcorr (KKT 0.05, 0.2; Prop. 3 0.05, 0.2)
fpt = zeros(5, 4);                 % default, Prop. 3 (0.05, 0.2), KKT (0.05, 0.2) x (FP, covered,
                                   %   computed, failed)
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{12}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
    for n = [300 500]
        for p = [10 40]
            for rho = [0.25 0.5]
                for cr = [0.25 0.45]
                    id = find_main_cell(ids, cases(ci), n, p, rho, cr);
                    if isempty(id), continue; end
                    f = unit_files(o, 'kkt', id);
                    d = load(f{1});
                    f = unit_files(o, 'cal', id);
                    b = load(f{1});
                    N = min(d.N, b.N);
                    v = nan(1, 10);
                    for ia = 1:2
                        v(ia) = 100 * mean(d.omax(1:N)' <= d.kkt_q(1:N, ia));
                        [v(2 + ia), v(4 + ia), v(6 + ia)] = selm(d.beta_kkt(:, 1:N, ia), d.act);
                        [nf, nc, nv, nx] = fpcov(d.kkt_est(:, 1:N, ia), d.kkt_lo(:, 1:N, ia), d.kkt_hi(:, 1:N, ia), ...
                                         d.kkt_target(:, 1:N, ia), d.kkt_contains(1:N, ia) & d.kkt_done(1:N, ia), d.act, ...
                                         d.kkt_in_event(1:N, ia));
                        if nv > 0, v(8 + ia) = 100 * nc / nv; end
                        fpt(3 + ia, :) = fpt(3 + ia, :) + [nf, nc, nv, nx];
                        [nf, nc, nv, nx] = fpcov(b.est(:, 1:N, ia), b.lo(:, 1:N, ia), b.hi(:, 1:N, ia), ...
                                         b.target(:, 1:N, ia), b.contains_truth(1:N, ia) & b.done(1:N, ia), b.act, ...
                                         b.in_event(1:N, ia));
                        fpt(1 + ia, :) = fpt(1 + ia, :) + [nf, nc, nv, nx];
                    end
                    [nf, nc, nv, nx] = fpcov(d.def_est(:, 1:N), d.def_lo(:, 1:N), d.def_hi(:, 1:N), ...
                                     d.def_target(:, 1:N), d.def_contains(1:N) & d.def_done(1:N), d.act, ...
                                     d.def_in_event(1:N));
                    fpt(1, :) = fpt(1, :) + [nf, nc, nv, nx];
                    [nf3a, pc3a] = selm(b.beta_hat(:, 1:N, 1), b.act);
                    [nf3b, pc3b] = selm(b.beta_hat(:, 1:N, 2), b.act);
                    acc(end + 1, :) = [v(3:6), nf3a, nf3b, pc3a, pc3b]; %#ok<AGROW>
                    L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', n, p, rho, round(100 * cr), ...
                        strjoin(fmt_row(v(3:10), [1 1 1 1 2 2 1 1]), ' & ')); %#ok<AGROW>
                    T(end + 1, :) = [{cases(ci), n, p, rho, round(100 * cr), id}, num2cell(v), ...
                                     {median(d.kkt_q(1:N, 1), 'omitnan'), median(d.kkt_q(1:N, 2), 'omitnan'), ...
                                      sum(~d.kkt_fitok(1:N, 1)), sum(~d.kkt_fitok(1:N, 2)), N, ...
                                      d.check_beta}]; %#ok<AGROW>
                end
            end
        end
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS24_kkt_main');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'rho', 'cr', 'cell', 'oracle_a05', 'oracle_a20', ...
                          'nofp_a05', 'nofp_a20', 'pcorr_a05', 'pcorr_a20', 'fn_a05', 'fn_a20', ...
                          'fp_cp_a05', 'fp_cp_a20', 'median_q_a05', 'median_q_a20', 'nofit_a05', ...
                          'nofit_a20', 'N', 'check_beta'}, T);
if isempty(acc), return; end
m = mean(acc, 1);
lo = min(acc, [], 1);
rule = {'default'; 'proposition3_a05'; 'proposition3_a20'; 'kkt_a05'; 'kkt_a20'};
nofp_mean = [NaN; m(5); m(6); m(1); m(2)];
nofp_min = [NaN; lo(5); lo(6); lo(1); lo(2)];
pcorr_mean = [NaN; m(7); m(8); m(3); m(4)];
pcorr_min = [NaN; lo(7); lo(8); lo(3); lo(4)];
fp_cp = 100 * fpt(:, 2) ./ max(fpt(:, 3), 1);
write_csv([base '_totals.csv'], {'rule', 'nofp_mean', 'nofp_min', 'pcorr_mean', 'pcorr_min', ...
                                  'fp_number', 'fp_covered', 'fp_computed', 'fp_failed', 'fp_cp'}, ...
          [rule, num2cell([nofp_mean, nofp_min, pcorr_mean, pcorr_min, fpt, fp_cp])]);
fprintf('written %s.tex, .csv and _totals.csv; over the settings (mean, smallest):\n', base);
fprintf('  No FP   KKT %.1f (%.1f) / %.1f (%.1f);  Proposition 3 %.1f (%.1f) / %.1f (%.1f)\n', ...
        m(1), lo(1), m(2), lo(2), m(5), lo(5), m(6), lo(6));
fprintf('  Pcorr   KKT %.1f (%.1f) / %.1f (%.1f);  Proposition 3 %.1f (%.1f) / %.1f (%.1f)\n', ...
        m(3), lo(3), m(4), lo(4), m(7), lo(7), m(8), lo(8));
fprintf('  false positives (coverage of 0): default %d (%.1f%%), Proposition 3 %d (%.1f%%) / %d (%.1f%%), KKT %d (%.1f%%) / %d (%.1f%%)\n', ...
        fpt(1, 1), fp_cp(1), fpt(2, 1), fp_cp(2), fpt(3, 1), fp_cp(3), fpt(4, 1), fp_cp(4), fpt(5, 1), fp_cp(5));
fprintf('  failed inversions among them: default %d, Proposition 3 %d / %d, KKT %d / %d\n', fpt(:, 4));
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


function [nofp, pcorr, fn] = selm(B, act)
inact = true(size(B, 1), 1);
inact(act) = false;
nz = B ~= 0;
nofp = 100 * mean(~any(nz(inact, :), 1));
pcorr = 100 * mean(all(nz(act, :), 1) & ~any(nz(inact, :), 1));
fn = mean(sum(~nz(act, :), 1));
end


function [nf, nc, nv, nx] = fpcov(est, lo, hi, target, use, act, in_event)
% number of false positives in the data sets in use, how many of them have a computed selective
% interval (SI_VALID), how many of these cover 0 (the true value), and how many intervals failed
p = size(est, 1);
isact = false(p, 1);
isact(act) = true;
use = reshape(logical(use), 1, []);
fp = ~isnan(est) & use & ~isact;
ok = si_valid(lo, hi, in_event);
nf = sum(fp(:));
cov = lo <= target & target <= hi;
fpv = fp & ok;
nv = sum(fpv(:));
nc = sum(cov(fpv));
nx = nf - nv;
end
