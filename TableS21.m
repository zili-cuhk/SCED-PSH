function TableS21(mode)
%TABLES21  Supplementary Table S21: debiased intervals and the selective intervals of SCED.
%
%   TableS21            writes output/tableS21_debiased.tex and .csv
%   TableS21('check')   the same on 2 replications of a few settings (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'si', ids);
run_units(o, 'dbx', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
L = {'% Table S21. Debiased intervals (Hou, Bradic and Xu) and selective intervals of SCED.', ...
     '\begin{tabular}{rrrrrrrrrrrrr}', '\toprule', ...
     [' & & & & \multicolumn{4}{c}{Signals} & \multicolumn{2}{c}{Inactive} & ' ...
      '\multicolumn{3}{c}{False positives of SCED} \\'], ...
     '\cmidrule(lr){5-8}\cmidrule(lr){9-10}\cmidrule(lr){11-13}', ...
     [' & & & & \multicolumn{2}{c}{Debiased} & \multicolumn{2}{c}{Selective} & ' ...
      '\multicolumn{2}{c}{Debiased} & & Debiased & Selective \\'], ...
     '\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}\cmidrule(lr){12-12}\cmidrule(lr){13-13}', ...
     ['$n$ & $p$ & $\rho$ & CR & Cov. & Width & Cov. & Width & Cov. & Any & No. & Cov. & Cov. \\'], ...
     '\midrule'};
T = cell(0, 17);
tot = zeros(1, 4);
nfail = zeros(1, 2);
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{13}{l}{\\textit{Case %s}} \\\\', cases(ci));  %#ok<AGROW>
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
                    fd = unit_files(o, 'dbx', id);
                    d = load(fd{1});
                    fs = unit_files(o, 'si', id);
                    s = load(fs{1});
                    N = min(d.N, size(s.est, 2));
                    isact = false(p, 1);  isact(d.act) = true;
                    truth = repmat(d.truth(:), 1, N);
                    covd = d.lo(:, 1:N) <= truth & truth <= d.hi(:, 1:N);
                    wd = d.hi(:, 1:N) - d.lo(:, 1:N);
                    sig = repmat(isact, 1, N);
                    sel = ~isnan(s.est(:, 1:N));
                    cont = repmat(logical(s.contains_truth(1:N)), p, 1);
                    covs = s.lo(:, 1:N) <= s.target(:, 1:N) & s.target(:, 1:N) <= s.hi(:, 1:N);
                    ws = s.hi(:, 1:N) - s.lo(:, 1:N);
                    ok = si_valid(s.lo(:, 1:N), s.hi(:, 1:N), s.in_event(1:N));
                    ssig0 = sel & cont & sig;
                    fp0 = sel & cont & ~sig;
                    nfs = [sum(ssig0(:) & ~ok(:)), sum(fp0(:) & ~ok(:))];
                    ssig = ssig0 & ok;
                    fp = fp0;
                    fpv = fp0 & ok;
                    v = [100 * mean(covd(sig)), median(wd(sig)), NaN, NaN, ...
                         100 * mean(covd(~sig)), 100 * mean(any(~covd(~isact, :), 1)), sum(fp(:)), NaN, NaN];
                    if any(ssig(:))
                        v(3) = 100 * mean(covs(ssig));  v(4) = median(ws(ssig));
                    end
                    if any(fp(:))
                        v(8) = 100 * mean(covd(fp));
                    end
                    if any(fpv(:))
                        v(9) = 100 * mean(covs(fpv));
                    end
                    tot = tot + [sum(fp(:)), sum(covd(fp)), sum(covs(fpv)), N];
                    nfail = nfail + nfs;
                    L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', n, p, rho, round(100 * cr), ...
                        strjoin(fmt_row(v, [1 3 1 3 1 0 0 1 1]), ' & '));  %#ok<AGROW>
                    T(end + 1, :) = [{cases(ci), n, p, rho, round(100 * cr), id}, num2cell(v), num2cell(nfs)];  %#ok<AGROW>
                end
            end
        end
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end  %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS21_debiased');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'rho', 'cr', 'cell', 'signal_cp_debiased', ...
                          'signal_width_debiased', 'signal_cp_selective', 'signal_width_selective', ...
                          'inactive_cp_debiased', 'any_inactive_excluded_pct', 'fp_number', ...
                          'fp_cp_debiased', 'fp_cp_selective', 'failed_signals_selective', ...
                          'failed_fp_selective'}, T);
fprintf(['written %s.tex and .csv; false positives of SCED: %d, 0 covered by the debiased intervals ', ...
         'for %d and by the selective intervals for %d; selective intervals not computed (failed ', ...
         'inversions): %d of the signals, %d of the false positives\n'], base, tot(1), tot(2), tot(3), ...
        nfail(1), nfail(2));
end
