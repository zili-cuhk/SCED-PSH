function T = fixedR_summary(c)
%FIXEDR_SUMMARY  Summary of the fixed-tuning study, one row per (n, p, gamma) per batch
%   (FIXEDR_ROWS): c.out/fixedR_summary.csv (all quantities) and c.out/fixedR_table.tex, a LaTeX
%   table in two panels with one row per (n, p, gamma) and batch:
%   (a) selection events: R, U, n11, n10, n01, n00, P(B), P(E), the joint discrepancy n10/M, the
%       miss rate given B n10/(n10 + n11) and the reverse discrepancy n01/M;
%   (b) intervals for beta_{1,3} = 0: for the refit interval (on B) and the output interval (on E)
%       the number of events, the valid count m and the coverage of 0 with its Monte Carlo
%       standard error (dagger: 0 < m < c.mmin; NA: m = 0), and on B and E with both intervals
%       valid the paired counts (both cover, refit only, output only, neither).
%   NA for a zero denominator.  Batches are reported separately.  Valid as in Section S3.18: the
%   statistic in its event and truncation region, finite ordered endpoints (FIXEDR_REP).
K = size(c.settings, 1);
T = {};
hdr = {};
for b = 1:2
    for k = 1:K
        st = fixedR_setting(c, k);
        f = fullfile(c.res, sprintf('batch%d', b), [st.tag '.mat']);
        if exist(f, 'file') ~= 2, continue; end
        d = load(f);
        [rows, hdr] = fixedR_rows(d, b);
        T = [T; rows]; %#ok<AGROW>
    end
end
if isempty(T)
    error('fixedR_summary:empty', 'no batch results in %s', c.res);
end
fixedR_csv(fullfile(c.out, 'fixedR_summary.csv'), hdr, T);
v = @(name, i) T{i, strcmp(hdr, name)};
cols = repmat('r', 1, 15);
A = {'% Fixed-tuning study (condition (R) of Theorem 3): one row per (n, p, gamma) and batch.', ...
     '% Panel (a): selection events among the M = R - U classified replications.', ...
     ['\begin{tabular}{' cols '}'], '\multicolumn{15}{l}{(a) Selection events} \\', '\toprule', ...
     ['$n$ & $p$ & $10^3\gamma$ & Batch & $R$ & $U$ & $n_{11}$ & $n_{10}$ & $n_{01}$ & $n_{00}$ & ' ...
      '$\hat P(B)$ & $\hat P(E)$ & $n_{10}/M$ & $n_{10}/(n_{10}+n_{11})$ & $n_{01}/M$ \\'], '\midrule'};
for i = 1:size(T, 1)
    A{end + 1} = sprintf('%d & %d & %.3f & %d & %d & %d & %d & %d & %d & %d & %s & %s & %s & %s & %s \\\\', ...
        v('n', i), v('p', i), 1e3 * v('gamma', i), v('batch', i), v('R', i), v('U', i), ...
        v('n11', i), v('n10', i), v('n01', i), v('n00', i), fr(v('P_B', i)), fr(v('P_E', i)), ...
        fr(v('joint_discrepancy_n10_M', i)), fr(v('miss_rate_given_B', i)), ...
        fr(v('reverse_discrepancy_n01_M', i))); %#ok<AGROW>
end
A = [A, {'\bottomrule', '\end{tabular}', '', '\medskip', ''}];
P = {'% Panel (b): intervals for beta_{1,3} = 0.  m: valid intervals (statistic in its event and', ...
     '% truncation region, finite ordered endpoints); paired: on B and E with both intervals valid.', ...
     ['\begin{tabular}{' cols '}'], ...
     '\multicolumn{15}{l}{(b) Confidence intervals for $\beta_{1,3}=0$} \\', '\toprule', ...
     [' & & & & \multicolumn{3}{c}{Refit interval, on $B$} & \multicolumn{3}{c}{Output interval, on $E$} & ' ...
      '\multicolumn{5}{c}{Paired, on $B\cap E$} \\'], ...
     '\cmidrule(lr){5-7}\cmidrule(lr){8-10}\cmidrule(lr){11-15}', ...
     ['$n$ & $p$ & $10^3\gamma$ & Batch & Events & $m$ & $\hat c$ (s.e.) & Events & $m$ & ' ...
      '$\hat c$ (s.e.) & $m$ & Both & Refit only & Output only & Neither \\'], '\midrule'};
for i = 1:size(T, 1)
    P{end + 1} = sprintf('%d & %d & %.3f & %d & %d & %d & %s & %d & %d & %s & %d & %d & %d & %d & %d \\\\', ...
        v('n', i), v('p', i), 1e3 * v('gamma', i), v('batch', i), v('refit_events', i), ...
        v('refit_m', i), fc(v('refit_coverage', i), v('refit_mcse', i), v('refit_m', i), c.mmin), ...
        v('output_events', i), v('output_m', i), ...
        fc(v('output_coverage', i), v('output_mcse', i), v('output_m', i), c.mmin), ...
        v('BE_paired_m', i), v('BE_both_cover', i), v('BE_refit_only_covers', i), ...
        v('BE_output_only_covers', i), v('BE_neither_covers', i)); %#ok<AGROW>
end
P = [P, {'\bottomrule', ...
     sprintf('\\multicolumn{15}{l}{\\footnotesize $^\\dagger$ $0 < m < %d$; NA: $m = 0$.} \\\\', c.mmin), ...
     '\end{tabular}'}];
L = [A, P];
fid = fopen(fullfile(c.out, 'fixedR_table.tex'), 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
fprintf('written %s and fixedR_table.tex (%d rows)\n', fullfile(c.out, 'fixedR_summary.csv'), size(T, 1));
end


function s = fr(x)
if isnan(x), s = 'NA'; else, s = sprintf('%.3f', x); end
end


function s = fc(x, se, m, mmin)
% coverage (s.e.), with a dagger when 0 < m < mmin; NA when m = 0
if isnan(x)
    s = 'NA';
else
    s = sprintf('%.3f (%.3f)', x, se);
    if m < mmin, s = [s '$^\dagger$']; end
end
end
