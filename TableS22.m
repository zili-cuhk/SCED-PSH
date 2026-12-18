function TableS22(mode)
%TABLES22  Supplementary Table S22: selection with the KKT-calibrated threshold, larger dimensions.
%
%   TableS22            writes output/tableS22_kkt_selection.tex and .csv
%   TableS22('check')   the same on 2 replications of a few settings (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('large');
run_units(o, 'kkt', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
np = [300 100; 300 200; 300 400; 500 200; 500 400; 500 600];
L = {'% Table S22. Selection by SCED with the KKT-calibrated threshold, larger dimensions.', ...
     '\begin{tabular}{rrrrrrrrr}', '\toprule', ...
     ' & & \multicolumn{4}{c}{No FP} & \multicolumn{3}{c}{Pcorr} \\', ...
     '\cmidrule(lr){3-6}\cmidrule(lr){7-9}', ...
     '$n$ & $p$ & Def. & $0.05$, $t$ & $0.05$ & $0.2$ & Def. & $0.05$ & $0.2$ \\', ...
     '\midrule'};
T = cell(0, 30);
worst = [0 0];
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{9}{l}{\\textit{Case %s}} \\\\', cases(ci));  %#ok<AGROW>
    for k = 1:size(np, 1)
        id = find_cell_id(ids, cases(ci), np(k, 1), np(k, 2));
        if isempty(id), continue; end
        f = unit_files(o, 'kkt', id);
        d = load(f{1});
        N = d.N;
        worst = max(worst, [d.check_beta, d.check_cr]);
        [nf_d, pc_d, fp_d, fn_d] = selm(d.beta_def, d.act);
        [nf_c, pc_c, fp_c, fn_c] = selm(d.beta_comm, d.act);
        orc = zeros(1, 2);  nf = zeros(1, 2);  pc = zeros(1, 2);  fp = zeros(1, 2);  fn = zeros(1, 2);
        medq = zeros(1, 2);  nofit = zeros(1, 2);
        for ia = 1:2
            orc(ia) = 100 * mean(d.omax(:) <= d.kkt_q(:, ia));
            [nf(ia), pc(ia), fp(ia), fn(ia)] = selm(d.beta_kkt(:, :, ia), d.act);
            medq(ia) = median(d.kkt_q(:, ia), 'omitnan');
            nofit(ia) = sum(~d.kkt_fitok(:, ia));
        end
        v = [orc, nf_d, nf_c, nf, pc_d, pc(1), pc(2)];
        L{end + 1} = sprintf('%d & %d & %s \\\\', np(k, 1), np(k, 2), ...
                             strjoin(fmt_row(v(3:9), ones(1, 7)), ' & '));  %#ok<AGROW>
        T(end + 1, :) = [{cases(ci), np(k, 1), np(k, 2), id}, num2cell(v), ...
                         {pc_c, fp_d, fp_c, fp(1), fp(2), fn_d, fn_c, fn(1), fn(2), medq(1), medq(2), ...
                          100 * mean(d.pilot_fp > 0), 100 * mean(d.pilot_fn > 0), nofit(1), nofit(2), ...
                          sum(~d.comm_fitok), N}];  %#ok<AGROW>
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end  %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS22_kkt_selection');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'cell', 'oracle_a05', 'oracle_a20', 'nofp_default', ...
                          'nofp_common_a05', 'nofp_a05', 'nofp_a20', 'pcorr_default', 'pcorr_a05', ...
                          'pcorr_a20', 'pcorr_common_a05', 'fp_default', 'fp_common_a05', 'fp_a05', ...
                          'fp_a20', 'fn_default', 'fn_common_a05', 'fn_a05', 'fn_a20', 'median_q_a05', ...
                          'median_q_a20', 'pilot_with_fp', 'pilot_missing_signal', 'nofit_a05', ...
                          'nofit_a20', 'nofit_common', 'N'}, T);
if ~isempty(T)
    M = cell2mat(T(:, 5:13));
    fprintf(['written %s.tex and .csv; refitted vs saved default estimates %.2g, censoring rates ', ...
             '%.2g\naverages over the settings: oracle %.1f / %.1f; no FP: default %.1f, common step ', ...
             '%.1f, curvature %.1f / %.1f; Pcorr: default %.1f, curvature %.1f / %.1f\n'], base, ...
            worst(1), worst(2), mean(M, 1));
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

function [nofp, pcorr, fp, fn] = selm(B, act)
% % without a false positive, % exactly correct, average FP and FN over the columns of B
inact = true(size(B, 1), 1);
inact(act) = false;
nz = B ~= 0;
nofp = 100 * mean(~any(nz(inact, :), 1));
pcorr = 100 * mean(all(nz(act, :), 1) & ~any(nz(inact, :), 1));
fp = mean(sum(nz(inact, :), 1));
fn = mean(sum(~nz(act, :), 1));
end
