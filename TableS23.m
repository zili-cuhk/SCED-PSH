function TableS23(mode)
%TABLES23  Supplementary Table S23: selection by SCED with the KKT-calibrated screening threshold
%   (Section 2.7 and Proposition 4; Supplementary Section S3.17) in the 12 larger-dimensional
%   settings (cells 1-12 of PAPER_CELLS: n = 300 with p = 100, 200, 400 and n = 500 with p = 200,
%   400, 600; rho = 0.25, 45% censoring; data from the PSH model; the same 200 data sets and initial
%   values as Figure 3 and Table S16).  The threshold lambda*kappa_hat is the (1-alpha) quantile of
%   the largest |grad_k l| over the covariates outside the pilot model (the default fit), at the
%   refit on the pilot model, by 2000 multiplier draws (SCED_KKT_THRESHOLD); gamma by EBIC
%   (RUN_KKT_CELL).  Columns:
%     Oracle    % of data sets in which the refit on the true active set meets every zero condition
%               at the threshold, max_{k inactive} |grad_k l| <= lambda*kappa_hat (Proposition 4:
%               limit at least 1 - alpha), alpha = 0.05 and 0.2
%     No FP     % of data sets without a false positive
%     Pcorr     % of data sets in which exactly the true active set is selected
%   for the default rule (Def.), the threshold of alpha = 0.05 with the common step parameter of the
%   default rule (0.05, t), and the threshold with curvature steps (SCED_FIT_CURV) at alpha = 0.05
%   and 0.2.  The .csv file also holds the average numbers of false positives and of missed
%   signals, the median threshold, the % of pilot models with a false positive and missing a
%   signal, and the numbers of data sets without a fit.
%
%   TableS23            writes output/tableS23_kkt_selection.tex and .csv
%   TableS23('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_KKT_CELL in cells 1-12 (results/psh/kkt; several hours on one core, shared
%   with Table S24), on the data sets and initial values of SCED with the default rule
%   (RUN_SCED_CELL; computed first if missing).
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('large');
run_units(o, 'kkt', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
np = [300 100; 300 200; 300 400; 500 200; 500 400; 500 600];
L = {'% Table S23. Selection by SCED with the KKT-calibrated threshold, larger dimensions.', ...
     '\begin{tabular}{rrrrrrrrrrr}', '\toprule', ...
     [' & & \multicolumn{2}{c}{Oracle} & \multicolumn{4}{c}{No FP} & ' ...
      '\multicolumn{3}{c}{Pcorr} \\'], ...
     '\cmidrule(lr){3-4}\cmidrule(lr){5-8}\cmidrule(lr){9-11}', ...
     ['$n$ & $p$ & $0.05$ & $0.2$ & Def. & $0.05$, $t$ & $0.05$ & $0.2$ & Def. & $0.05$ & $0.2$ \\'], ...
     '\midrule'};
T = cell(0, 30);
worst = [0 0];
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{11}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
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
                             strjoin(fmt_row(v, ones(1, 9)), ' & ')); %#ok<AGROW>
        T(end + 1, :) = [{cases(ci), np(k, 1), np(k, 2), id}, num2cell(v), ...
                         {pc_c, fp_d, fp_c, fp(1), fp(2), fn_d, fn_c, fn(1), fn(2), medq(1), medq(2), ...
                          100 * mean(d.pilot_fp > 0), 100 * mean(d.pilot_fn > 0), nofit(1), nofit(2), ...
                          sum(~d.comm_fitok), N}]; %#ok<AGROW>
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS23_kkt_selection');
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
% % without a false positive, % exactly correct, average numbers of false positives and of missed
% signals, over the columns of B (p x N)
inact = true(size(B, 1), 1);
inact(act) = false;
nz = B ~= 0;
nofp = 100 * mean(~any(nz(inact, :), 1));
pcorr = 100 * mean(all(nz(act, :), 1) & ~any(nz(inact, :), 1));
fp = mean(sum(nz(inact, :), 1));
fn = mean(sum(~nz(act, :), 1));
end
