function TableS20(mode)
%TABLES20  Supplementary Table S20: selection by SCED with the error-calibrated screening threshold
%   (Section 2.7 and Proposition 3; Supplementary Section S3.15), at alpha = 0.05 and 0.2, and with
%   the default rule, in the 32 settings of Tables 1-2 (cells 13-44 of PAPER_CELLS; data from the
%   PSH model; the same 200 data sets and initial values).  The calibrated rule sets
%   lambda*kappa = t0*q, q the (1-alpha) quantile of max_k |N(0, V)_k| (2000 multiplier draws),
%   V the sandwich covariance of the unpenalized estimate, and chooses gamma by EBIC
%   (SCED_CALIB_THRESHOLD, RUN_CALIB_CELL).  Columns:
%     Pcorr      % of data sets in which exactly the true active set is selected
%     No FP      % of data sets without a false positive
%     FN         average number of missed active covariates
%     First FP   % of data sets in which the first sweep retains a covariate without effect
%                (calibrated rule; Proposition 3(b) bounds its limit by alpha)
%   The .csv file also holds the number of data sets in which a covariate entered the model after
%   the first sweep, the largest step parameter of the first sweeps (t0 = 1), and the median of q.
%
%   TableS20            writes output/tableS20_calibrated_selection.tex and .csv
%   TableS20('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_CALIB_CELL in the 32 settings (results/psh/calib; about 1-2 hours on one
%   core, shared with Table S21), on the data sets and initial values of SCED with the default rule
%   (RUN_SCED_CELL; computed first if missing).
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'cal', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
L = {'% Table S20. Selection by SCED with the error-calibrated threshold and with the default rule.', ...
     '\begin{tabular}{rrrrrrrrrrrrrrr}', '\toprule', ...
     [' & & & & \multicolumn{3}{c}{Pcorr} & \multicolumn{3}{c}{No FP} & \multicolumn{3}{c}{FN} & ' ...
      '\multicolumn{2}{c}{First FP} \\'], ...
     '\cmidrule(lr){5-7}\cmidrule(lr){8-10}\cmidrule(lr){11-13}\cmidrule(lr){14-15}', ...
     ['$n$ & $p$ & $\rho$ & CR & Def. & $0.05$ & $0.2$ & Def. & $0.05$ & $0.2$ & Def. & $0.05$ & ' ...
      '$0.2$ & $0.05$ & $0.2$ \\'], ...
     '\midrule'};
T = cell(0, 26);
worst = [0 0];  ent = [0 0];  tmax = 0;  nskip = 0;
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{15}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
    for n = [300 500]
        for p = [10 40]
            for rho = [0.25 0.5]
                for cr = [0.25 0.45]
                    id = find_main_cell(ids, cases(ci), n, p, rho, cr);
                    if isempty(id), continue; end
                    c = paper_cells(id);
                    a = load(fullfile(o.sim, [c.tag '_arrays.mat']));
                    f = unit_files(o, 'cal', id);
                    b = load(f{1});
                    N = b.N;
                    worst = max(worst, [b.check_init, b.check_cr]);
                    nskip = nskip + sum(~b.init_mle);
                    md = sel_metrics(a.beta_hat(:, 1:N), a.truth, a.act, c.rho);
                    v = [md.Pcorr, NaN, NaN, nofp(a.beta_hat(:, 1:N), a.act), NaN, NaN, md.FN, NaN, NaN, NaN, NaN];
                    extra = zeros(1, 6);
                    for ia = 1:2
                        m = sel_metrics(b.beta_hat(:, :, ia), b.truth, b.act, c.rho);
                        v(1 + ia) = m.Pcorr;
                        v(4 + ia) = nofp(b.beta_hat(:, :, ia), b.act);
                        v(7 + ia) = m.FN;
                        v(9 + ia) = 100 - nofp(double(b.supp1(:, :, ia)), b.act);
                        extra(ia) = sum(b.entered(:, ia));
                        extra(2 + ia) = max(b.t1(:, ia));
                        extra(4 + ia) = median(b.q(:, ia), 'omitnan');
                    end
                    ent = ent + extra(1:2);
                    tmax = max([tmax, extra(3:4)]);
                    L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', n, p, rho, round(100 * cr), ...
                        strjoin(fmt_row(v, [1 1 1 1 1 1 2 2 2 1 1]), ' & ')); %#ok<AGROW>
                    T(end + 1, :) = [{cases(ci), n, p, rho, round(100 * cr), id}, num2cell(v), ...
                                     num2cell(extra), {N, sum(b.init_mle), b.check_init}]; %#ok<AGROW>
                end
            end
        end
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS20_calibrated_selection');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'rho', 'cr', 'cell', 'pcorr_default', 'pcorr_a05', ...
                          'pcorr_a20', 'nofp_default', 'nofp_a05', 'nofp_a20', 'fn_default', 'fn_a05', ...
                          'fn_a20', 'first_fp_a05', 'first_fp_a20', 'entered_a05', 'entered_a20', ...
                          'max_t1_a05', 'max_t1_a20', 'median_q_a05', 'median_q_a20', 'N', ...
                          'init_unpenalized', 'check_init'}, T);
fprintf(['written %s.tex and .csv; recomputed vs saved initial values %.2g, censoring rates %.2g; ', ...
         '%d replications without the unpenalized initial value; entries after the first sweep: ', ...
         '%d (alpha 0.05), %d (alpha 0.2); largest first-sweep step %g\n'], base, worst(1), worst(2), ...
        nskip, ent(1), ent(2), tmax);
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


function v = nofp(B, act)
% % of the columns of B (p x N) without a nonzero entry outside act
inact = true(size(B, 1), 1);
inact(act) = false;
v = 100 * mean(~any(B(inact, :) ~= 0, 1));
end
