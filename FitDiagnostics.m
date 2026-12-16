function FitDiagnostics(mode)
%FITDIAGNOSTICS  Initialization, size limits and numerical stopping (Supplementary Section S3.17),
%   and the selection event at the true model, the line search of Algorithm 1 and the
%   identification of the certified solution (Sections 2.3, 2.6 and 2.8), in the 32 settings of
%   Tables 1-2 and the 12 larger-dimensional settings (cells 13-44 and 1-12 of PAPER_CELLS; data
%   from the PSH model; the data sets and initial values of SCED with the default rule).
%   RUN_REVIEW_CELL refits SCED at every pair of the candidate set (the pair chosen by EBIC and its
%   estimate are those of Tables 1-2 and Figure 3, checked) and records, for the true active set S
%   with its signs, whether its refit satisfies the inequalities (13) (step parameter t0 = 1) and
%   whether the algorithm selected S, the events of the line search, and, for Proposition 5, the
%   distance of the estimate from the refit and its restricted gradient residual (with the
%   quantities D, K and c of RUN_CERT_CELL).  The numbers quoted in Section S3.17 are: Init (the
%   percentage of initial values that contain S; its complement is the percentage in which the
%   relaxed lasso omitted a signal), fits_abandoned (the size limit), fits_failure_rule (the
%   failure rule of the line search), fits_rounding_allowance and chosen_rounding_allowance (steps
%   accepted only through the rounding allowance, over all candidate fits and at the pairs chosen
%   by EBIC), in output/fit_diagnostics.csv and _totals.csv.
%   Columns of output/fit_diagnostics.tex (REVIEW_ROW): Ebar, Ebar\E, All, Re-ent., Acc., Fail,
%   Init, Memb., Bound.  output/fit_diagnostics_totals.csv pools the counts over the two groups of
%   settings (with the abandoned fits, the largest size of the other fits, the fits with a step
%   accepted only through the rounding allowance or with t >= 1024 t_start, the largest accepted
%   t, the outputs that violate (13), the percentage Memb., the largest and the median Bound, and
%   the number of data sets of Memb. whose estimate lies within r itself of the refit);
%   fit_diagnostics_fp.csv gives the numbers of false positives of the default rule in Tables 1-2
%   (all, and in the data sets whose selected model contains S); fit_diagnostics_outside.csv lists
%   the outputs whose observed statistic violates (13) (Section S3.12).
%
%   FitDiagnostics            writes output/fit_diagnostics.tex, .csv, _totals.csv, _outside.csv
%                             and _fp.csv
%   FitDiagnostics('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_REVIEW_CELL in cells 1-44 (results/psh/review; the 20 fits of the default
%   rule again, about as long as Tables 1-2 and Figure 3 for SCED), after RUN_CERT_CELL.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
main = paper_cell_ids('main');
large = paper_cell_ids('large');
run_units(o, 'rev', [large, main]);
if o.check
    main = intersect(main, o.cells);
    large = intersect(large, o.cells);
end
L = {'% Diagnostics of the fits: the selection event at the true model, the line search and the certified solution.', ...
     '\begin{tabular}{rrrrrrrrrrrrr}', '\toprule', ...
     [' & & & & \multicolumn{3}{c}{Selection event} & \multicolumn{3}{c}{Line search} & & ' ...
      '\multicolumn{2}{c}{Proposition 5} \\'], ...
     '\cmidrule(lr){5-7}\cmidrule(lr){8-10}\cmidrule(lr){12-13}', ...
     ['$n$ & $p$ & $\rho$ & CR & $\bar{\mathcal E}$ & $\bar{\mathcal E}\setminus\mathcal E$ & All & ' ...
      'Re-ent. & Acc. & Fail & Init & Memb. & $10^3$Bound \\'], ...
     '\midrule'};
T = cell(0, 40);
O = cell(0, 7);
X = zeros(2, 12);
Y = zeros(2, 7);     % abandoned fits, largest size of the other fits, fits with the allowance,
                     % fits with t >= 1024 t_start, largest accepted t, outputs violating (13),
                     % chosen fits with the allowance
Bmax = zeros(2, 1);  % largest Bound (times 1000)
Zs = zeros(2, 1);    % data sets of Memb. whose estimate lies within r itself of the refit
BV = {[], []};       % the values of Bound
grp = {'main', 'large'};
cases = 'AB';
worst = zeros(1, 4);
fpn = [0 0];
for gi = 1:2
    if gi == 1
        L{end + 1} = '\multicolumn{13}{l}{\textit{The settings of Tables~1 and 2}} \\'; %#ok<AGROW>
    else
        L{end + 1} = '\addlinespace'; %#ok<AGROW>
        L{end + 1} = '\multicolumn{13}{l}{\textit{Larger dimensions}} \\'; %#ok<AGROW>
    end
    for ci = 1:2
        L{end + 1} = sprintf('\\multicolumn{13}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
        if gi == 1
            keys = [];
            for n = [300 500], for p = [10 40], for rho = [0.25 0.5], for cr = [0.25 0.45]
                keys(end + 1, :) = [n p rho cr]; %#ok<AGROW>
            end, end, end, end
            ids = main;
        else
            keys = [300 100 0.25 0.45; 300 200 0.25 0.45; 300 400 0.25 0.45; 500 200 0.25 0.45; ...
                    500 400 0.25 0.45; 500 600 0.25 0.45];
            ids = large;
        end
        for kk = 1:size(keys, 1)
            id = find_cell(ids, cases(ci), keys(kk, :));
            if isempty(id), continue; end
            f = unit_files(o, 'rev', id);
            d = load(f{1});
            fc = unit_files(o, 'cert', id);
            ce = load(fc{1});
            worst = max(worst, [d.check_cr, d.check_pair, d.check_beta, d.check_cert]);
            [v, x, e] = review_row(d, ce);
            X(gi, :) = X(gi, :) + x;
            Y(gi, :) = [Y(gi, 1) + e.ndense, max(Y(gi, 2), e.dfmax), Y(gi, 3) + e.nslack, ...
                        Y(gi, 4) + e.nbig, max(Y(gi, 5), e.tmax), Y(gi, 6) + e.nout, ...
                        Y(gi, 7) + e.slack_chosen];
            if isfinite(v(9)), Bmax(gi) = max(Bmax(gi), v(9)); end
            Zs(gi) = Zs(gi) + e.memb_strict_n;
            BV{gi} = [BV{gi}, reshape(e.bound2_vals, 1, [])];
            if gi == 1                       % false positives of the default rule (Tables 1-2)
                a = load(fullfile(o.sim, [d.tag '_arrays.mat']));
                B = a.beta_hat(:, 1:d.N);
                isact = false(d.p, 1);  isact(d.act) = true;
                nfp = sum(B(~isact, :) ~= 0, 1);
                cont = all(B(isact, :) ~= 0, 1);
                fpn = fpn + [sum(nfp), sum(nfp(cont))];
            end
            L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', keys(kk, 1), keys(kk, 2), keys(kk, 3), ...
                round(100 * keys(kk, 4)), strjoin(fmt_row(v, [1 1 1 0 0 0 1 1 2]), ' & ')); %#ok<AGROW>
            T(end + 1, :) = [{grp{gi}, cases(ci), keys(kk, 1), keys(kk, 2), keys(kk, 3), ...
                              round(100 * keys(kk, 4)), id}, num2cell(v), ...
                             {e.dfmax, e.ndense, e.nslack, e.nbig, e.tmax, e.re_chosen, e.fail_chosen, ...
                              e.kkt0_chosen, e.nout, e.resid_med, e.resid_max, e.dist_rel_med, ...
                              e.dist_rel_max, e.zmargin_min, e.init_size_med, e.init_size_max, x(11), ...
                              d.N, d.check_beta, d.check_pair, e.memb_strict_pct, e.bound2_med, ...
                              e.dist_max, e.slack_chosen}]; %#ok<AGROW>
            for j = 1:e.nout
                O(end + 1, :) = {id, d.tag, e.out_rep(j), e.out_kind(j), e.out_coord(j), e.out_slack(j), ...
                                 d.lam(e.out_rep(j)) * d.kaps(d.kidx(d.chosen(e.out_rep(j))))}; %#ok<AGROW>
            end
        end
    end
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'fit_diagnostics');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'group', 'case', 'n', 'p', 'rho', 'cr', 'cell', 'ebar_pct', 'ebar_not_e_pct', ...
                          'all_pairs_ebar_not_e_pct', 'fits_reentry_trial', 'fits_reentry_accepted', ...
                          'fits_failure_rule', 'init_contains_S_pct', 'membership_pct', 'bound_x1000', ...
                          'df_max', 'fits_abandoned', 'fits_rounding_allowance', 'fits_t_ge_1024', ...
                          't_accepted_max', 'chosen_reentry', 'chosen_failure', 'chosen_kkt0_max', ...
                          'outputs_outside_event', 'resid_median', 'resid_max', 'dist_over_r_median', ...
                          'dist_over_r_max', 'zero_margin_min', 'init_size_median', 'init_size_max', ...
                          'selected_S_without_ebar', 'N', 'check_beta', 'check_pair', ...
                          'membership_within_r_pct', 'bound_median', 'dist_max', ...
                          'chosen_rounding_allowance'}, T);
ohdr = {'cell', 'tag', 'replication', 'kind', 'coordinate', 'slack', 'lambda_kappa'};
if isempty(O)                          % no output violates (13): the header only
    fid = fopen([base '_outside.csv'], 'w');
    fprintf(fid, '%s\n', strjoin(ohdr, ','));
    fclose(fid);
else
    write_csv([base '_outside.csv'], ohdr, O);
end
tot = cell(2, 26);
for gi = 1:2
    x = X(gi, :);
    tot(gi, :) = {grp{gi}, x(1), x(2), 100 * x(2) / max(x(1), 1), x(3), x(4), 100 * x(4) / max(x(3), 1), ...
                  x(5), x(6), x(7), x(8), x(9), x(10), x(11), x(12), Y(gi, 1), Y(gi, 2), Y(gi, 3), ...
                  Y(gi, 4), Y(gi, 5), Y(gi, 6), 100 * x(10) / max(x(9), 1), Bmax(gi), Zs(gi), ...
                  1e3 * median(BV{gi}), Y(gi, 7)};
end
write_csv([base '_totals.csv'], {'group', 'datasets_ebar', 'ebar_not_selected', 'ebar_not_selected_pct', ...
                                 'fits_ebar', 'fits_ebar_not_selected', 'fits_ebar_not_selected_pct', ...
                                 'fits', 'fits_reentry_trial', 'fits_reentry_accepted', 'fits_failure_rule', ...
                                 'datasets_membership_checked', 'datasets_members', ...
                                 'selected_S_without_ebar', 'datasets_with_choice', 'fits_abandoned', ...
                                 'df_max_largest', 'fits_rounding_allowance', 'fits_t_ge_1024', ...
                                 't_accepted_max', 'outputs_outside_event', 'membership_pct', ...
                                 'bound_x1000_max', 'datasets_within_r', 'bound_x1000_median', ...
                                 'chosen_rounding_allowance'}, tot);
write_csv([base '_fp.csv'], {'false_positives_tables12', 'in_models_containing_S'}, {fpn(1), fpn(2)});
fprintf(['written %s.tex, .csv, _totals.csv, _outside.csv and _fp.csv; checks: censoring rates %.2g, ', ...
         'chosen pairs %.2g, refitted vs saved estimates %.2g, refit on S vs certificate %.2g\n'], base, worst);
for gi = 1:2
    x = X(gi, :);
    fprintf(['  %s: Ebar in %d data sets, another model selected in %d (%.1f%%); over all pairs %d and %d ', ...
             '(%.1f%%); fits %d, with a re-entry trial %d, accepted %d, failure rule %d; membership %d of %d\n'], ...
            grp{gi}, x(1), x(2), 100 * x(2) / max(x(1), 1), x(3), x(4), 100 * x(4) / max(x(3), 1), x(5), ...
            x(6), x(7), x(8), x(10), x(9));
    fprintf(['     abandoned fits %d, largest other fit %d covariates; fits with a step accepted only through ', ...
             'the allowance %d, with t >= 1024 t_start %d, largest t %.3g; outputs violating (13) %d; ', ...
             'Bound x 1000: median %.2f, largest %.2f; within r itself %d of %d\n'], Y(gi, 1:6), ...
            1e3 * median(BV{gi}), Bmax(gi), Zs(gi), x(9));
    fprintf('     pairs chosen by EBIC whose fit needed the rounding allowance: %d of %d\n', Y(gi, 7), x(12));
end
fprintf('  false positives of the default rule in Tables 1-2: %d, %d of them in models containing S\n', fpn);
end


function id = find_cell(ids, cs, key)
id = [];
for k = ids
    c = paper_cells(k);
    if c.case_ == cs && c.n == key(1) && c.p == key(2) && abs(c.rho - key(3)) < 1e-9 && ...
            abs(c.cr - key(4)) < 1e-9
        id = k;
    end
end
end
