function TextNumbers(mode)
%TEXTNUMBERS  Summaries of tables quoted in the text (averages, ranges and counts over settings).
%
%   TextNumbers            writes output/text_numbers.txt (after the other display files)
%   TextNumbers('check')   the same on the outputs of the check mode (results/check/output)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
L = {};
rd = @(name) fix_case(readtable(fullfile(o.out, name), 'TextType', 'char', 'VariableNamingRule', 'preserve'));

T1 = rd('table1_selection_caseA.csv');
T2 = rd('table2_selection_caseB.csv');
for m = {'SCED', 'GSELO', 'LSELO'}
    a = [T1.Pcorr25(strcmp(T1.method, m{1})); T1.Pcorr45(strcmp(T1.method, m{1}))];
    b = [T2.Pcorr25(strcmp(T2.method, m{1})); T2.Pcorr45(strcmp(T2.method, m{1}))];
    L{end + 1} = sprintf('Tables 1-2, %s: mean Pcorr %.3f (Case A %.3f, Case B %.3f), %d settings', m{1}, ...
                         mean([a; b]), mean(a), mean(b), numel(a) + numel(b));  %#ok<AGROW>
end
S18 = rd('tableS18_selection_course.csv');
L{end + 1} = sprintf(['Table S18, SCED first sweep = final support: mean %.3f (Case A %.3f, Case B %.3f), ' ...
                      'range %.1f-%.1f'], mean(S18.sced_first_sweep_pct), ...
                     mean(S18.sced_first_sweep_pct(strcmp(S18.case_, 'A'))), ...
                     mean(S18.sced_first_sweep_pct(strcmp(S18.case_, 'B'))), min(S18.sced_first_sweep_pct), ...
                     max(S18.sced_first_sweep_pct));
L{end + 1} = sprintf(['Table S18, top-k: mean SCED %.3f, LSELO %.3f, GSELO %.3f; smallest SCED %.1f, LSELO %.1f, ' ...
                      'GSELO %.1f'], mean(S18.sced_topk_pct), mean(S18.lselo_topk_pct), mean(S18.gselo_topk_pct), ...
                     min(S18.sced_topk_pct), min(S18.lselo_topk_pct), min(S18.gselo_topk_pct));

T3 = rd('table3_estimation_caseA.csv');
r = T3.ASE ./ T3.SE;
L{end + 1} = sprintf(['Table 3: largest |BIAS| n = 300 %.4f, n = 500 %.4f; ASE/SE %.4f-%.4f; CP %.3f-%.3f; ' ...
                      'selection frequency %.3f-%.3f; n = 300, rho = 0.5, beta1 and beta2: %.3f-%.3f'], ...
                     max(abs(T3.BIAS(T3.n == 300))), max(abs(T3.BIAS(T3.n == 500))), min(r), max(r), ...
                     min(T3.CP), max(T3.CP), min(T3.SelFreq), max(T3.SelFreq), ...
                     min(T3.SelFreq(T3.n == 300 & T3.rho == 0.5 & ~strcmp(T3.coef, 'beta6'))), ...
                     max(T3.SelFreq(T3.n == 300 & T3.rho == 0.5 & ~strcmp(T3.coef, 'beta6'))));

S17 = rd('tableS17_selective_inference.csv');
A = strcmp(S17.case_, 'A');
h = S17.n == 300 & S17.cr == 45;
covd = @(k) sum(S17.fp_cp_sel(k) / 100 .* S17.fp_number(k), 'omitnan');
L{end + 1} = sprintf(['Table S17, signals: coverage naive mean %.3f (%.2f-%.2f), selective mean %.3f (%.2f-%.2f); ' ...
                      'width ratio Case A n = 300 %.3f-%.3f, other %.3f-%.3f'], mean(S17.signal_cp_naive), ...
                     min(S17.signal_cp_naive), max(S17.signal_cp_naive), mean(S17.signal_cp_sel), ...
                     min(S17.signal_cp_sel), max(S17.signal_cp_sel), min(S17.signal_width_ratio(A & S17.n == 300)), ...
                     max(S17.signal_width_ratio(A & S17.n == 300)), min(S17.signal_width_ratio(~(A & S17.n == 300))), ...
                     max(S17.signal_width_ratio(~(A & S17.n == 300))));
L{end + 1} = sprintf(['Table S17, false positives: %d (Case A %d, Case B %d, n = 300 and 45%% censoring %d); 0 ' ...
                      'covered by the selective intervals %.2f (%.3f%%; Case A %.3f%%, Case B %.3f%%, n = 300 and ' ...
                      '45%% %.3f%%); largest number in another setting %d'], sum(S17.fp_number), ...
                     sum(S17.fp_number(A)), sum(S17.fp_number(~A)), sum(S17.fp_number(h)), covd(true(height(S17), 1)), ...
                     100 * covd(true(height(S17), 1)) / sum(S17.fp_number), 100 * covd(A) / sum(S17.fp_number(A)), ...
                     100 * covd(~A) / sum(S17.fp_number(~A)), 100 * covd(h) / sum(S17.fp_number(h)), max(S17.fp_number(~h)));
L{end + 1} = sprintf('Table S17, all selected coefficients: coverage naive mean %.3f, selective mean %.3f', ...
                     mean(S17.all_cp_naive), mean(S17.all_cp_sel));
L{end + 1} = sprintf(['Table S17, fits: %d nonempty of %d data sets (%d with no variable selected); signal ' ...
                      'intervals not computed %d, false-positive intervals not computed %d; observed statistic ' ...
                      'outside the event in %d fits'], sum(S17.fits), sum(S17.N), sum(S17.N) - sum(S17.fits), ...
                     sum(S17.failed_signals), sum(S17.failed_fp), sum(S17.observed_outside_event));

S19 = rd('tableS19_calibrated_selection.csv');
A = strcmp(S19.case_, 'A');
for k = {'default', 'a05', 'a20'}
    pc = S19.(['pcorr_' k{1}]);
    L{end + 1} = sprintf(['Table S19, %s: Pcorr mean %.3f, Case A %.3f (n = 300 %.3f, n = 500 %.3f), Case B %.3f; ' ...
                          'no FP mean %.3f'], k{1}, mean(pc), mean(pc(A)), mean(pc(A & S19.n == 300)), ...
                         mean(pc(A & S19.n == 500)), mean(pc(~A)), mean(S19.(['nofp_' k{1}])));  %#ok<AGROW>
end
S20 = rd('tableS20_calibrated_inference.csv');
L{end + 1} = sprintf(['Table S20, alpha = 0.2, signals: naive mean %.3f (%.2f-%.2f), selective mean %.3f ' ...
                      '(%.2f-%.2f); false positives %d, selective p < 0.05 for %.2f'], mean(S20.signal_cp_naive_a20), ...
                     min(S20.signal_cp_naive_a20), max(S20.signal_cp_naive_a20), mean(S20.signal_cp_sel_a20), ...
                     min(S20.signal_cp_sel_a20), max(S20.signal_cp_sel_a20), sum(S20.fp_number_a20), ...
                     sum(S20.fp_sel_p05_pct_a20 / 100 .* S20.fp_number_a20, 'omitnan'));
L{end + 1} = sprintf(['Table S20, intervals not computed: signals default %d, alpha = 0.05 %d, alpha = 0.2 %d; ' ...
                      'false positives %d, %d, %d'], sum(S20.failed_signals_default), sum(S20.failed_signals_a05), ...
                     sum(S20.failed_signals_a20), sum(S20.failed_fp_default), sum(S20.failed_fp_a05), ...
                     sum(S20.failed_fp_a20));

S21 = rd('tableS21_debiased.csv');
w = S21.signal_width_selective ./ S21.signal_width_debiased;
L{end + 1} = sprintf(['Table S21: selective coverage of the signals mean %.3f (%.2f-%.2f); median width selective / ' ...
                      'debiased mean %.4f (%.4f-%.4f); false positives %d, 0 covered by the debiased intervals %.2f'], ...
                     mean(S21.signal_cp_selective), min(S21.signal_cp_selective), max(S21.signal_cp_selective), ...
                     mean(w), min(w), max(w), sum(S21.fp_number), sum(S21.fp_cp_debiased / 100 .* S21.fp_number, 'omitnan'));
kB = strcmp(S21.case_, 'B') & S21.p == 40;
L{end + 1} = sprintf(['Table S21, debiased: signal coverage mean %.3f (%.2f-%.2f), below 95 in %d of %d settings, ' ...
                      'Case B p = 40 %.2f-%.2f; inactive coverage mean %.3f (%.2f-%.2f); some inactive interval ' ...
                      'excludes 0: p = 10 %.1f-%.1f, p = 40 %.1f-%.1f'], mean(S21.signal_cp_debiased), ...
                     min(S21.signal_cp_debiased), max(S21.signal_cp_debiased), sum(S21.signal_cp_debiased < 95), ...
                     height(S21), min(S21.signal_cp_debiased(kB)), max(S21.signal_cp_debiased(kB)), ...
                     mean(S21.inactive_cp_debiased), min(S21.inactive_cp_debiased), max(S21.inactive_cp_debiased), ...
                     min(S21.any_inactive_excluded_pct(S21.p == 10)), max(S21.any_inactive_excluded_pct(S21.p == 10)), ...
                     min(S21.any_inactive_excluded_pct(S21.p == 40)), max(S21.any_inactive_excluded_pct(S21.p == 40)));

S2 = rd('tableS2_estimation_large_p.csv');
for c = {'A', 'B'}
    for n = [300 500]
        k = strcmp(S2.case_, c{1}) & S2.n == n;
        r = S2.ASE(k) ./ S2.SE(k);
        L{end + 1} = sprintf('Table S2, Case %s, n = %d: largest |BIAS| %.4f, ASE/SE %.4f-%.4f, CP %.3f-%.3f', c{1}, n, ...
                             max(abs(S2.BIAS(k))), min(r), max(r), min(S2.CP(k)), max(S2.CP(k)));  %#ok<AGROW>
    end
    k = strcmp(S2.case_, c{1});
    L{end + 1} = sprintf('Table S2, Case %s: largest |BIAS| %.4f, ASE/SE %.4f-%.4f, CP %.3f-%.3f', c{1}, ...
                         max(abs(S2.BIAS(k))), min(S2.ASE(k) ./ S2.SE(k)), max(S2.ASE(k) ./ S2.SE(k)), ...
                         min(S2.CP(k)), max(S2.CP(k)));  %#ok<AGROW>
end
S4 = rd('tableS4_selfreq_large_p.csv');
for n = [300 500]
    v = [S4.beta1(S4.n == n); S4.beta2(S4.n == n); S4.beta6(S4.n == n)];
    L{end + 1} = sprintf('Table S4, n = %d: selection frequencies %.1f-%.1f', n, min(v), max(v));  %#ok<AGROW>
end
k = S4.n == 300 & S4.p == 400;
L{end + 1} = sprintf('Table S4, n = 300, p = 400: %g signal selections of 600', ...
                     2 * (S4.beta1(k) + S4.beta2(k) + S4.beta6(k)));
S16 = rd('tableS16_selection_large_p.csv');
meth = {'SCED', 'LSELO', 'GSELO', 'SELO', 'SCAD', 'MCP', 'ALASSO', 'LASSO'};
for m = meth
    k = strcmp(S16.method, m{1});
    L{end + 1} = sprintf('Table S16, %s: mean Pcorr %.3f (Case A %.3f, Case B %.3f)', m{1}, ...
                         mean([S16.PcorrA(k); S16.PcorrB(k)]), mean(S16.PcorrA(k)), mean(S16.PcorrB(k)));  %#ok<AGROW>
end
best = zeros(1, numel(meth));
np = unique([S16.n, S16.p], 'rows');
for i = 1:size(np, 1)
    for c = {'PcorrA', 'PcorrB'}
        v = zeros(1, numel(meth));
        for j = 1:numel(meth)
            v(j) = S16.(c{1})(S16.n == np(i, 1) & S16.p == np(i, 2) & strcmp(S16.method, meth{j}));
        end
        best = best + (v == max(v));
    end
end
L{end + 1} = ['Table S16, settings with the largest Pcorr (ties counted for both): ' ...
              strjoin(arrayfun(@(j) sprintf('%s %d', meth{j}, best(j)), 1:numel(meth), 'UniformOutput', false), ', ')];
gap = zeros(size(np, 1), 1); fnS = gap; fnL = gap; fpS = gap;
for i = 1:size(np, 1)
    ks = S16.n == np(i, 1) & S16.p == np(i, 2) & strcmp(S16.method, 'SCED');
    kl = S16.n == np(i, 1) & S16.p == np(i, 2) & strcmp(S16.method, 'LSELO');
    gap(i) = S16.PcorrA(kl) - S16.PcorrA(ks);
    fnS(i) = S16.FNA(ks);
    fnL(i) = S16.FNA(kl);
    fpS(i) = S16.FPB(ks);
end
k3 = np(:, 1) == 300;
L{end + 1} = sprintf(['Table S16, Case A: Pcorr LSELO - SCED %s for (n, p) = %s; FN with n = 300 SCED %.3f-%.3f, ' ...
                      'LSELO %.3f-%.3f; Case B: FP SCED %.3f-%.3f'], mat2str(gap'), mat2str(np), min(fnS(k3)), ...
                     max(fnS(k3)), min(fnL(k3)), max(fnL(k3)), min(fpS), max(fpS));

S11 = rd('tableS11_selection_csh.csv');
for m = unique(S11.method, 'stable')'
    k = strcmp(S11.method, m{1});
    L{end + 1} = sprintf('Table S11, %s: mean Pcorr %.4f (Case A %.4f, Case B %.4f)', m{1}, ...
                         mean([S11.PcorrA(k); S11.PcorrB(k)]), mean(S11.PcorrA(k)), mean(S11.PcorrB(k)));  %#ok<AGROW>
end

S12 = rd('tableS12_common_criteria.csv');
for m = unique(S12.method, 'stable')'
    for c = unique(S12.criterion(strcmp(S12.method, m{1})), 'stable')'
        k = strcmp(S12.method, m{1}) & strcmp(S12.criterion, c{1});
        a = k & strcmp(S12.Case, 'A');
        L{end + 1} = sprintf('Table S12, %s, %s: mean Pcorr %.4f, FP %.4f, FN %.4f (Case A %.4f), %d settings', ...
                             m{1}, c{1}, mean(S12.Pcorr(k)), mean(S12.FP(k)), mean(S12.FN(k)), mean(S12.FN(a)), ...
                             nnz(k));  %#ok<AGROW>
    end
end

S13 = rd('tableS13_lambda_init.csv');
c1 = S13(strcmp(S13.variant, 'C = 1'), :);
rl = S13(strcmp(S13.variant, 'relaxed lasso initial value'), :);
[~, i1, i2] = intersect(c1.cell, rl.cell);
L{end + 1} = sprintf('Table S13: largest |Pcorr difference| relaxed lasso start - C = 1 over %d settings %.1f', ...
                     numel(i1), max(abs(rl.Pcorr(i2) - c1.Pcorr(i1))));
for v = unique(S13.variant, 'stable')'
    k = strcmp(S13.variant, v{1});
    a = k & strcmp(S13.Case, 'A');
    b = k & strcmp(S13.Case, 'B');
    L{end + 1} = sprintf(['Table S13, %s: mean Pcorr %.4f (Case A %.4f, Case B %.4f); FP Case A %.4f, Case B %.4f; ' ...
                          'FN Case A %.4f; MSE %.6f; converged %.4f%%'], v{1}, mean(S13.Pcorr(k)), mean(S13.Pcorr(a)), ...
                         mean(S13.Pcorr(b)), mean(S13.FP(a)), mean(S13.FP(b)), mean(S13.FN(a)), mean(S13.MSE(k)), ...
                         mean(S13.converged(k)));  %#ok<AGROW>
end
d = 0;
for v = {'C = 0.25, rescaled', 'C = 0.5, rescaled', 'C = 2, rescaled', 'C = 4, rescaled'}
    x = S13(strcmp(S13.variant, v{1}), :);
    [~, j1, j2] = intersect(c1.cell, x.cell);
    d = max([d; abs(x.Pcorr(j2) - c1.Pcorr(j1)); abs(x.FP(j2) - c1.FP(j1)); abs(x.FN(j2) - c1.FN(j1))]);
end
L{end + 1} = sprintf('Table S13, rescaled candidate sets: largest difference from C = 1 in Pcorr, FP or FN %g', d);
S14 = rd('tableS14_sandwich.csv');
for s = {'LQA', 'EE', 'Refit'}
    k = strcmp(S14.sandwich, s{1});
    L{end + 1} = sprintf('Table S14, %s: mean ASE/SD %.4f, CP %.3f-%.3f', s{1}, mean(S14.ratio(k)), ...
                         min(S14.CP(k)), max(S14.CP(k)));  %#ok<AGROW>
end
s3 = {'LQA', 'EE', 'Refit'};
for g = [300 45; 500 25; 300 25; 500 45]'
    v = zeros(1, 3);
    for j = 1:3
        v(j) = mean(S14.ratio(strcmp(S14.sandwich, s3{j}) & S14.n == g(1) & S14.censoring == g(2)));
    end
    L{end + 1} = sprintf('Table S14, n = %d, %d%% censoring: mean ASE/SD LQA %.4f, EE %.4f, Refit %.4f', g(1), g(2), v);  %#ok<AGROW>
end
S15 = rd('tableS15_tuned.csv');
L{end + 1} = sprintf('Table S15: own rule chosen in %d of %d method-setting pairs', sum(S15.own_rule), height(S15));
for m = {'SCED', 'LSELO', 'GSELO'}
    k = strcmp(S15.method, m{1});
    L{end + 1} = sprintf(['Table S15, %s: own rule chosen in %d settings; mean Pcorr pre-test %.3f, tuned %.3f, ' ...
                          'own %.3f'], m{1}, sum(S15.own_rule(k)), mean(S15.pretest_Pcorr(k)), mean(S15.tuned_Pcorr(k)), ...
                         mean(S15.own_Pcorr(k)));  %#ok<AGROW>
end
F = rd('figureS2_frontier.csv');
for x = [0.5 0.75 1]
    k = strcmp(F.method, 'SCED') & abs(F.constant - 0.07) < 1e-12 & abs(F.xi - x) < 1e-12;
    k = find(k, 1);
    L{end + 1} = sprintf(['Figure S2, SCED, kappa <= 0.07, EBIC xi = %g: Pcorr Case A %.3f, Case B %.3f, mean %.3f, ' ...
                          'on the frontier %d'], x, F.Pcorr_caseA(k), F.Pcorr_caseB(k), ...
                         (F.Pcorr_caseA(k) + F.Pcorr_caseB(k)) / 2, F.frontier(k));  %#ok<AGROW>
end

S22 = rd('tableS22_kkt_selection.csv');
A = strcmp(S22.case_, 'A');
for k = {'nofp_default', 'nofp_common_a05', 'nofp_a05', 'nofp_a20'}
    L{end + 1} = sprintf('Table S22, %s: %.1f-%.1f; Case A n = 300 %.1f-%.1f', k{1}, min(S22.(k{1})), ...
                         max(S22.(k{1})), min(S22.(k{1})(A & S22.n == 300)), max(S22.(k{1})(A & S22.n == 300)));  %#ok<AGROW>
end
for k = {'pcorr_default', 'pcorr_a05', 'fn_default', 'fn_a05'}
    L{end + 1} = sprintf(['Table S22, %s: mean %.3f; Case A n = 300 %.3f-%.3f, n = 500 %.3f-%.3f; Case B ' ...
                          'n = 300 %.3f-%.3f, n = 500 %.3f-%.3f'], k{1}, mean(S22.(k{1})), ...
                         min(S22.(k{1})(A & S22.n == 300)), max(S22.(k{1})(A & S22.n == 300)), ...
                         min(S22.(k{1})(A & S22.n == 500)), max(S22.(k{1})(A & S22.n == 500)), ...
                         min(S22.(k{1})(~A & S22.n == 300)), max(S22.(k{1})(~A & S22.n == 300)), ...
                         min(S22.(k{1})(~A & S22.n == 500)), max(S22.(k{1})(~A & S22.n == 500)));  %#ok<AGROW>
end
S23 = rd('tableS23_kkt_inference.csv');
for k = {'default', 'a05', 'a20'}
    num = S23.(['fp_number_' k{1}]);
    fl = S23.(['failed_fp_' k{1}]);
    cp = S23.(['fp_cp_' k{1}]);
    ok = num - fl > 0;
    L{end + 1} = sprintf(['Table S23, %s: false positives %d, computed %d, 0 covered by the selective intervals ' ...
                          '%.2f; signal intervals not computed %d'], k{1}, sum(num), sum(num - fl), ...
                         sum(cp(ok) / 100 .* (num(ok) - fl(ok))), sum(S23.(['failed_signals_' k{1}])));  %#ok<AGROW>
end

F6 = rd('figure6_times.csv');
for m = {'SCED', 'GSELO', 'LSELO'}
    k = strcmp(F6.method, m{1});
    L{end + 1} = sprintf('Figure 6, %s: median time %.4f-%.4f s', m{1}, min(F6.median_s(k)), max(F6.median_s(k)));  %#ok<AGROW>
end

f = unit_files(o, 'gse', 1);
if exist(f{1}, 'file') == 2
    m = load(f{1});
    q = numel(m.r.b) - numel(m.r.sel);
    [~, lab] = gse5479_genes(m.probe(m.r.sel));
    L{end + 1} = sprintf('Table 4: selected probes %s; hazard ratios per SD %s', strjoin(lab, ', '), ...
                         mat2str(round(exp(m.r.b(q + 1:end))', 4)));
    f = unit_files(o, 'gsesi', 1);
    if exist(f{1}, 'file') == 2
        s = load(f{1});
        kk = q + (1:numel(m.r.sel));
        L{end + 1} = sprintf('Table 4, screen: W %s; truncation limits [%s] to [%s]; threshold lambda kappa %.4f', ...
                             mat2str(round(s.r.W(kk)', 4)), num2str(round(s.r.vminus(kk)', 5)), ...
                             num2str(round(s.r.vplus(kk)', 5)), m.r.kappa * log(sum(m.events(1:2))));
    end
end
write_lines(fullfile(o.out, 'text_numbers.txt'), L);
fprintf('%s\n', L{:});
fprintf('written %s\n', fullfile(o.out, 'text_numbers.txt'));
end

function T = fix_case(T)
% the column 'case' (a MATLAB keyword) as case_
v = T.Properties.VariableNames;
v(strcmp(v, 'case')) = {'case_'};
T.Properties.VariableNames = v;
end
