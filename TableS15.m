function TableS15(mode)
%TABLES15  Supplementary Table S15: every method with its tuning rule chosen separately in each
%   setting of Tables 1-2 on pre-test data (Supplementary Section S3.11).
%
%   The same procedure is applied to SCED and to each competing method. For SCED the tuned rule is
%   the one of RUN_MAIN_CELL (Tables 1-2 with SCED_RULE=tuned: the same rule and the same estimates,
%   checked here when those results exist), and its own rule is the default rule (kappa <= 0.07,
%   EBIC with xi = 1) fixed by the pilot study; for the competing methods the own rule is that of
%   Tables 1-2. A method's rules combine a value of its own fixed constant (five values, one of them
%   the own rule's: SCED the upper limit of kappa, LSELO and GSELO a factor of the mu and theta
%   grids, MIC a/n0, SELO tau, SCAD a, MCP gamma, ALASSO the exponent of the weights) with one of
%   six criteria for its tuning parameter (EBIC with xi = 0, 0.25, 0.5, 0.75, 1 and the criterion
%   (9); for MIC the corresponding penalty lambda0); LASSO has the six criteria only (TUNING_GRID).
%   In each of the 32 settings, every method's rules
%   are compared on the same 200 pre-test data sets of that setting (substreams 401-600 of the
%   setting's stream, independent of the data sets of Tables 1-2 and of the pilot study); the rule
%   with the largest Pcorr is chosen (TUNED_CHOICE: ties by the smaller FP + FN, then by the own
%   rule's), and the method is run with that rule on the 200 data sets of Tables 1-2. The choice
%   uses the true model of the setting on the pre-test data.
%
%   TableS15            writes output/tableS15_tuned.tex (Pcorr of every method with its own rule
%                       (SCED: the default rule) and with the tuned rule, averaged over the 8 settings of each
%                       case and p, and the number of settings in which each method has the
%                       largest Pcorr), output/tableS15_tuned_settings.tex (Pcorr with the tuned
%                       rules in every setting) and output/tableS15_tuned.csv (every setting and
%                       method: the rule chosen, its pre-test Pcorr, and Pcorr, FP and FN with both
%                       rules)
%   TableS15('check')   the same code on 2 replications and 2 pre-test data sets of a few settings
%
%   Computation: RUN_SCED_CELL, RUN_COMPETITORS_CELL, RUN_PRETEST_CELL, RUN_TUNED_CELL and
%   RUN_TUNED_COMP_CELL in the 32 settings of Tables 1-2.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'sced', ids);
run_units(o, 'comp', ids);
run_units(o, 'pre', ids);
run_units(o, 'tun', ids);
run_units(o, 'ctun', ids);
C = load_cells(o.sim);
C = C([C.cell] >= min(ids) & [C.cell] <= max(ids));
[~, ord] = sortrows([double([C.case_])', -[C.n]', [C.p]', [C.rho]', [C.cr]']);
C = C(ord);
methods = paper_methods();                % SCED, LSELO, GSELO, MIC, SELO, SCAD, MCP, ALASSO, LASSO
M = numel(methods);
nc = numel(C);
P0 = nan(nc, M);  P1 = nan(nc, M);        % Pcorr with the own rule and with the tuned rule
T = cell(0, 17);
chk = [];  chk_main = [];
for k = 1:nc
    a = C(k).a;
    for m = 1:M
        if m == 1
            f0 = '';
            f1 = fullfile(o.sim, 'tuned', [C(k).tag '_tuned.mat']);
        else
            f0 = fullfile(o.sim, [methods{m} '_' C(k).tag '_arrays.mat']);
            f1 = fullfile(o.sim, 'tuned', [methods{m} '_' C(k).tag '_tuned.mat']);
        end
        if exist(f1, 'file') ~= 2 || (~isempty(f0) && exist(f0, 'file') ~= 2), continue; end
        if isempty(f0)
            b0 = a.beta_hat;
        else
            s = load(f0, 'beta_hat');
            b0 = s.beta_hat;
        end
        u = load(f1);
        if ~isnan(u.check_main), chk(end + 1) = u.check_main; end %#ok<AGROW>
        if m == 1                                 % SCED of Tables 1-2 (RUN_MAIN_CELL) = tuned SCED
            fm = fullfile(o.sim, 'main', [C(k).tag '_arrays.mat']);
            if exist(fm, 'file') == 2
                w = load(fm, 'beta_hat');
                if isequal(size(w.beta_hat), size(u.beta_hat))
                    chk_main(end + 1) = max(abs(w.beta_hat(:) - u.beta_hat(:))); %#ok<AGROW>
                else
                    chk_main(end + 1) = Inf; %#ok<AGROW>
                end
            end
        end
        m0 = sel_metrics(b0, a.truth, a.act, a.rho);
        m1 = sel_metrics(u.beta_hat, a.truth, a.act, a.rho);
        P0(k, m) = m0.Pcorr;  P1(k, m) = m1.Pcorr;
        T(end + 1, :) = {C(k).cell, C(k).case_, C(k).n, C(k).p, C(k).rho, round(100 * C(k).cr), ...
                         methods{m}, u.rule_label, double(u.rule_default), u.rule_pre_Pcorr, ...
                         m0.Pcorr, m0.FP, m0.FN, m1.Pcorr, m1.FP, m1.FN, u.pre_N}; %#ok<AGROW>
    end
end
if isempty(T)
    error('TableS15:noFiles', 'no results (*_tuned.mat) in %s', fullfile(o.sim, 'tuned'));
end
if any(isnan(P1(:)))
    warning('TableS15:missing', 'results missing for %d of the %d method-setting pairs', ...
            sum(isnan(P1(:))), numel(P1));
end
if ~isempty(chk)
    fprintf(['own rule chosen in %d method-setting pairs; there the tuned run reproduces the run ', ...
             'with the own rule (largest difference %.3g)\n'], numel(chk), max(chk));
    if max(chk) > 1e-8
        if o.check
            error('TableS15:check', 'a method''s tuned run with its own rule does not reproduce its own run');
        end
        warning('TableS15:check', 'a method''s tuned run with its own rule does not reproduce its own run');
    end
end
if ~isempty(chk_main)
    fprintf(['SCED of Tables 1-2 (RUN_MAIN_CELL) vs SCED with the tuned rule here: largest ', ...
             'difference %.3g in %d settings (must be 0)\n'], max(chk_main), numel(chk_main));
    if max(chk_main) > 1e-8
        if o.check
            error('TableS15:main', 'SCED of Tables 1-2 differs from SCED with the tuned rule');
        end
        warning('TableS15:main', 'SCED of Tables 1-2 differs from SCED with the tuned rule');
    end
end
base = fullfile(o.out, 'tableS15_tuned');
write_csv([base '.csv'], {'cell', 'Case', 'n', 'p', 'rho', 'censoring', 'method', 'rule', ...
                          'own_rule', 'pretest_Pcorr', 'own_Pcorr', 'own_FP', 'own_FN', ...
                          'tuned_Pcorr', 'tuned_FP', 'tuned_FN', 'pretest_sets'}, T);

% summary: average Pcorr by case and p, and the number of settings in which each method is best
cs = [C.case_]';  pp = [C.p]';
G = {cs == 'A' & pp == 10, cs == 'A' & pp == 40, cs == 'B' & pp == 10, cs == 'B' & pp == 40, ...
     true(nc, 1)};
best0 = P0 >= max(P0, [], 2) - 1e-9;      % ties count for every tied method
best1 = P1 >= max(P1, [], 2) - 1e-9;
L = {'% Table S15. Pcorr (%) of every method with its own rule (SCED: the default rule) and with its rule chosen', ...
     '% in each setting on 200 independent pre-test data sets (tuned), averaged over the 8 settings of', ...
     '% each case and p and over all settings, and the number of settings in which the method has the', ...
     '% largest Pcorr (ties counted for every tied method).', ...
     '\begin{tabular}{l*{5}{rr@{\hspace{14pt}}}rr}', '\toprule', ...
     [' & \multicolumn{4}{c}{Case A} & \multicolumn{4}{c}{Case B} & \multicolumn{2}{c}{All} & ', ...
      '\multicolumn{2}{c}{Largest} \\'], ...
     '\cmidrule(lr){2-5}\cmidrule(lr){6-9}\cmidrule(lr){10-11}\cmidrule(lr){12-13}', ...
     [' & \multicolumn{2}{c}{$p=10$} & \multicolumn{2}{c}{$p=40$} & \multicolumn{2}{c}{$p=10$} & ', ...
      '\multicolumn{2}{c}{$p=40$} & \multicolumn{2}{c}{settings} & \multicolumn{2}{c}{Pcorr} \\'], ...
     '\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}', ...
     'Method & own & tuned & own & tuned & own & tuned & own & tuned & own & tuned & own & tuned \\', ...
     '\midrule'};
for m = 1:M
    v = zeros(1, 2 * numel(G));
    for g = 1:numel(G)
        v(2 * g - 1) = mean(P0(G{g}, m), 'omitnan');
        v(2 * g) = mean(P1(G{g}, m), 'omitnan');
    end
    L{end + 1} = sprintf('%s & %s & %d & %d \\\\', methods{m}, strjoin(fmt_row(v, ones(1, numel(v))), ' & '), ...
                         sum(best0(:, m)), sum(best1(:, m))); %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines([base '.tex'], L);

% every setting: Pcorr with the tuned rules (largest in bold)
L = {'% Table S15 (continued). Pcorr (%) of every method with its rule chosen in each setting on 200', ...
     '% independent pre-test data sets; the largest Pcorr of each setting in bold.', ...
     ['\begin{tabular}{lrrrr' repmat('r', 1, M) '}'], '\toprule', ...
     sprintf('Case & $n$ & $p$ & $\\rho$ & CR & %s \\\\', strjoin(methods, ' & ')), '\midrule'};
for k = 1:nc
    c = fmt_row(P1(k, :), ones(1, M));
    for m = find(best1(k, :)), c{m} = ['\textbf{' c{m} '}']; end
    L{end + 1} = sprintf('%s & %d & %d & %.2f & %d\\%% & %s \\\\', C(k).case_, C(k).n, C(k).p, ...
                         C(k).rho, round(100 * C(k).cr), strjoin(c, ' & ')); %#ok<AGROW>
    if k < nc && C(k + 1).case_ ~= C(k).case_, L{end + 1} = '\midrule'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines(fullfile(o.out, 'tableS15_tuned_settings.tex'), L);
fprintf('written %s.tex, %s_settings.tex and .csv\n', base, base);
end
