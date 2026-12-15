function TableS12(mode)
%TABLES12  Supplementary Table S12: SCED and the competing methods with a tuning parameter, each
%   tuned on its own path by three common criteria (Supplementary Section S3.8), on the data sets
%   of Tables 1-2 (cells 13-44 of PAPER_CELLS, data from the PSH model, 200 replications):
%     (9)   the criterion used for the competing methods in Tables 1-2, -l_n/n + df log(n)/n
%     BIC   -l_n/n + df log(n)/(2n)                       (eq. 10 with xi = 0, halved)
%     EBIC  -l_n/n + df {log(n) + 2 log(p)}/(2n)          (eq. 10 with xi = 1, halved: SCED's
%                                                          default rule)
%   df = number of nonzero coefficients.  SCED uses its default candidate set (kappa <= 0.07).
%   MIC has no tuning parameter and is left out.  LSELO is tuned by the three criteria on its mu
%   path in its run of Tables 1-2 (RUN_COMPETITORS_CELL, beta_crit: the same data sets and path).
%   Each method's own rule (EBIC for SCED, (9) for the others) reproduces its run with that rule
%   (SCED: the default rule, RUN_SCED_CELL; the others: Tables 1-2); this is checked when those
%   results are in results/.
%
%   TableS12            writes output/tableS12_common_criteria.tex and .csv (every setting)
%   TableS12('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_CRIT_CELL in the 32 settings of Tables 1-2, about 40 minutes on one core, and
%   LSELO's runs of Tables 1-2 (RUN_COMPETITORS_CELL).
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'crit', ids);
run_units(o, 'comp', ids);
cdir = fullfile(o.sim, 'crit');
d = dir(fullfile(cdir, 'cell*_crit.mat'));
if isempty(d)
    error('TableS12:noFiles', 'no results (cell*_crit.mat) in %s', cdir);
end
R = cell(numel(d), 1);
for k = 1:numel(d)
    R{k} = load(fullfile(d(k).folder, d(k).name));
end
% LSELO from its runs of Tables 1-2, placed after SCED as in Tables 1-2 (left out, with a warning,
% unless it is available for every setting)
L3 = cell(numel(R), 1);
for k = 1:numel(R)
    f = fullfile(o.sim, ['LSELO_' R{k}.tag '_arrays.mat']);
    if exist(f, 'file') == 2
        s = load(f);
        if isfield(s, 'beta_crit') && size(s.beta_crit, 2) == size(R{k}.beta, 2)
            L3{k} = s;
        end
    end
end
if all(~cellfun(@isempty, L3))
    for k = 1:numel(R)
        s = L3{k};
        B = R{k}.beta;
        R{k}.beta = cat(3, B(:, :, 1, :), reshape(s.beta_crit, size(B, 1), size(B, 2), 1, 3), ...
                        B(:, :, 2:end, :));
        R{k}.methods = [R{k}.methods(1), {'LSELO'}, R{k}.methods(2:end)];
        d9 = s.beta_crit(:, :, 1) - s.beta_hat;                 % own rule (9) vs its run
        R{k}.check_main = [R{k}.check_main(1); max(abs(d9(:))); R{k}.check_main(2:end)];
    end
else
    warning('TableS12:lselo', 'LSELO results (beta_crit) missing for some settings; LSELO left out');
end
methods = R{1}.methods;
crit = R{1}.crit;
M = numel(methods);
lab = {'(9)', 'BIC', 'EBIC'};
own = [3, ones(1, M - 1)];

% every setting
nc = numel(R);
PC = nan(nc, M, 3);  FP = PC;  FN = PC;  MSE = PC;
cs = repmat(' ', nc, 1);  pp = zeros(nc, 1);
T = cell(0, 13);
worst = 0;
for k = 1:nc
    a = R{k};
    cs(k) = a.case_;  pp(k) = a.p;
    if any(~isnan(a.check_main)), worst = max(worst, max(a.check_main(~isnan(a.check_main)))); end
    for m = 1:M
        for q = 1:3
            s = sel_metrics(a.beta(:, :, m, q), a.truth, a.act, a.rho);
            PC(k, m, q) = s.Pcorr;  FP(k, m, q) = s.FP;  FN(k, m, q) = s.FN;  MSE(k, m, q) = s.MSE;
            T(end + 1, :) = {a.cell, a.case_, a.n, a.p, a.rho, round(100 * a.target_cr), methods{m}, ...
                             lab{q}, q == own(m), s.Pcorr, s.FP, s.FN, s.MSE}; %#ok<AGROW>
        end
    end
end
fprintf('own rule vs the run with the own rule: largest difference of the estimates %.3g\n', worst);
if o.check && worst > 1e-8
    error('TableS12:check', 'the own rule of a method does not reproduce its run with that rule');
end
base = fullfile(o.out, 'tableS12_common_criteria');
write_csv([base '.csv'], {'cell', 'Case', 'n', 'p', 'rho', 'censoring', 'method', 'criterion', ...
                          'own_rule', 'Pcorr', 'FP', 'FN', 'MSE'}, T);

% summary: Pcorr by p, FP and FN over all settings of the case
avg = @(X, rows) mean(X(rows), 'omitnan');
L = {'% Table S12. Selection by SCED and the competing methods, each tuned on its own path by the', ...
     '% criterion (9), the BIC and the EBIC with xi = 1 (* the own rule: SCED default, others Tables 1-2).', ...
     sprintf('%% Averages over the settings of Tables 1-2 (%d settings).', nc), ...
     '\begin{tabular}{llrrrrrrrr}', '\toprule', ...
     ' & & \multicolumn{4}{c}{Case A} & \multicolumn{4}{c}{Case B} \\', ...
     '\cmidrule(lr){3-6}\cmidrule(lr){7-10}', ...
     ' & & \multicolumn{2}{c}{Pcorr (\%)} & & & \multicolumn{2}{c}{Pcorr (\%)} & & \\', ...
     '\cmidrule(lr){3-4}\cmidrule(lr){7-8}', ...
     'Method & Criterion & $p=10$ & $p=40$ & FP & FN & $p=10$ & $p=40$ & FP & FN \\', '\midrule'};
for m = 1:M
    for q = 1:3
        v = [];
        for c = 'AB'
            rA = (cs == c);
            v = [v, avg(PC(:, m, q), rA & pp == 10), avg(PC(:, m, q), rA & pp == 40), ...
                 avg(FP(:, m, q), rA), avg(FN(:, m, q), rA)]; %#ok<AGROW>
        end
        if q == 1, name = methods{m}; else, name = ''; end
        cl = lab{q};
        if q == own(m), cl = [cl '\textsuperscript{*}']; end
        L{end + 1} = sprintf('%s & %s & %s \\\\', name, cl, ...
                             strjoin(fmt_row(v, [1 1 3 3 1 1 3 3]), ' & ')); %#ok<AGROW>
    end
    if m < M, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines([base '.tex'], L);
fprintf('written %s.tex and .csv\n', base);
end
