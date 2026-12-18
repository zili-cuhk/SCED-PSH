function TableS12(mode)
%TABLES12  Supplementary Table S12: selection under three common tuning criteria.
%
%   TableS12            writes output/tableS12_common_criteria.tex and .csv
%   TableS12('check')   the same on 2 replications of a few settings (results/check)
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
        d9 = s.beta_crit(:, :, 1) - s.beta_hat;
        R{k}.check_main = [R{k}.check_main(1); max(abs(d9(:))); R{k}.check_main(2:end)];
    end
else
    warning('TableS12:lselo', 'LSELO results (beta_crit) missing for some settings; LSELO left out');
end
methods = R{1}.methods;
crit = R{1}.crit;
M = numel(methods);
def = sced_default_cfg();
lab = {'(9)', 'BIC', 'EBIC (xi = 1)', sprintf('EBIC (xi = %g)', def.ebic_xi)};
labtex = {'(9)', 'BIC', 'EBIC, $\xi=1$', sprintf('EBIC, $\\xi=%g$', def.ebic_xi)};
own = [4, ones(1, M - 1)];
nq = @(m) 3 + (m == 1);
for k = 1:numel(R)
    if isfield(R{k}, 'beta_sced_default') && isfield(R{k}, 'xi_default') && R{k}.xi_default == def.ebic_xi
        R{k}.beta_def = R{k}.beta_sced_default;
    else
        sd = load(fullfile(o.sim, [R{k}.tag '_arrays.mat']), 'beta_hat');
        R{k}.beta_def = sd.beta_hat(:, 1:size(R{k}.beta, 2));
    end
end

nc = numel(R);
PC = nan(nc, M, 4);  FP = PC;  FN = PC;  MSE = PC;
cs = repmat(' ', nc, 1);  pp = zeros(nc, 1);
T = cell(0, 13);
worst = 0;
for k = 1:nc
    a = R{k};
    cs(k) = a.case_;  pp(k) = a.p;
    if any(~isnan(a.check_main)), worst = max(worst, max(a.check_main(~isnan(a.check_main)))); end
    for m = 1:M
        for q = 1:nq(m)
            if q == 4, Bq = a.beta_def; else, Bq = a.beta(:, :, m, q); end
            s = sel_metrics(Bq, a.truth, a.act, a.rho);
            PC(k, m, q) = s.Pcorr;  FP(k, m, q) = s.FP;  FN(k, m, q) = s.FN;  MSE(k, m, q) = s.MSE;
            T(end + 1, :) = {a.cell, a.case_, a.n, a.p, a.rho, round(100 * a.target_cr), methods{m}, ...
                             lab{q}, q == own(m), s.Pcorr, s.FP, s.FN, s.MSE};  %#ok<AGROW>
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

avg = @(X, rows) mean(X(rows), 'omitnan');
L = {'% Table S12. Selection by SCED and the competing methods, each tuned on its own path by the', ...
     sprintf(['%% criterion (9), the BIC and the EBIC with xi = 1, SCED also by its default rule (EBIC with ' ...
              'xi = %g) (* the own rule: SCED default, others Tables 1-2).'], def.ebic_xi), ...
     sprintf('%% Averages over the settings of Tables 1-2 (%d settings).', nc), ...
     '\begin{tabular}{llrrrrrrrr}', '\toprule', ...
     ' & & \multicolumn{4}{c}{Case A} & \multicolumn{4}{c}{Case B} \\', ...
     '\cmidrule(lr){3-6}\cmidrule(lr){7-10}', ...
     ' & & \multicolumn{2}{c}{Pcorr (\%)} & & & \multicolumn{2}{c}{Pcorr (\%)} & & \\', ...
     '\cmidrule(lr){3-4}\cmidrule(lr){7-8}', ...
     'Method & Criterion & $p=10$ & $p=40$ & FP & FN & $p=10$ & $p=40$ & FP & FN \\', '\midrule'};
for m = 1:M
    for q = 1:nq(m)
        v = [];
        for c = 'AB'
            rA = (cs == c);
            v = [v, avg(PC(:, m, q), rA & pp == 10), avg(PC(:, m, q), rA & pp == 40), ...
                 avg(FP(:, m, q), rA), avg(FN(:, m, q), rA)];  %#ok<AGROW>
        end
        if q == 1, name = methods{m}; else, name = ''; end
        cl = labtex{q};
        if q == own(m), cl = [cl '\textsuperscript{*}']; end
        L{end + 1} = sprintf('%s & %s & %s \\\\', name, cl, ...
                             strjoin(fmt_row(v, [1 1 3 3 1 1 3 3]), ' & '));  %#ok<AGROW>
    end
    if m < M, L{end + 1} = '\addlinespace'; end  %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines([base '.tex'], L);
fprintf('written %s.tex and .csv\n', base);
end
