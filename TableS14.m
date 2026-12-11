function TableS14(mode)
%TABLES14  Supplementary Table S14: three sandwich standard errors for the active coefficients
%   beta_1, beta_2 and beta_6 in Case A (Supplementary Section S3.10), on the SCED fits of Table 3,
%   with the rule chosen for each setting (RUN_MAIN_CELL; cells 13-16, 21-24, 29-32, 37-40 of
%   PAPER_CELLS, data from the PSH model, 200 replications):
%     LQA    the curvature of the local quadratic approximation (the standard errors of Table 3)
%     EE     the Jacobian of the penalized estimating equation
%     Refit  an unpenalized PSH refit on the selected set and its Fine-Gray sandwich
%   all with the IPCW correction (RUN_SE_CELL).  For each coefficient, over the replications in
%   which it was selected: SD (empirical standard deviation of the SCED estimates, or of the
%   refitted estimates for Refit), ASE (average standard error), ASE/SD and CP (coverage of the
%   95% Wald interval for the true coefficient).  The table averages over (rho, p) and the three
%   coefficients for each n and censoring rate; CP range = smallest and largest coverage.
%
%   TableS14            writes output/tableS14_sandwich.tex and .csv (every setting and coefficient)
%   TableS14('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_SE_CELL in the 16 settings of Case A (and RUN_MAIN_CELL if missing); a few
%   minutes on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main', 'A');
run_units(o, 'main', ids);
run_units(o, 'se', ids);
sdir = o.se;
d = dir(fullfile(sdir, 'cell*_se.mat'));
if isempty(d)
    error('TableS14:noFiles', 'no results (cell*_se.mat) in %s', sdir);
end
types = {'LQA', 'EE', 'Refit'};
coefs = [1 2 6];
T = cell(0, 13);
G = zeros(0, 3);                       % n, censoring rate, type of each row of X
X = zeros(0, 4);                       % SD, ASE, ASE/SD, CP
worst = 0;  nbad = 0;  nsel = 0;
for k = 1:numel(d)
    a = load(fullfile(d(k).folder, d(k).name));
    worst = max([worst, a.check_se, a.check_cr]);
    for j = coefs
        t0 = a.truth(j);
        sel = a.beta_hat(j, :) ~= 0;
        nsel = nsel + sum(sel);
        nbad = nbad + sum(sel & isnan(a.se_ee(j, :)));
        for q = 1:3
            switch q
                case 1, b = a.beta_hat(j, sel);  s = a.se_lqa(j, sel);
                case 2, b = a.beta_hat(j, sel);  s = a.se_ee(j, sel);
                case 3, b = a.beta_refit(j, sel);  s = a.se_refit(j, sel);
            end
            ok = ~isnan(b) & ~isnan(s);
            b = b(ok);  s = s(ok);
            if numel(b) < 2
                v = [NaN NaN NaN NaN];
            else
                sdv = std(b);
                cp = mean(b - 1.96 * s <= t0 & b + 1.96 * s >= t0);
                v = [sdv, mean(s), mean(s) / sdv, cp];
            end
            X(end + 1, :) = v; %#ok<AGROW>
            G(end + 1, :) = [a.n, round(100 * a.target_cr), q]; %#ok<AGROW>
            T(end + 1, :) = {a.cell, a.n, a.p, a.rho, round(100 * a.target_cr), sprintf('beta%d', j), ...
                             types{q}, mean(sel), numel(b), v(1), v(2), v(3), v(4)}; %#ok<AGROW>
        end
    end
end
fprintf(['checks: largest difference of the LQA standard errors from Table 3 and of the censoring ' ...
         'rates %.3g; EE variance not positive in %d of %d selected coefficients\n'], worst, nbad, nsel);
if o.check && worst > 1e-8
    error('TableS14:check', 'the LQA standard errors or the data differ from those of Table 3');
end
base = fullfile(o.out, 'tableS14_sandwich');
write_csv([base '.csv'], {'cell', 'n', 'p', 'rho', 'censoring', 'coefficient', 'sandwich', ...
                          'selected', 'replications', 'SD', 'ASE', 'ratio', 'CP'}, T);

L = {'% Table S14. Three sandwich standard errors for the active coefficients in Case A, over the', ...
     '% replications in which the coefficient was selected; averages over (rho, p) and beta_1,', ...
     '% beta_2, beta_6.', ...
     sprintf('%% EE: variance not positive in %d of %d selected coefficients (excluded).', nbad, nsel), ...
     '\begin{tabular}{rrlrrrrr}', '\toprule', ...
     '$n$ & CR & Sandwich & SD & ASE & ASE/SD & CP & CP range \\', '\midrule'};
for n = [300 500]
    for cr = [25 45]
        first = true;
        for q = 1:3
            r = G(:, 1) == n & G(:, 2) == cr & G(:, 3) == q;
            if ~any(r), continue; end
            Y = X(r, :);
            mm = mean(Y, 1, 'omitnan');
            rng = sprintf('%s--%s', f2(min(Y(:, 4)), 3), f2(max(Y(:, 4)), 3));
            if first, c1 = sprintf('%d', n);  c2 = sprintf('%d\\%%', cr);  first = false;
            else, c1 = '';  c2 = ''; end
            L{end + 1} = sprintf('%s & %s & %s & %s & %s \\\\', c1, c2, types{q}, ...
                                 strjoin(fmt_row(mm, [3 3 2 3]), ' & '), rng); %#ok<AGROW>
        end
        if ~first, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
    end
end
if strcmp(L{end}, '\addlinespace'), L(end) = []; end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines([base '.tex'], L);
fprintf('written %s.tex and .csv\n', base);
end
