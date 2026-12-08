function TableS6(mode)
%TABLES6  Supplementary Table S6: pilot study for SCED's criterion and candidate set
%   (Supplementary Section S3.4).
%
%   The pilot data are independent of those of the simulation study: in each of cells 1-44 of
%   PAPER_CELLS, 40 data sets from substreams 201-240 of the cell's random-number stream (the
%   simulation study uses substreams 1-200), generated from cause-specific hazards (design 'csh'
%   of REPRO_SETUP; results in results/csh/pilot).  The rule chosen here is used unchanged for the
%   data from the PSH model of Section 3.1.  SCED is fitted on the full 6 x 8 grid of
%   PILOT_FULL_GRID (RUN_PILOT_CELL).  Criteria: the criterion of the original code (SCED_IC,
%   eq. (9)) and the EBIC of eq. (10) with xi = 0 (the usual BIC), 0.5, 0.75 and 1 (SCED_EBIC).
%   Candidate sets: the points (gamma, kappa) of the grid with kappa <= kmax and gamma <= gmax,
%   kmax in {0.05, 0.07, 0.10, 0.20} and gmax the 3rd, 4th, 5th or 6th (largest) value of the
%   gamma grid.  In every pilot data set the pair with the smallest criterion value within the
%   set is selected, as in SCED_TUNE, on the same fits.  Rule: the combination with the highest
%   Pcorr averaged over the settings of Tables 1-2 (cells 13-44; ties: the larger set); it is the
%   default of SCED_DEFAULT_CFG.  Also reported: the average over all 44 settings, Cases A and B,
%   p >= 100, and the hardest settings (Case A, n = 300, 45% censoring).
%
%   TableS6            writes output/tableS6_pilot_grid.tex (for every criterion its best
%                      candidate set and the full grid), tableS6_pilot_grid.csv (every criterion
%                      and candidate set) and tableS6_pilot_choice.txt
%   TableS6('check')   the same code on 2 data sets of a few settings (results/check)
%
%   Computation: RUN_PILOT_CELL in cells 1-44; about 10 minutes from scratch on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode, 'csh');                          % the pilot data: cause-specific hazards
run_units(o, 'pilot', 1:44);
res_dir = o.sim;
out_dir = o.out;
files = dir(fullfile(res_dir, 'pilot', '*_pilot.mat'));
if isempty(files)
    error('TableS6:noFiles', 'No pilot results in %s.', fullfile(res_dir, 'pilot'));
end
cells = cell(numel(files), 1);
for i = 1:numel(files)
    cells{i} = load(fullfile(files(i).folder, files(i).name));
end
[~, ord] = sort(cellfun(@(a) a.cell, cells));
cells = cells(ord);
nc = numel(cells);

crit_name = {'IC of the original code', 'BIC (EBIC, xi = 0)', 'EBIC, xi = 0.5', 'EBIC, xi = 0.75', ...
             'EBIC, xi = 1'};
crit_xi = [NaN 0 0.5 0.75 1];
gg = pilot_full_grid();
gg = gg(:);
kmax_list = [0.05 0.07 0.10 0.20];
gidx_list = [3 4 5 6];
[KM, GI, CI] = ndgrid(kmax_list, gidx_list, 1:numel(crit_xi));
ns = numel(KM);

pc = nan(nc, ns); fpm = nan(nc, ns); fnm = nan(nc, ns); npts = zeros(ns, 1);
for i = 1:nc
    a = cells{i};
    n = a.n;  p = a.p;
    dense = ~isfinite(a.path_ic);                         % abandoned fits (SCED_TUNE)
    if isfield(a, 'path_loss')
        loss = a.path_loss;
    else
        loss = 2 * (a.path_ic - a.path_df * log(n) / n);
    end
    N = size(loss, 2);
    for c = 1:numel(crit_xi)
        if isnan(crit_xi(c))
            C = sced_ic(loss, a.path_df, n, p);
        else
            C = sced_ebic(loss, a.path_df, n, p, crit_xi(c));
        end
        C(dense) = inf;
        for s = find(CI(:) == c)'
            kmax = KM(s); gmax = gg(GI(s));
            mask = a.path_kappa(:) <= kmax + 1e-12 & a.path_gamma(:) <= gmax * (1 + 1e-9);
            npts(s) = nnz(mask);
            idx = find(mask)';
            ok = false(1, N); fp = nan(1, N); fn = nan(1, N);
            for r = 1:N
                best = inf; bi = 0;
                for k = idx                               % same rule as SCED_TUNE
                    if C(k, r) < best - 1e-12
                        best = C(k, r); bi = k;
                    end
                end
                if bi > 0
                    fp(r) = a.path_fp(bi, r); fn(r) = a.path_fn(bi, r);
                    ok(r) = fp(r) == 0 && fn(r) == 0;
                end
            end
            pc(i, s) = 100 * mean(ok);
            fpm(i, s) = mean(fp, 'omitnan');
            fnm(i, s) = mean(fn, 'omitnan');
        end
    end
end

id = cellfun(@(a) a.cell, cells);
p = cellfun(@(a) a.p, cells);
n = cellfun(@(a) a.n, cells);
cr = cellfun(@(a) round(100 * a.target_cr), cells);
caseA = cellfun(@(a) strcmp(a.case_, 'A'), cells);
main = id >= 13 & id <= 44;
avg = @(rows) mean(pc(rows, :), 1)';
T = table(crit_name(CI(:))', crit_xi(CI(:))', KM(:), gg(GI(:)), npts, avg(main), avg(true(nc, 1)), ...
          avg(main & caseA), avg(main & ~caseA), avg(p >= 100), avg(main & caseA & n == 300 & cr == 45), ...
          mean(fpm(main, :), 1)', mean(fnm(main, :), 1)', ...
          'VariableNames', {'criterion', 'xi', 'kappa_max', 'gamma_max', 'points', 'Pcorr_tables12', ...
                            'Pcorr_all', 'Pcorr_caseA', 'Pcorr_caseB', 'Pcorr_p_ge_100', ...
                            'Pcorr_A_n300_cr45', 'FP', 'FN'});
top = max(T.Pcorr_tables12);
cand = find(abs(T.Pcorr_tables12 - top) < 1e-9);
[~, j] = max(T.points(cand));
chosen = cand(j);
T.chosen = false(ns, 1);
T.chosen(chosen) = true;

writetable(T, fullfile(out_dir, 'tableS6_pilot_grid.csv'));
ref = find(isnan(T.xi) & T.kappa_max == max(kmax_list) & T.gamma_max == gg(end));   % original criterion, full grid
nrep = size(cells{1}.path_ic, 2);
msg = sprintf(['pilot study: %d settings, %d data sets each (substreams %d-%d); chosen: %s, ' ...
               'kappa <= %g, gamma <= %.4g (%d grid points); average Pcorr over the settings of ' ...
               'Tables 1-2 %.1f%% (criterion of the original code on the full grid: %.1f%%); ' ...
               'Case A, n = 300, 45%% censoring: %.1f%% (%.1f%%)'], nc, nrep, ...
              min(cells{1}.substreams), max(cells{1}.substreams), T.criterion{chosen}, ...
              T.kappa_max(chosen), T.gamma_max(chosen), T.points(chosen), T.Pcorr_tables12(chosen), ...
              T.Pcorr_tables12(ref), T.Pcorr_A_n300_cr45(chosen), T.Pcorr_A_n300_cr45(ref));
write_lines(fullfile(out_dir, 'tableS6_pilot_choice.txt'), {msg});

% Table S6: for every criterion its best candidate set (rule above) and the full grid
crit_tex = {'(9)', 'BIC ($\xi=0$)', 'EBIC, $\xi=0.5$', 'EBIC, $\xi=0.75$', 'EBIC, $\xi=1$'};
L = {'% Table S6. Pilot study (Supplementary Section S3.4): for every criterion, the candidate set', ...
     '% {kappa <= kappa_max, gamma <= gamma_max} with the highest Pcorr averaged over the settings of', ...
     '% Tables 1-2, and the full grid.  Pcorr (%) averaged over the settings of Tables 1-2, over all', ...
     '% settings, over Cases A and B of Tables 1-2, over p >= 100 and over Case A with n = 300 and 45%', ...
     '% censoring (Hardest); FP and FN averaged over the settings of Tables 1-2.  *: the rule used for SCED.', ...
     '\begin{tabular}{lrrrrrrrrrrr}', '\toprule', ...
     ' & & & & \multicolumn{6}{c}{Pcorr (\%)} & & \\', '\cmidrule(lr){5-10}', ...
     ['Criterion & $\kappa_{\max}$ & $\gamma_{\max}$ & Pairs & T.~1--2 & All & A & B & $p\ge100$ & ' ...
      'Hardest & FP & FN \\'], '\midrule'};
for c = 1:numel(crit_xi)
    if c > 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
    rows = find(CI(:) == c);
    [~, jb] = max(T.Pcorr_tables12(rows) + 1e-6 * T.points(rows));
    full = rows(T.kappa_max(rows) == max(kmax_list) & T.gamma_max(rows) == gg(end));
    for s = reshape(unique([rows(jb); full], 'stable'), 1, [])
        name = crit_tex{c};
        if T.chosen(s)
            if name(end) == '$', name = [name(1:end - 1) '^\ast$']; else, name = [name '${}^\ast$']; end
        end
        L{end + 1} = sprintf(['%s & %.2f & %.4f & %d & %.1f & %.1f & %.1f & %.1f & %.1f & %.1f & ' ...
                              '%.3f & %.3f \\\\'], name, T.kappa_max(s), T.gamma_max(s), T.points(s), ...
                             T.Pcorr_tables12(s), T.Pcorr_all(s), T.Pcorr_caseA(s), T.Pcorr_caseB(s), ...
                             T.Pcorr_p_ge_100(s), T.Pcorr_A_n300_cr45(s), T.FP(s), T.FN(s)); %#ok<AGROW>
    end
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines(fullfile(out_dir, 'tableS6_pilot_grid.tex'), L);
fprintf('%s\n', msg);
disp(T(T.chosen | (isnan(T.xi) & T.kappa_max == max(kmax_list)), :));
fprintf('written %s (tableS6_pilot_grid.tex/.csv, tableS6_pilot_choice.txt)\n', out_dir);
end
