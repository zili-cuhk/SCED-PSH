function TableS18(mode)
%TABLES18  Supplementary Table S18: how SCED, LSELO and GSELO arrive at their selected sets
%   (Supplementary Section S3.13), in the 32 settings of Tables 1-2 (cells 13-44 of PAPER_CELLS;
%   data from the PSH model; 200 replications).  All three start from the same initial value b0,
%   the unpenalized PSH estimate (SCED_INIT).  Columns:
%     First sweep   SCED (default rule): % of data sets in which the support after the first sweep
%                   of Algorithm 1 at the selected (gamma, kappa) is the final support (RUN_SI_CELL)
%     Top-k         % of data sets in which the selected set consists of the k covariates with the
%                   largest |b0_j|, k the size of the selected set (k = 0 included), for SCED,
%                   LSELO and GSELO (their runs of Tables 1-2)
%     Pcorr         % of data sets in which the selected set is the true one (as in Tables 1-2)
%
%   TableS18            writes output/tableS18_selection_course.tex and .csv
%   TableS18('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: RUN_SI_CELL (Table S17) and the competing methods of Tables 1-2
%   (RUN_COMPETITORS_CELL), computed first if missing.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'si', ids);
run_units(o, 'comp', ids);
if o.check, ids = intersect(ids, o.cells); end
cases = 'AB';
meth = {'LSELO', 'GSELO'};
L = {'% Table S18. Support after the first sweep of SCED, and selected sets made of the largest initial coefficients.', ...
     '\begin{tabular}{rrrrrrrrrrr}', '\toprule', ...
     ' & & & & \multicolumn{3}{c}{SCED} & \multicolumn{2}{c}{LSELO} & \multicolumn{2}{c}{GSELO} \\', ...
     '\cmidrule(lr){5-7}\cmidrule(lr){8-9}\cmidrule(lr){10-11}', ...
     '$n$ & $p$ & $\rho$ & CR & First sweep & Top-$k$ & Pcorr & Top-$k$ & Pcorr & Top-$k$ & Pcorr \\', ...
     '\midrule'};
T = cell(0, 13);
for ci = 1:2
    L{end + 1} = sprintf('\\multicolumn{11}{l}{\\textit{Case %s}} \\\\', cases(ci)); %#ok<AGROW>
    for n = [300 500]
        for p = [10 40]
            for rho = [0.25 0.5]
                for cr = [0.25 0.45]
                    id = [];
                    for k = ids
                        c = paper_cells(k);
                        if c.case_ == cases(ci) && c.n == n && c.p == p && abs(c.rho - rho) < 1e-9 && abs(c.cr - cr) < 1e-9
                            id = k;
                        end
                    end
                    if isempty(id), continue; end
                    cc = paper_cells(id);
                    f = unit_files(o, 'si', id);
                    a = load(f{1});
                    ok = a.fitok;
                    act = false(a.p, 1);  act(a.act) = true;
                    v = nan(1, 7);
                    fin = a.beta_hat ~= 0;
                    v(1) = 100 * mean(all(a.supp1(:, ok) == fin(:, ok), 1));
                    v(2) = 100 * mean(topk(a.beta_hat(:, ok), a.beta_init(:, ok)));
                    v(3) = 100 * mean(all(fin(:, ok) == act, 1));
                    for mi = 1:2
                        g = fullfile(o.sim, [meth{mi} '_' cc.tag '_arrays.mat']);
                        if exist(g, 'file') ~= 2, continue; end
                        s = load(g, 'beta_hat');
                        Bm = s.beta_hat(:, 1:a.N);
                        v(2 + 2 * mi) = 100 * mean(topk(Bm, a.beta_init));
                        v(3 + 2 * mi) = 100 * mean(all((Bm ~= 0) == act, 1));
                    end
                    L{end + 1} = sprintf('%d & %d & %.2f & %d & %s \\\\', n, p, rho, round(100 * cr), ...
                        strjoin(fmt_row(v, ones(1, 7)), ' & ')); %#ok<AGROW>
                    T(end + 1, :) = [{cases(ci), n, p, rho, round(100 * cr), id}, num2cell(v)]; %#ok<AGROW>
                end
            end
        end
    end
    if ci == 1, L{end + 1} = '\addlinespace'; end %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS18_selection_course');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'p', 'rho', 'cr', 'cell', 'sced_first_sweep_pct', ...
                          'sced_topk_pct', 'sced_pcorr', 'lselo_topk_pct', 'lselo_pcorr', ...
                          'gselo_topk_pct', 'gselo_pcorr'}, T);
fprintf('written %s.tex and .csv\n', base);
end


function y = topk(B, B0)
% true for the columns whose nonzero set is the set of the k largest |B0|, k its size
y = false(1, size(B, 2));
for r = 1:size(B, 2)
    s = B(:, r) ~= 0;
    k = sum(s);
    if k == 0 || k == size(B, 1)
        y(r) = true;
    else
        y(r) = min(abs(B0(s, r))) > max(abs(B0(~s, r)));
    end
end
end
