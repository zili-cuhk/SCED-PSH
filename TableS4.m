function TableS4(mode)
%TABLES4  Supplementary Table S4: as Table S3, for the larger-dimensional settings of Table S2
%   (Case A; rho = 0.25; 45% censoring; n = 300 with p = 100, 200, 400 and n = 500 with p = 200,
%   400, 600).  The smallest frequency in Case B (the caption of Table S2: every active
%   coefficient was selected in every replication) is printed and written to the .tex file as a
%   comment.
%
%   TableS4            writes output/tableS4_selfreq_large_p.tex and .csv
%   TableS4('check')   the same code on 2 replications, n = 300 and p = 100 only (results/check)
%
%   Computation: SCED with the tuning rule of each setting (RUN_MAIN_CELL, block-coordinate
%   update) in cells 1-12 of PAPER_CELLS, shared with Figure 3 and Tables S2 and S16; about two
%   hours from scratch on one core (the pre-test data included).
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'main', paper_cell_ids('large'));
C = load_cells(o.main);
coefs = [1 2 6];
plist = {[100 200 400], [200 400 600]};
ns = [300 500];
L = {'% Table S4. Selection frequencies (%) of the active coefficients by SCED in Case A, the settings of Table S2.', ...
     '\begin{tabular}{rrrrr}', '\toprule', ...
     '$n$ & $p$ & $\beta_1$ & $\beta_2$ & $\beta_6$ \\', '\midrule'};
T = cell(0, 8);
for i = 1:numel(ns)
    if i > 1, L{end + 1} = '\midrule'; end %#ok<AGROW>
    first = true;
    for q = 1:numel(plist{i})
        k = find_cell(C, 'A', ns(i), plist{i}(q), 0.25, 0.45);
        if isempty(k), continue; end
        fr = 100 * mean(C(k).a.beta_hat(coefs, :) ~= 0, 2)';
        if first, nl = sprintf('%d', ns(i)); first = false; else, nl = ''; end
        L{end + 1} = sprintf('%s & %d & %.1f & %.1f & %.1f \\\\', nl, plist{i}(q), fr); %#ok<AGROW>
        T(end + 1, :) = {'A', ns(i), 0.25, plist{i}(q), 45, fr(1), fr(2), fr(3)}; %#ok<AGROW>
    end
end
% Case B (caption of Table S2)
kB = find([C.case_] == 'B' & [C.p] >= 100);
minB = NaN;
for k = kB
    minB = min(minB, min(100 * mean(C(k).a.beta_hat(coefs, :) ~= 0, 2)));
end
L{1} = sprintf('%s Case B: smallest selection frequency %.1f%% (%d settings).', L{1}, minB, numel(kB));
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS4_selfreq_large_p');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'rho', 'p', 'CR', 'beta1', 'beta2', 'beta6'}, T);
fprintf('Case B: smallest selection frequency of an active coefficient %.1f%% (%d settings)\n', minB, numel(kB));
fprintf('written %s.tex and .csv\n', base);
end
