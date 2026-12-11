function TableS3(mode)
%TABLES3  Supplementary Table S3: selection frequencies (%) of the active coefficients beta_1,
%   beta_2 and beta_6 by SCED in Case A over the 200 replications, the settings of Table 3.  The
%   smallest frequency in Case B (the note of the table: every active coefficient was selected in
%   every replication) is printed and written to the .tex file as a comment.
%
%   TableS3            writes output/tableS3_selfreq_caseA.tex and .csv
%   TableS3('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED with the tuning rule of each setting (RUN_MAIN_CELL) in the 32 settings of
%   Tables 1-2; about 15 minutes from scratch on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'main', paper_cell_ids('main'));
C = load_cells(o.main);
coefs = [1 2 6];
blocks = [0.25 10; 0.25 40; 0.5 10; 0.5 40];
ns = [300 500];
L = {'% Table S3. Selection frequencies (%) of the active coefficients by SCED in Case A, the settings of Table 3.', ...
     '\begin{tabular}{rllrrr}', '\toprule', ...
     '$n$ & $(\rho,p)$ & CR & $\beta_1$ & $\beta_2$ & $\beta_6$ \\', '\midrule'};
T = cell(0, 9);
for i = 1:numel(ns)
    if i > 1, L{end + 1} = '\midrule'; end %#ok<AGROW>
    first = true;
    for b = 1:size(blocks, 1)
        for cr = [0.25 0.45]
            k = find_cell(C, 'A', ns(i), blocks(b, 2), blocks(b, 1), cr);
            if isempty(k), continue; end
            fr = 100 * mean(C(k).a.beta_hat(coefs, :) ~= 0, 2)';
            if first, nl = sprintf('%d', ns(i)); first = false; else, nl = ''; end
            if cr == 0.25, bl = sprintf('$(%g, %d)$', blocks(b, 1), blocks(b, 2)); else, bl = ''; end
            L{end + 1} = sprintf('%s & %s & %d\\%% & %.1f & %.1f & %.1f \\\\', nl, bl, round(100 * cr), fr); %#ok<AGROW>
            T(end + 1, :) = {'A', ns(i), blocks(b, 1), blocks(b, 2), round(100 * cr), fr(1), fr(2), fr(3), ...
                             size(C(k).a.beta_hat, 2)}; %#ok<AGROW>
        end
    end
end
% Case B (note of the table)
kB = find([C.case_] == 'B' & [C.cell] >= 13 & [C.cell] <= 44);
minB = NaN;
for k = kB
    minB = min(minB, min(100 * mean(C(k).a.beta_hat(coefs, :) ~= 0, 2)));
end
L{1} = sprintf('%s Case B: smallest selection frequency %.1f%% (%d settings).', L{1}, minB, numel(kB));
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS3_selfreq_caseA');
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'rho', 'p', 'CR', 'beta1', 'beta2', 'beta6', 'replications'}, T);
fprintf('Case B: smallest selection frequency of an active coefficient %.1f%% (%d settings)\n', minB, numel(kB));
fprintf('written %s.tex and .csv\n', base);
end
