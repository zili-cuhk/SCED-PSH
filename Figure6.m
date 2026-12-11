function Figure6(mode)
%FIGURE6  Figure 6 of the paper: computing time per data set of the eight methods over the first
%   R = 100 replications, Case A, rho = 0.25, 25% censoring, (n, p) = (300, 10), (300, 40),
%   (500, 10), (500, 40).  SCED's time (with the tuning rule of the setting, RUN_MAIN_CELL)
%   includes its initial value and the fits on its (gamma, kappa) candidate set, not the pre-test
%   that chose the rule; each competing method's time includes everything it needs (ALASSO and
%   GSELO their initial values); one computational thread.
%
%   Figure6            writes output/figure6_times.pdf and figure6_times.csv (medians)
%   Figure6('check')   the same code on 2 replications, n = 300 only (results/check)
%
%   Computation: SCED and the seven competing methods in cells 37, 21, 29 and 13 of PAPER_CELLS,
%   the runs of Table 1 (all 200 replications are computed, the first 100 are used); about 6
%   minutes from scratch on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
C0 = paper_cells();
ids = [C0(strcmp({C0.schedule}, 'full') & [C0.case_] == 'A' & [C0.rho] == 0.25 & [C0.cr] == 0.25).id];
run_units(o, 'main', ids);
run_units(o, 'comp', ids);
res_dir = o.sim;
out_dir = o.out;
R = 100;
C = load_cells(o.main);
allm = paper_methods();
settings = [300 10; 300 40; 500 10; 500 40];
letters = 'abcd';
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17 15], 'Color', 'w');
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
T = cell(0, 6);
for i = 1:4
    ax = nexttile(tl);
    k = find_cell(C, 'A', settings(i, 1), settings(i, 2), 0.25, 0.25);
    g = {};  tt = [];
    if ~isempty(k)
        for mi = 1:numel(allm)
            tm = method_time(C, k, allm{mi}, res_dir);
            if isempty(tm), continue; end
            tm = tm(1:min(R, numel(tm)));
            g = [g, repmat(allm(mi), 1, numel(tm))]; %#ok<AGROW>
            tt = [tt, tm(:)']; %#ok<AGROW>
            T(end + 1, :) = {settings(i, 1), settings(i, 2), allm{mi}, numel(tm), median(tm), max(tm)}; %#ok<AGROW>
        end
    end
    if ~isempty(tt)
        present = allm(ismember(allm, g));
        boxchart(ax, categorical(g, present), tt, 'MarkerStyle', '+');
    end
    if mod(i, 2) == 1, ylabel(ax, 'Time (seconds)', 'FontWeight', 'bold'); end
    set(ax, 'FontSize', 8);
    xtickangle(ax, 45);
    title(ax, sprintf('(%s) n = %d; p = %d', letters(i), settings(i, 1), settings(i, 2)), ...
          'FontWeight', 'bold', 'FontSize', 9);
end
file = fullfile(out_dir, 'figure6_times.pdf');
exportgraphics(f, file, 'ContentType', 'vector');
close(f);
write_csv(fullfile(out_dir, 'figure6_times.csv'), {'n', 'p', 'method', 'replications', 'median_s', 'max_s'}, T);
fprintf('written %s and .csv\n', file);
end
