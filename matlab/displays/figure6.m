function figure6(res_dir, out_dir, R)
%FIGURE6  Figure 6: computing time per data set of the eight methods over the first R = 100
%   replications, Case A, rho = 0.25, 25% censoring, (n, p) = (300, 10), (300, 40), (500, 10),
%   (500, 40) (cells 37, 21, 29, 13).  SCED's time includes its initial value and the fits on the
%   (gamma, kappa) candidate set; each competing method's time includes everything it needs (ALASSO and
%   GSELO their initial values), one computational thread.  Writes figure6_times.pdf and
%   figure6_times.csv (medians) to out_dir.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(res_dir, '..', 'output'); end
if nargin < 3 || isempty(R), R = 100; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
C = load_cells(res_dir);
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
