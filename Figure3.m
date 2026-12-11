function Figure3(mode)
%FIGURE3  Figure 3 of the paper: selection results of SCED in the larger-dimensional settings:
%   Pcorr (%), MSE, FP, FN and Size in Cases A and B, for (a) n = 300 with p = 100, 200, 400 and
%   (b) n = 500 with p = 200, 400, 600; rho = 0.25, 45% censoring, 200 replications.  Circular
%   bar chart: one sector per measure, a group of three bars (smallest to largest p) per case, Case A
%   on the left and Case B on the right of each sector, labelled outside the rim; bar length
%   proportional to the value, on a scale shared by the two panels and given with the name of
%   the measure (Pcorr from 0 to 100%); grid circles at quarters of the scale; the dark arc in the
%   Size sector marks the true model size.
%
%   Figure3            writes output/figure3_large_p.pdf and .csv
%   Figure3('check')   the same code on 2 replications, n = 300 and p = 100 only (results/check)
%
%   Computation: SCED with the tuning rule of each setting (RUN_MAIN_CELL, block-coordinate
%   update) in cells 1-12 of PAPER_CELLS, shared with Tables S2, S4 and S16; about two hours from
%   scratch on one core (the pre-test data included).
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'main', paper_cell_ids('large'));
out_dir = o.out;
C = load_cells(o.main);
plist = {[100 200 400], [200 400 600]};
nlist = [300 500];
metrics = {'Pcorr', 'MSE', 'FP', 'FN', 'Size'};
V = nan(2, 2, 3, 5);                                  % panel x case x p x metric
s_true = NaN;                                         % number of active coefficients
T = cell(0, 9);
for i = 1:2
    for c = 1:2
        cs = 'AB';
        for q = 1:3
            k = find_cell(C, cs(c), nlist(i), plist{i}(q), 0.25, 0.45);
            if isempty(k), continue; end
            m = sel_metrics(C(k).a.beta_hat, C(k).a.truth, C(k).a.act, 0.25);
            s_true = numel(C(k).a.act);
            V(i, c, q, :) = [m.Pcorr, m.MSE, m.FP, m.FN, m.Size];
            T(end + 1, :) = {nlist(i), plist{i}(q), cs(c), m.Pcorr, m.MSE, m.FP, m.FN, m.Size, ...
                             sprintf('p%d', q)}; %#ok<AGROW>
        end
    end
end
if all(isnan(V(:)))
    fprintf('no larger-p results: Figure 3 skipped\n');
    return;
end
vmax = zeros(1, 5);
for j = 1:5
    vj = V(:, :, :, j);
    vmax(j) = nice_max(max(vj(:), [], 'omitnan'));
end
vmax(1) = 100;

pcol = [0.89 0.55 0.60; 0.45 0.62 0.80; 0.55 0.76 0.52];        % p1, p2, p3
bg = [0.98 0.95 0.86; 0.93 0.96 0.89; 0.99 0.94 0.80; 0.97 0.92 0.95; 0.94 0.92 0.97];
rim = [0.85 0.75 0.45; 0.62 0.75 0.50; 0.95 0.75 0.25; 0.85 0.55 0.70; 0.70 0.60 0.85];
labels = {'Pcorr', 'MSE', 'FP', 'FN', 'Size'};
units = {'%', '', '', '', ''};
r0 = 0.40;  R = 1.0;
span = 2 * pi / 5;  edge = 0.10;  gap = 0.12;
bw = (span - 2 * edge - gap) / 6;                      % angular width of one bar

f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 19 11.5], 'Color', 'w');
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'tight', 'Padding', 'compact');
for i = 1:2
    ax = nexttile(tl);
    hold(ax, 'on');
    axis(ax, 'equal');  axis(ax, 'off');
    for j = 1:5
        t0 = (j - 1) * span;
        ann(ax, t0 + 0.02, t0 + span - 0.02, r0, R, bg(j, :), 'none');              % background
        ann(ax, t0 + 0.02, t0 + span - 0.02, R + 0.05, R + 0.09, rim(j, :), 'none'); % outer rim
        for g = 0.25:0.25:1                                                          % grid
            th = linspace(t0 + 0.02, t0 + span - 0.02, 60);
            [x, y] = pol(th, r0 + g * (R - r0));
            plot(ax, x, y, '-', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.3);
        end
        [ha, va] = outward(t0 + span / 2);
        [x, y] = pol(t0 + span / 2, R + 0.30);                                     % name and scale
        text(ax, x, y, {['{\bf ' labels{j} '}'], ['\fontsize{7.5}(0' char(8211) tick_label(vmax(j)) ...
             units{j} ')']}, 'FontSize', 9, 'HorizontalAlignment', ha, 'VerticalAlignment', va);
        tm = t0 + edge + 3 * bw + gap / 2;                                          % between the cases
        [x, y] = pol([tm tm], [r0 R]);
        plot(ax, x, y, '-', 'Color', 'w', 'LineWidth', 1.2);
        for c = 1:2
            tg = t0 + edge + (c - 1) * (3 * bw + gap);
            for q = 1:3
                v = V(i, c, q, j);
                if isnan(v), continue; end
                ta = tg + (q - 1) * bw + 0.01;
                tb = tg + q * bw - 0.01;
                r1 = r0 + (R - r0) * min(v / vmax(j), 1);
                ann(ax, ta, tb, r0, max(r1, r0 + 0.004), pcol(q, :), [0.35 0.35 0.35]);
            end
            if j == 5 && s_true <= vmax(j)                % true model size
                th = linspace(tg, tg + 3 * bw, 30);
                [x, y] = pol(th, r0 + (R - r0) * s_true / vmax(j));
                plot(ax, x, y, '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 0.9);
            end
            [ha, va] = outward(tg + 1.5 * bw);
            [x, y] = pol(tg + 1.5 * bw, R + 0.11);
            text(ax, x, y, ['Case ' char('A' + c - 1)], 'FontSize', 7, 'HorizontalAlignment', ha, ...
                 'VerticalAlignment', va);
        end
    end
    xlim(ax, [-1.65 1.65]);  ylim(ax, [-1.65 1.65]);
    title(ax, sprintf('(%s) n = %d;  p = %d, %d, %d', char('a' + i - 1), nlist(i), plist{i}), ...
          'FontSize', 10, 'FontWeight', 'bold');
end
h = gobjects(3, 1);
ax = nexttile(tl, 1);
for q = 1:3
    h(q) = patch(ax, NaN, NaN, pcol(q, :), 'EdgeColor', [0.35 0.35 0.35]);
end
lg = legend(h, {'smallest p', 'middle p', 'largest p'}, ...
            'Orientation', 'horizontal', 'FontSize', 8, 'Box', 'off');
lg.Layout.Tile = 'north';
file = fullfile(out_dir, 'figure3_large_p.pdf');
exportgraphics(f, file, 'ContentType', 'vector');
close(f);
write_csv(fullfile(out_dir, 'figure3_large_p.csv'), {'n', 'p', 'case', 'Pcorr', 'MSE', 'FP', 'FN', ...
                                                     'Size', 'bar'}, T);
fprintf('written %s and .csv (scale maxima: Pcorr %g, MSE %g, FP %g, FN %g, Size %g)\n', file, vmax);
end


function [ha, va] = outward(t)
% alignment of a label placed outside the circle at angle t, so that it extends outwards
if sin(t) > 0.3, ha = 'left'; elseif sin(t) < -0.3, ha = 'right'; else, ha = 'center'; end
if cos(t) > 0.5, va = 'bottom'; elseif cos(t) < -0.5, va = 'top'; else, va = 'middle'; end
end


function [x, y] = pol(t, r)
% clockwise angle t from the top
x = r .* sin(t);
y = r .* cos(t);
end


function ann(ax, ta, tb, r0, r1, col, ec)
th = linspace(ta, tb, max(8, ceil(60 * (tb - ta))));
[xo, yo] = pol(th, r1);
[xi, yi] = pol(fliplr(th), r0);
patch(ax, [xo, xi], [yo, yi], col, 'EdgeColor', ec, 'LineWidth', 0.3);
end


function m = nice_max(v)
if ~(v > 0), m = 1; return; end
e = 10 ^ floor(log10(v));
for s = [1 1.2 1.5 2 2.5 3 4 5 6 8 10]
    if s * e >= v, m = s * e; return; end
end
end


function s = tick_label(v)
if v >= 10, s = sprintf('%g', round(v)); else, s = sprintf('%g', v); end
end
