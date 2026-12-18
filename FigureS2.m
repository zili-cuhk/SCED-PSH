function FigureS2(mode)
%FIGURES2  Supplementary Figure S2: accuracy of every tuning rule on the pre-test data.
%
%   FigureS2            writes output/figureS2_frontier.pdf and .csv
%   FigureS2('check')   the same on 2 pre-test data sets of a few settings (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'tun', ids);
run_units(o, 'ctun', ids);
if o.check, ids = intersect(ids, o.cells); end
methods = paper_methods();
M = numel(methods);
sA = cell(1, M);  sB = cell(1, M);  nA = zeros(1, M);  nB = zeros(1, M);
lab = cell(1, M);  val = cell(1, M);  xis = cell(1, M);
for id = ids(:)'
    c = paper_cells(id);
    for m = 1:M
        if m == 1
            f = fullfile(o.sim, 'tuned', [c.tag '_tuned.mat']);
        else
            f = fullfile(o.sim, 'tuned', [methods{m} '_' c.tag '_tuned.mat']);
        end
        if exist(f, 'file') ~= 2, continue; end
        u = load(f, 'pre_Pcorr', 'pre_label', 'pre_value', 'pre_xi');
        pc = u.pre_Pcorr(:);
        if isempty(sA{m})
            sA{m} = zeros(size(pc));  sB{m} = zeros(size(pc));
            lab{m} = u.pre_label(:);  val{m} = u.pre_value(:);  xis{m} = u.pre_xi(:);
        elseif numel(pc) ~= numel(sA{m})
            error('FigureS2:rules', 'the rules of %s differ between settings (%s)', methods{m}, f);
        end
        if c.case_ == 'A'
            sA{m} = sA{m} + pc;  nA(m) = nA(m) + 1;
        else
            sB{m} = sB{m} + pc;  nB(m) = nB(m) + 1;
        end
    end
end
have = nA > 0 & nB > 0;
if ~any(have)
    error('FigureS2:noFiles', 'no pre-test results of Table S15 in %s', fullfile(o.sim, 'tuned'));
end
if ~all(have)
    warning('FigureS2:missing', 'no results in both cases for %s', strjoin(methods(~have), ', '));
end
PA = cell(1, M);  PB = cell(1, M);  FR = cell(1, M);  OWN = zeros(1, M);
T = cell(0, 11);
for m = find(have)
    PA{m} = sA{m} / nA(m);
    PB{m} = sB{m} / nB(m);
    FR{m} = pareto(PA{m}, PB{m});
    R = tuning_grid(methods{m});
    OWN(m) = R.h_def + (R.c_def - 1) * numel(R.h);
    for k = 1:numel(PA{m})
        T(end + 1, :) = {methods{m}, k, lab{m}{k}, val{m}(k), xis{m}(k), PA{m}(k), PB{m}(k), ...
                         double(FR{m}(k)), double(k == OWN(m)), nA(m), nB(m)};  %#ok<AGROW>
    end
end
write_csv(fullfile(o.out, 'figureS2_frontier.csv'), {'method', 'rule', 'label', 'constant', 'xi', ...
          'Pcorr_caseA', 'Pcorr_caseB', 'frontier', 'own_rule', 'settings_A', 'settings_B'}, T);

col = struct('SCED', [0.145 0.490 0.878], 'LSELO', [0.000 0.722 0.580], ...
             'GSELO', [0.957 0.447 0.188]);
ink = [0.10 0.10 0.10];
if o.check
    xl = [0 100];  yl = [0 100];
else
    xl = [60 86];  yl = [92 100.3];
end
panels = {{'GSELO', 'LSELO', 'SCED'}, {'ALASSO', 'MCP', 'SELO', 'SCED'}};
ptitle = {'(a) SCED, LSELO and GSELO: every rule', '(b) SCED, SELO, MCP and ALASSO: frontiers'};
gstyle = struct('SELO', {{'-', 's', 0.30}}, 'MCP', {{'--', '^', 0.48}}, 'ALASSO', {{':', 'd', 0.62}});
loff = struct('SCED', [0.02 0.035 0], 'LSELO', [-0.02 -0.045 1], 'GSELO', [-0.025 0 1], ...
              'SELO', [-0.02 -0.04 1], 'MCP', [0.02 0.035 0], 'ALASSO', [0.02 0.035 0]);
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 18 8.6], 'Color', 'w');
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for pnl = 1:2
    ax = nexttile(tl);
    hold(ax, 'on');
    box(ax, 'on');
    set(ax, 'FontSize', 8, 'XColor', ink, 'YColor', ink, 'GridColor', [0.85 0.85 0.85], ...
        'GridAlpha', 1, 'LineWidth', 0.5, 'TickDir', 'out', 'Layer', 'top');
    grid(ax, 'on');
    h = gobjects(0);  hl = {};
    for name = panels{pnl}
        m = find(strcmp(methods, name{1}));
        if isempty(m) || ~have(m), continue; end
        A = PA{m};  B = PB{m};
        fr = find(FR{m});
        [~, ord] = sort(A(fr), 'descend');
        fr = fr(ord);
        if isfield(col, name{1})
            c = col.(name{1});  ls = '-';  mk = 'o';  lw = 1.4;
        else
            g = gstyle.(name{1});
            c = g{3} * [1 1 1];  ls = g{1};  mk = g{2};  lw = 0.9;
        end
        if pnl == 1
            plot(ax, A, B, mk, 'MarkerSize', 3, 'MarkerFaceColor', 0.45 * c + 0.55, ...
                 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
        end
        hf = plot(ax, A(fr), B(fr), [ls mk], 'Color', c, 'LineWidth', lw, 'MarkerSize', 3.5, ...
                  'MarkerFaceColor', c, 'MarkerEdgeColor', 'none');
        plot(ax, A(OWN(m)), B(OWN(m)), mk, 'MarkerSize', 8, 'MarkerFaceColor', c, ...
             'MarkerEdgeColor', ink, 'LineWidth', 0.8, 'HandleVisibility', 'off');
        lo = loff.(name{1});
        if lo(3) == 1, ha = 'right'; else, ha = 'left'; end
        if inside(A(OWN(m)), B(OWN(m)), xl, yl)
            text(ax, A(OWN(m)) + lo(1) * diff(xl), B(OWN(m)) + lo(2) * diff(yl), name{1}, ...
                 'FontSize', 8, 'Color', ink, 'HorizontalAlignment', ha, 'VerticalAlignment', 'middle');
        end
        h(end + 1) = hf;  %#ok<AGROW>
        hl{end + 1} = name{1};  %#ok<AGROW>
    end
    xlim(ax, xl);  ylim(ax, yl);
    xlabel(ax, sprintf('Pcorr (%%), Case A (mean over %d settings)', max(nA)), 'FontSize', 8, 'Color', ink);
    if pnl == 1
        ylabel(ax, sprintf('Pcorr (%%), Case B (mean over %d settings)', max(nB)), 'FontSize', 8, ...
               'Color', ink);
    end
    title(ax, ptitle{pnl}, 'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
    ord = [find(strcmp(hl, 'SCED')), find(~strcmp(hl, 'SCED'))];
    if ~isempty(h)
        legend(ax, h(ord), hl(ord), 'Location', 'southwest', 'FontSize', 7.5, 'Box', 'off', ...
               'TextColor', ink);
    end
end
file = fullfile(o.out, 'figureS2_frontier.pdf');
exportgraphics(f, file, 'ContentType', 'vector');
close(f);
k = find(strcmp(methods, 'SCED'));
if have(k)
    fprintf(['written %s and .csv; SCED default rule: Pcorr %.1f%% (Case A), %.1f%% (Case B), on ' ...
             'its frontier: %d\n'], file, PA{k}(OWN(k)), PB{k}(OWN(k)), FR{k}(OWN(k)));
end
out = setdiff(find(have), find(ismember(methods, [panels{:}])));
for m = out
    if any(arrayfun(@(j) inside(PA{m}(j), PB{m}(j), xl, yl), find(FR{m})))
        fprintf('note: part of the frontier of %s lies in the plotted region (not drawn)\n', methods{m});
    end
end
end

function fr = pareto(A, B)
% rules that no other rule beats in both cases (ties kept)
K = numel(A);
fr = true(K, 1);
for i = 1:K
    fr(i) = ~any(A >= A(i) & B >= B(i) & (A > A(i) | B > B(i)));
end
end

function t = inside(x, y, xl, yl)
t = x >= xl(1) && x <= xl(2) && y >= yl(1) && y <= yl(2);
end
