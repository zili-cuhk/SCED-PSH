function Figure1(mode)
%FIGURE1  Figure 1 of the paper: the SCED penalty of eq. (5),
%       psi(|b|) = (kappa |b| + b^2 / gamma^2) / (1 + kappa |b| + b^2 / gamma^2),
%   for kappa = 1e-4, 0.05, 2.5 and 35 (one panel each), one curve for each of 25 values of
%   gamma, log-spaced from 1e-3 (dark) to 0.1 (light), and the L0 penalty I(b ~= 0) (green).
%
%   Figure1            writes output/figure1_sced_penalty.pdf (no computation, seconds)
%   Figure1('check')   writes it to results/check/output
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);

kappas = [1e-4 0.05 2.5 35];
gammas = logspace(-3, -1, 25);
u = unique([linspace(0, 2, 801), logspace(-5, log10(2), 400)]);    % |b|, dense near 0
b = [-fliplr(u(2:end)), u];
ng = numel(gammas);
col = [linspace(0.80, 1.00, ng)', linspace(0.30, 0.84, ng)', linspace(0.05, 0.62, ng)'];
green = [0.10 0.55 0.20];

f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17 12], 'Color', 'w');
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:numel(kappas)
    ax = nexttile(tl);
    hold(ax, 'on');
    for j = ng:-1:1                                  % the widest curve first
        plot(ax, b, sced_psi(abs(b), kappas(i), gammas(j) ^ (-2)), '-', 'Color', col(j, :), ...
             'LineWidth', 0.5);
    end
    plot(ax, [-2 0], [1 1], '-', 'Color', green, 'LineWidth', 1.2);
    plot(ax, [0 2], [1 1], '-', 'Color', green, 'LineWidth', 1.2);
    plot(ax, 0, 1, 'o', 'MarkerSize', 4, 'MarkerEdgeColor', green, 'MarkerFaceColor', 'w');
    plot(ax, 0, 0, 'o', 'MarkerSize', 4, 'MarkerEdgeColor', green, 'MarkerFaceColor', green);
    xlim(ax, [-2 2]);
    ylim(ax, [-0.03 1.06]);
    set(ax, 'FontSize', 8, 'Box', 'on', 'Layer', 'top');
    title(ax, sprintf('\\kappa = %g', kappas(i)), 'FontSize', 9, 'FontWeight', 'normal');
    xlabel(ax, '\beta', 'FontSize', 9);
    ylabel(ax, 'p(\beta)', 'FontSize', 9);
end
title(tl, 'SCED penalty: smooth approximation to the L_0 penalty', 'FontSize', 10, 'FontWeight', 'bold');
file = fullfile(o.out, 'figure1_sced_penalty.pdf');
exportgraphics(f, file, 'ContentType', 'vector');
close(f);
fprintf('written %s\n', file);
end
