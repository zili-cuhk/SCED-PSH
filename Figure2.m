function Figure2(mode)
%FIGURE2  Figure 2 of the paper: the SCED penalty and other penalties (lambda = 1 unless stated):
%     SCED    psi_{gamma,kappa}(|b|) of eq. (5), gamma = 0.003, kappa = 1
%     GSELO   1 - exp(-theta b^2), theta = 1e3
%     SELO    log((2|b| + tau) / (|b| + tau)) / log(2), tau = 0.01
%     L0      I(b ~= 0)
%     MIC     tanh(a |b|^r), r = 2, a = 210
%     MCP     gamma = 1.01, lambda = sqrt(2 / gamma)
%     LASSO   |b|
%     SCAD    lambda = 0.64, a = 3.7
%
%   Figure2            writes output/figure2_penalties.pdf (no computation, seconds)
%   Figure2('check')   writes it to results/check/output
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);

u = unique([linspace(0, 2, 1001), logspace(-5, log10(2), 600)]);   % |b|, dense near 0
b = [-fliplr(u(2:end)), u];
x = abs(b);
nz = double(b ~= 0);

g_mcp = 1.01;  l_mcp = sqrt(2 / g_mcp);
l_scad = 0.64;  a_scad = 3.7;
mcp = (x <= g_mcp * l_mcp) .* (l_mcp * x - x .^ 2 / (2 * g_mcp)) + (x > g_mcp * l_mcp) * (g_mcp * l_mcp ^ 2 / 2);
scad = (x <= l_scad) .* (l_scad * x) ...
     + (x > l_scad & x <= a_scad * l_scad) .* ((2 * a_scad * l_scad * x - x .^ 2 - l_scad ^ 2) / (2 * (a_scad - 1))) ...
     + (x > a_scad * l_scad) * (l_scad ^ 2 * (a_scad + 1) / 2);

P = {'SCED',  sced_psi(x, 1, 0.003 ^ (-2)),              '-',  [0.00 0.25 0.85], 1.6; ...
     'GSELO', 1 - exp(-1e3 * b .^ 2),                    '--', [0.85 0.10 0.10], 1.0; ...
     'SELO',  log((2 * x + 0.01) ./ (x + 0.01)) / log(2), ':',  [0.95 0.55 0.00], 1.4; ...
     'L_0',   nz,                                         '--', [0.55 0.00 0.30], 0.8; ...
     'MIC',   tanh(210 * x .^ 2),                         ':',  [0.15 0.15 0.15], 1.4; ...
     'MCP',   mcp,                                        '-.', [0.50 0.20 0.75], 1.0; ...
     'LASSO', x,                                          '-',  [0.10 0.80 0.85], 1.2; ...
     'SCAD',  scad,                                       '--', [0.60 0.15 0.10], 1.0};

f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 16 11], 'Color', 'w');
ax = axes(f);
hold(ax, 'on');
h = gobjects(size(P, 1), 1);
for k = 1:size(P, 1)
    y = P{k, 2};
    if strcmp(P{k, 1}, 'L_0')
        y(b == 0) = NaN;                             % drawn as the line at 1 and the point (0, 0)
        plot(ax, 0, 0, 'o', 'MarkerSize', 3.5, 'MarkerEdgeColor', P{k, 4}, 'MarkerFaceColor', P{k, 4});
    end
    h(k) = plot(ax, b, y, P{k, 3}, 'Color', P{k, 4}, 'LineWidth', P{k, 5});
end
xlim(ax, [-2 2]);
ylim(ax, [-0.03 2.05]);
set(ax, 'FontSize', 9, 'Box', 'on');
xlabel(ax, '\beta_j');
ylabel(ax, 'pen(|\beta_j|)');
title(ax, 'Comparison of penalty functions', 'FontWeight', 'normal');
legend(h, P(:, 1), 'Location', 'southeast', 'FontSize', 8);
file = fullfile(o.out, 'figure2_penalties.pdf');
exportgraphics(f, file, 'ContentType', 'vector');
close(f);
fprintf('written %s\n', file);
end
