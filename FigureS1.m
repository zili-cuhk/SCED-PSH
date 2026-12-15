function FigureS1(mode)
%FIGURES1  Supplementary Figure S1: the one-coordinate thresholding rules of Proposition 1 of the
%   paper, for the loss t*(beta - z)^2/2 with t = 1 and lambda = log(225) (n = 300, 25% censoring), at
%   the common threshold lambda*kappa/t = 0.379 of SCED with kappa = 0.07:
%     SCED and LSELO (kappa = 0, with the gamma that gives the same threshold): the limit of the
%       iteration (8) started at beta = z (THR_RULE; Proposition 1(a), (b));
%     lasso, SCAD (a = 3.7) and MCP (gamma = 2.7) with tuning parameter mu equal to the threshold:
%       their univariate coordinate-descent rules (Proposition 1(c), as in CMP_NCV);
%     SELO (tau = 0.01): the global univariate minimizer (CMP_SELO_THRESH; Proposition 1(d)), with
%       the mu whose threshold U_S equals 0.379 (nested bisection).
%   (a) The output against z.
%   (b) The relative shrinkage 1 - |output|/|z| of a retained coefficient against z divided by the
%       threshold (log scale; zero shrinkage, beyond a*mu for SCAD and gamma*mu for MCP, not drawn),
%       with SCED for the smallest and the largest gamma of the candidate set.
%   The log line gives the numbers quoted in Section 2.3 and Supplementary Section S5.6: the relative
%   shrinkage at the threshold and at 1.5 times it for every rule, and the bound of Proposition 1(b).
%
%   FigureS1            writes output/figureS1_thresholding.pdf (no simulation; seconds)
%   FigureS1('check')   writes it to results/check/output
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);

lam = log(225);
t = 1;
kap = 0.07;
gams = [5.0e-4 4.57e-3];                       % smallest and largest gamma of the candidate set
thr = lam * kap / t;
aS = 3.7;                                      % SCAD a, as in CMP_FIT
gM = 2.7;                                      % MCP gamma, as in CMP_FIT
tauS = 0.01;                                   % SELO tau, as in CMP_FIT
gamL = lselo_gamma(thr, lam, t);
muS = selo_mu(thr, tauS);
US = selo_threshold(muS, tauS);

% ---- rules (t = 1, so y = t*z = z)
names = {'lasso', sprintf('SCAD, a = %g', aS), sprintf('MCP, \\gamma = %g', gM), ...
         sprintf('SELO, \\tau = %g', tauS), 'LSELO', sprintf('SCED, \\gamma = %.3g', gams(1)), ...
         sprintf('SCED, \\gamma = %.3g', gams(2))};
rule = {@(z) sign(z) .* max(abs(z) - thr, 0), @(z) scad_rule(z, thr, aS), @(z) mcp_rule(z, thr, gM), ...
        @(z) cmp_selo_thresh(z, muS, tauS), @(z) thr_rule(z, lam, 0, gamL ^ -2, t), ...
        @(z) thr_rule(z, lam, kap, gams(1) ^ -2, t), @(z) thr_rule(z, lam, kap, gams(2) ^ -2, t)};
col = [0.30 0.60 0.30; 0.90 0.55 0.10; 0.50 0.30 0.70; 0.10 0.60 0.65; 0.15 0.35 0.70; ...
       0.80 0.15 0.15; 0.55 0.05 0.05];
sty = {'-', '-', '-', '-.', '-', '--', ':'};
lw = [1.1 1.1 1.1 1.2 1.2 1.3 1.5];

z = linspace(0, 0.9, 1801);
c = linspace(1, 4, 601);
c(1) = 1 + 1e-9;
y = c * thr;
R = nan(numel(rule), numel(c));
for k = 1:numel(rule)
    r = 1 - abs(rule{k}(y)) ./ y;
    r(r <= 0) = NaN;                           % zero shrinkage: not drawn on the log scale
    R(k, :) = r;
end

% ---- plot
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 18 8.5], 'Color', 'w');
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
hold(ax, 'on');
plot(ax, z, z, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
for k = 1:6                                    % the rules of SCED for the two gammas coincide
    plot(ax, z, rule{k}(z), sty{k}, 'Color', col(k, :), 'LineWidth', lw(k));
end
set(ax, 'FontSize', 8, 'Box', 'on', 'Layer', 'top');
xlim(ax, [0 0.9]);
ylim(ax, [0 0.9]);
xlabel(ax, 'z', 'FontSize', 9);
ylabel(ax, 'output', 'FontSize', 9);
title(ax, '(a) Thresholding rules', 'FontSize', 9, 'FontWeight', 'normal');

ax = nexttile(tl);
hold(ax, 'on');
h = gobjects(numel(rule), 1);
for k = 1:numel(rule)
    h(k) = plot(ax, c, R(k, :), sty{k}, 'Color', col(k, :), 'LineWidth', lw(k));
end
set(ax, 'YScale', 'log', 'FontSize', 8, 'Box', 'on', 'Layer', 'top');
xlim(ax, [1 4]);
ylim(ax, [1e-6 1.5]);
xlabel(ax, 'z / threshold', 'FontSize', 9);
ylabel(ax, 'relative shrinkage', 'FontSize', 9);
title(ax, '(b) Shrinkage of the retained coefficient', 'FontSize', 9, 'FontWeight', 'normal');
lg = legend(ax, h, names, 'NumColumns', 4, 'FontSize', 7, 'Box', 'off');
try
    lg.Layout.Tile = 'south';                  % one legend below both panels (R2020b and later)
catch
    lg.Location = 'southoutside';
end

file = fullfile(o.out, 'figureS1_thresholding.pdf');
exportgraphics(f, file, 'ContentType', 'vector');
close(f);
i15 = find(c >= 1.5, 1);
fprintf(['written %s; threshold %.4f; LSELO gamma %.5f; SELO mu %.6f (threshold %.6f); relative shrinkage ' ...
         'at the threshold / at 1.5 times it:'], file, thr, gamL, muS, US);
for k = 1:numel(rule)
    fprintf(' %s %.4g / %.4g;', strrep(names{k}, '\', ''), fz(R(k, 1)), fz(R(k, i15)));
end
fprintf(' bound of Proposition 1(b): %.4g and %.4g\n', 64 * gams .^ 2 * t ^ 3 / (9 * lam ^ 3 * kap ^ 4));
end


function v = fz(v)
if isnan(v), v = 0; end
end


function b = scad_rule(z, m, a)
%SCAD_RULE  Univariate SCAD rule with unit curvature (Fan and Li, 2001; as CMP_NCV with v = 1).
az = abs(z);
b = zeros(size(z));
i1 = az > m & az <= 2 * m;
b(i1) = sign(z(i1)) .* (az(i1) - m);
i2 = az > 2 * m & az <= a * m;
b(i2) = sign(z(i2)) .* ((a - 1) * az(i2) - a * m) / (a - 2);
i3 = az > a * m;
b(i3) = z(i3);
end


function b = mcp_rule(z, m, g)
%MCP_RULE  Univariate MCP rule with unit curvature (Zhang, 2010; as CMP_NCV with v = 1).
az = abs(z);
b = zeros(size(z));
i1 = az > m & az <= g * m;
b(i1) = sign(z(i1)) .* g .* (az(i1) - m) / (g - 1);
i2 = az > g * m;
b(i2) = z(i2);
end


function U = selo_threshold(mu, tau)
%SELO_THRESHOLD  The threshold U_S of the SELO rule (CMP_SELO_THRESH) by bisection.
lo = 0;
hi = 2 * sqrt(2 * mu) + tau;
for k = 1:80
    mid = (lo + hi) / 2;
    if cmp_selo_thresh(mid, mu, tau) == 0, lo = mid; else, hi = mid; end
end
U = hi;
end


function mu = selo_mu(thr, tau)
%SELO_MU  The mu of SELO whose threshold U_S equals thr (U_S is increasing in mu; bisection).
lo = thr ^ 2 / 4;
hi = thr ^ 2;
for k = 1:80
    mid = (lo + hi) / 2;
    if selo_threshold(mid, tau) < thr, lo = mid; else, hi = mid; end
end
mu = (lo + hi) / 2;
end


function tau = lselo_tau(lam, gam, t)
%LSELO_TAU  Threshold of the LSELO iteration (Proposition 1(a)): the local minimum of
%   g(u) = u + (lam/t)*psi'(u) on [gamma, Inf), kappa = 0.
g = @(u) u + (lam / t) * sced_dpsi(u, 0, gam ^ -2);
b2 = (6 * lam * gam ^ 2 / t) ^ 0.25;
[~, tau] = fminbnd(g, gam, 10 * b2, optimset('TolX', 1e-12));
end

function gam = lselo_gamma(thr, lam, t)
%LSELO_GAMMA  The gamma for which the LSELO threshold equals thr.
g0 = sqrt((0.75 * thr) ^ 4 * t / (6 * lam));
lg = fzero(@(v) lselo_tau(lam, exp(v), t) - thr, log(g0));
gam = exp(lg);
end
