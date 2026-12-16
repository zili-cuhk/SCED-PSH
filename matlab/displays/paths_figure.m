function paths_figure(res_dir, which, file)
%PATHS_FIGURE  Figure 4 (which = 'gamma') or Figure 5 (which = 'kappa'): SCED coefficient paths
%   of beta_1 (active, beta_1 = -0.5) and beta_3 (inactive) over gamma or kappa, the other shape
%   parameter held at its selected value, for n = 300 and n = 500 (Case A, p = 10, rho = 0.25,
%   25% censoring; results of RUN_PATHS_CELL).  One thin orange line per replication, the
%   average over the 200 replications in green; the range of the candidate set (SCED_DEFAULT_CFG)
%   is shaded in grey.
d = dir(fullfile(res_dir, 'cell*_paths.mat'));
if isempty(d)
    fprintf('no path results (cell*_paths.mat): %s skipped\n', file);
    return;
end
P = cell(1, numel(d));
for k = 1:numel(d), P{k} = load(fullfile(d(k).folder, d(k).name)); end
[~, o] = sort(cellfun(@(s) s.n, P));
P = P(o);
coefs = [1 3];
cfg = sced_default_cfg();
band = [min(cfg.gamma_grid), max(cfg.gamma_grid)];   % candidate range of gamma
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17 6.2 * numel(P)], 'Color', 'w');
tl = tiledlayout(f, numel(P), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
letters = 'abcdefgh';
t = 0;
for i = 1:numel(P)
    s = P{i};
    if strcmp(which, 'gamma')
        x = s.gamma_path;  Y = s.path_gamma;  xl = '\gamma';
    else
        x = s.kappa_path;  Y = s.path_kappa;  xl = '\kappa';
    end
    for jj = 1:2
        j = coefs(jj);
        t = t + 1;
        ax = nexttile(tl);
        hold(ax, 'on');
        Yj = squeeze(Y(j, :, :));
        if isvector(Yj), Yj = Yj(:); end
        % axis ranges as in the paper: the active coefficient with 0 included, the inactive one
        % on [-1, 1] when all its paths are (numerically) zero
        if jj == 1
            yl = [min(-0.8, floor(10 * min(Yj(:))) / 10), 0];
        elseif max(abs(Yj(:))) < 1e-3
            yl = [-1 1];
        else
            pad = 0.05 * max(max(Yj(:)) - min(Yj(:)), 0.1);
            yl = [min(Yj(:)) - pad, max(Yj(:)) + pad];
        end
        if strcmp(which, 'gamma')
            patch(ax, band([1 2 2 1]), yl([1 1 2 2]), [0.91 0.91 0.91], 'EdgeColor', 'none');
        else                                    % the candidate values of kappa
            kb = [min(cfg.kappa_grid), max(cfg.kappa_grid)];
            patch(ax, kb([1 2 2 1]), yl([1 1 2 2]), [0.91 0.91 0.91], 'EdgeColor', 'none');
        end
        plot(ax, x, Yj, 'Color', [0.99 0.78 0.58], 'LineWidth', 0.4);
        plot(ax, x, mean(Yj, 2), 'Color', [0.10 0.55 0.20], 'LineWidth', 1.6);
        if strcmp(which, 'gamma'), set(ax, 'XScale', 'log'); end
        xlim(ax, [min(x) max(x)]);
        ylim(ax, yl);
        set(ax, 'Layer', 'top');
        set(ax, 'FontSize', 8, 'Box', 'on');
        xlabel(ax, xl, 'FontSize', 10);
        ylabel(ax, sprintf('$\\hat\\beta_%d$', j), 'Interpreter', 'latex', 'FontSize', 10);
        title(ax, sprintf('(%s) n = %d; p = %d', letters(t), s.n, s.p), 'FontWeight', 'bold', 'FontSize', 9);
    end
end
exportgraphics(f, file, 'ContentType', 'vector');
close(f);
fprintf('written %s\n', file);
end
