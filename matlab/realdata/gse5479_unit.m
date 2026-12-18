function gse5479_unit(o, kind, id)
%GSE5479_UNIT  One unit of computation of the GSE5479 analyses, saved in o.res/gse5479.
%
%   GSE5479_UNIT(o, kind, id)
%     'gse', 1-4    the analyses of GSE5479_SETTINGS (1 main, 2-4 Table S8)
%     'gsesi', 1    fixed-pair screen of the main analysis
%     'boot', id    bootstrap resamples GSE5479_BOOT_RANGE(o, id)
%     'gsecv', 1-5  random partitions of Table 5
S = gse5479_settings();
[D, probe] = gse5479_data(o);
G0 = D{:, probe};
age10 = (D.age - mean(D.age)) / 10;
clin = [age10, D.male, D.stage_T1, D.grade_high, D.bcg_mmc];
dd = fullfile(o.res, 'gse5479');
if ~exist(dd, 'dir'), mkdir(dd); end
switch kind
    case 'gse'
        G = (G0 - mean(G0, 1)) ./ std(G0, 0, 1);
        t = tic;
        switch S.analyses{id}
            case 'main'
                r = gse5479_fit(clin, G, D.time, D.status, ...
                                struct('kappa_wide', S.kappa_wide, 'kappa_path', S.kappa_path));
            case 'death'
                r = gse5479_fit(clin, G, D.time_death, D.status, struct('kappa_wide', S.kappa_wide));
            case 'ageonly'
                r = gse5479_fit(age10, G, D.time, D.status, struct('kappa_wide', S.kappa_wide));
            case 'random'
                r = gse5479_fit(clin, G, D.time, D.status, ...
                                struct('kappa_wide', S.kappa_wide, 'random_order', true));
        end
        a = struct('r', r, 'probe', {probe}, 'analysis', S.analyses{id}, 'label', S.labels{id}, ...
                   'n', height(D), 'events', [sum(D.status == 1), sum(D.status == 2), sum(D.status == 0)], ...
                   'elapsed', toc(t));
        save(fullfile(dd, ['fit_' S.analyses{id} '.mat']), '-struct', 'a', '-v7');
        fprintf('GSE5479, %s: gamma = %.3g, kappa = %.3g, %d probes selected; %.1f s\n', ...
                a.label, r.gamma, r.kappa, numel(r.sel), a.elapsed);
    case 'gsesi'
        run_units(o, 'gse', 1);
        f = unit_files(o, 'gse', 1);
        m = load(f{1});
        G = (G0 - mean(G0, 1)) ./ std(G0, 0, 1);
        t = tic;
        r = gse5479_si(clin, G, D.time, D.status, m.r.gamma, m.r.kappa);
        a = struct('r', r, 'probe', {probe}, 'sel_main', m.r.sel, 'elapsed', toc(t));
        save(fullfile(dd, 'si_main.mat'), '-struct', 'a', '-v7');
        fprintf('GSE5479, selective inference for the main analysis: %d probes (main fit: %d), %.1f s\n', ...
                numel(r.sel), numel(m.r.sel), a.elapsed);
    case 'boot'
        [b1, b2] = gse5479_boot_range(o, id);
        n = height(D);
        s = RandStream('mrg32k3a', 'Seed', S.seed);
        for b = 1:b1 - 1
            randi(s, n, n, 1);
        end
        R = struct('resample', {}, 'sel', {}, 'gamma', {}, 'kappa', {}, 'sel_wider', {}, ...
                   'gamma_wider', {}, 'kappa_wider', {});
        t = tic;
        for b = b1:b2
            idx = randi(s, n, n, 1);
            G = G0(idx, :);
            sd = std(G, 0, 1);
            G = (G - mean(G, 1)) ./ sd;
            G(:, sd == 0) = 0;
            r = gse5479_fit(clin(idx, :), G, D.time(idx), D.status(idx), ...
                            struct('kappa_wide', S.kappa_wide));
            R(end + 1) = struct('resample', b, 'sel', r.sel, 'gamma', r.gamma, 'kappa', r.kappa, ...
                                'sel_wider', r.wide.sel, 'gamma_wider', r.wide.gamma, ...
                                'kappa_wider', r.wide.kappa);  %#ok<AGROW>
            fprintf('GSE5479 bootstrap: resample %d of %d (%.0f s so far)\n', b, o.B, toc(t));
        end
        bd = fullfile(dd, 'bootstrap');
        if ~exist(bd, 'dir'), mkdir(bd); end
        save(fullfile(bd, sprintf('resamples_%03d_%03d.mat', b1, b2)), 'R', 'probe', '-v7');
    case 'gsecv'
        t = tic;
        a = gse5479_cv(D, probe, id);
        a.elapsed = toc(t);
        cvd = fullfile(dd, 'cv');
        if ~exist(cvd, 'dir'), mkdir(cvd); end
        save(fullfile(cvd, sprintf('partition_%d.mat', id)), '-struct', 'a', '-v7');
        fprintf('GSE5479 validation, partition %d of %d: %.0f s\n', id, S.cv_partitions, a.elapsed);
    otherwise
        error('gse5479_unit:kind', 'Unknown kind of unit ''%s''.', kind);
end
end
