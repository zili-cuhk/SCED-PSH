function gse5479_unit(o, kind, id)
%GSE5479_UNIT  One unit of computation of the GSE5479 analyses (Section 4; RUN_UNITS), saved in
%   o.res/gse5479 (o from REPRO_SETUP).
%
%   Data (GSE5479_DATA): 300 patients; event of interest progression or death from bladder
%   cancer, competing event death from another or an unknown cause; 1341 probes, standardized,
%   penalized; clinical covariates age (per 10 years, centered), male sex, stage T1 (vs Ta), high
%   grade and BCG/MMC instillation, unpenalized.  SCED by GSE5479_FIT (as in the simulations
%   with larger p: lambda = log(n0), block-coordinate update, (gamma, kappa) on the candidate set
%   chosen by EBIC with xi = 1; then the unpenalized Fine-Gray model on the clinical covariates
%   and the selected probes, with sandwich standard errors).
%
%   kind 'gse', id = 1-4 (GSE5479_SETTINGS().analyses):
%     1 main     progression-free time of Dyrskjot et al. (Table 4), also with the wider kappa
%                set (Table S8) and the kappa path (Table S9)
%     2 death    deaths without progression dated at the death (Table S8, (a))
%     3 ageonly  age the only unpenalized covariate (Table S8, (b))
%     4 random   blocks visited in a random order in every sweep (Table S8, (c))
%     2-4 also with the wider kappa set.  Saved: fit_<analysis>.mat with r (GSE5479_FIT),
%     probe, analysis, label, n, events (event of interest, competing, censored) and elapsed.
%   kind 'gsesi', id = 1: selective inference for the main analysis (GSE5479_SI, Table 4), at
%     its selected (gamma, kappa) (the 'gse' unit 1 first).  Saved: si_main.mat with r
%     (GSE5479_SI), probe, sel_main (the probes selected in fit_main.mat) and elapsed.
%   kind 'boot', id = 1, 2, ...: the bootstrap resamples GSE5479_BOOT_RANGE(o, id) of Table S10.
%     Resample b is the b-th draw randi(s, n, n, 1) from s = RandStream('mrg32k3a', 'Seed', 5479),
%     whatever the units; in each, the probes are standardized again and the main analysis is
%     repeated, with the candidate set and with the wider kappa set.  Saved:
%     bootstrap/resamples_<b1>_<b2>.mat with R (per resample: resample, sel, gamma, kappa,
%     sel_wider, gamma_wider, kappa_wider; sel are columns of probe) and probe.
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
            randi(s, n, n, 1);                       % the resamples of the earlier units
        end
        R = struct('resample', {}, 'sel', {}, 'gamma', {}, 'kappa', {}, 'sel_wider', {}, ...
                   'gamma_wider', {}, 'kappa_wider', {});
        t = tic;
        for b = b1:b2
            idx = randi(s, n, n, 1);
            G = G0(idx, :);
            sd = std(G, 0, 1);
            G = (G - mean(G, 1)) ./ sd;
            G(:, sd == 0) = 0;                       % (a probe constant in a resample cannot enter)
            r = gse5479_fit(clin(idx, :), G, D.time(idx), D.status(idx), ...
                            struct('kappa_wide', S.kappa_wide));
            R(end + 1) = struct('resample', b, 'sel', r.sel, 'gamma', r.gamma, 'kappa', r.kappa, ...
                                'sel_wider', r.wide.sel, 'gamma_wider', r.wide.gamma, ...
                                'kappa_wider', r.wide.kappa); %#ok<AGROW>
            fprintf('GSE5479 bootstrap: resample %d of %d (%.0f s so far)\n', b, o.B, toc(t));
        end
        bd = fullfile(dd, 'bootstrap');
        if ~exist(bd, 'dir'), mkdir(bd); end
        save(fullfile(bd, sprintf('resamples_%03d_%03d.mat', b1, b2)), 'R', 'probe', '-v7');
    otherwise
        error('gse5479_unit:kind', 'Unknown kind of unit ''%s''.', kind);
end
end
