function metabric_unit(o, kind, id)
%METABRIC_UNIT  One unit of computation of the METABRIC analyses, saved in o.res/metabric.
%
%   METABRIC_UNIT(o, kind, id)
%     'mb', id     analysis id of METABRIC_SETTINGS
%     'mbsi', id   fixed-pair screen of analysis id
S = metabric_settings();
D = metabric_data(o);
dd = fullfile(o.res, 'metabric');
if ~exist(dd, 'dir'), mkdir(dd); end
if o.check, nmax = o.probes; pB = 20; else, nmax = []; pB = S.pred_B; end
switch kind
    case 'mb'
        an = S.analyses(id);
        A = metabric_design(D, an, nmax);
        d = A.d;
        v = A.v;
        q = size(d.clin, 2);
        t = tic;
        opt = struct();
        if an.wide, opt.kappa_wide = S.kappa_wide; end
        r = metabric_fit(d.clin, d.G, d.time, d.status, d.strata, opt);
        Fv = fg_prepare(v.time, double(v.status > 0), v.status, v.strata);
        val = metabric_refit([v.clin, v.G(:, r.sel)], Fv, q);
        val_clin = metabric_refit(v.clin, Fv, q);
        Fd = fg_prepare(d.time, double(d.status > 0), d.status, d.strata);
        fc = metabric_refit(d.clin, Fd, q);
        T = an.pred_times;
        P = {metabric_predict(zeros(numel(d.time), 0), Fd, zeros(0, 1), zeros(numel(v.time), 0), T), ...
             metabric_predict(d.clin, Fd, fc.b, v.clin, T), ...
             metabric_predict([d.clin, d.G(:, r.sel)], Fd, r.b, [v.clin, v.G(:, r.sel)], T)};
        pred = prediction(v, P, T, pB, S.pred_seed);
        pred.clin_b = fc.b;
        cnt = @(h) [numel(h.time), sum(h.status == 1), sum(h.status == 2), sum(h.status == 0)];
        a = struct('r', r, 'val', val, 'val_clin', val_clin, 'pred', pred, 'gene', {A.gene}, ...
                   'clin_names', {A.clin_names}, 'counts_disc', cnt(d), 'counts_val', cnt(v), ...
                   'analysis', an.name, 'label', an.label, 'elapsed', toc(t));
        save(fullfile(dd, ['fit_' an.name '.mat']), '-struct', 'a', '-v7');
        fprintf(['METABRIC, %s: gamma = %.3g, kappa = %.3g, %d genes selected (%s); validation Wald ' ...
                 'test of the genes p = %.3g; %.1f s\n'], an.label, r.gamma, r.kappa, numel(r.sel), ...
                strjoin(reshape(A.gene(r.sel), 1, []), ', '), val.pwald, a.elapsed);
    case 'mbsi'
        an = S.analyses(id);
        run_units(o, 'mb', id);
        f = unit_files(o, 'mb', id);
        m = load(f{1});
        A = metabric_design(D, an, nmax);
        d = A.d;
        t = tic;
        r = metabric_si(d.clin, d.G, d.time, d.status, d.strata, m.r.gamma, m.r.kappa);
        a = struct('r', r, 'gene', {A.gene}, 'sel_main', m.r.sel, 'analysis', an.name, 'elapsed', toc(t));
        f = unit_files(o, 'mbsi', id);
        save(f{1}, '-struct', 'a', '-v7');
        fprintf('METABRIC, fixed-pair screen, %s: %d genes (fit: %d), %.1f s\n', an.label, ...
                numel(r.sel), numel(m.r.sel), a.elapsed);
    otherwise
        error('metabric_unit:kind', 'Unknown kind of unit ''%s''.', kind);
end
end

function pred = prediction(v, P, T, B, seed)
% Brier scores and AUCs on the validation half, with bootstrap resamples
nm = numel(P);
nt = numel(T);
pred = struct('times', T, 'models', {{'none', 'clinical', 'clinical + SCED genes'}}, ...
              'brier', zeros(nm, nt), 'auc', zeros(nm, nt), 'ncase', zeros(1, nt), 'nctrl', zeros(1, nt), ...
              'ncens', zeros(1, nt), 'boot_brier', zeros(B, nm, nt), 'boot_auc', zeros(B, nm, nt), ...
              'B', B, 'seed', seed);
for j = 1:nt
    Pj = cell2mat(cellfun(@(x) x(:, j), P, 'UniformOutput', false));
    M = metabric_metrics(v.time_full, v.status_full, v.strata, Pj, T(j));
    pred.brier(:, j) = M.brier';
    pred.auc(:, j) = M.auc';
    pred.ncase(j) = M.ncase;
    pred.nctrl(j) = M.nctrl;
    pred.ncens(j) = M.ncens;
end
n = numel(v.time);
s = RandStream('mrg32k3a', 'Seed', seed);
for b = 1:B
    idx = randi(s, n, n, 1);
    st = [];
    if ~isempty(v.strata), st = v.strata(idx); end
    for j = 1:nt
        Pj = cell2mat(cellfun(@(x) x(idx, j), P, 'UniformOutput', false));
        M = metabric_metrics(v.time_full(idx), v.status_full(idx), st, Pj, T(j));
        pred.boot_brier(b, :, j) = M.brier;
        pred.boot_auc(b, :, j) = M.auc;
    end
end
end
