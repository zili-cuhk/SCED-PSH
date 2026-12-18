function a = gse5479_cv(D, probe, part)
%GSE5479_CV  One random partition of the internal validation of Table 5.
%
%   a = GSE5479_CV(D, probe, part)
%     D, probe   analysis data and probe names (GSE5479_DATA)
%     part       partition, 1..GSE5479_SETTINGS().cv_partitions
S = gse5479_settings();
n = height(D);
K = S.cv_folds;
if mod(n, K) ~= 0
    error('gse5479_cv:size', '%d patients cannot be divided into %d groups of equal size.', n, K);
end
s = RandStream('mrg32k3a', 'Seed', S.cv_seed);
for r = 1:part - 1
    randperm(s, n);
end
perm = randperm(s, n);
fold = zeros(n, 1);
fold(perm) = repelem((1:K)', n / K);
G0 = D{:, probe};
h = S.cv_horizon;
pred = nan(n, 3);
w = nan(n, 1);
y = nan(n, 1);
fits = repmat(struct('sel', [], 'gamma', [], 'kappa', [], 'ic', [], 'sel_wider', [], ...
                     'gamma_wider', [], 'kappa_wider', [], 'ic_wider', [], 'init_probes', [], ...
                     'n_train', [], 'events', [], 'Gh', [], 'Gmin', [], 'elapsed', []), K, 1);
for k = 1:K
    t = tic;
    tr = fold ~= k;
    te = ~tr;
    age10 = (D.age - mean(D.age(tr))) / 10;
    clin = [age10, D.male, D.stage_T1, D.grade_high, D.bcg_mmc];
    mu = mean(G0(tr, :), 1);
    sd = std(G0(tr, :), 0, 1);
    G = (G0 - mu) ./ sd;
    G(:, sd == 0) = 0;
    r = gse5479_fit(clin(tr, :), G(tr, :), D.time(tr), D.status(tr), struct('kappa_wide', S.kappa_wide));
    Ft = fg_prepare(D.time(tr), double(D.status(tr) > 0), D.status(tr));
    bc = psh_newton(clin(tr, :), Ft);
    pred(te, 1) = metabric_predict(clin(tr, :), Ft, bc, clin(te, :), h);
    pred(te, 2) = metabric_predict([clin(tr, :), G(tr, r.sel)], Ft, r.b, [clin(te, :), G(te, r.sel)], h);
    pred(te, 3) = metabric_predict([clin(tr, :), G(tr, r.wide.sel)], Ft, r.wide.b, ...
                                   [clin(te, :), G(te, r.wide.sel)], h);
    x = D.time(te);
    st = D.status(te);
    [Gx, Gh] = cens_km(D.time(tr), D.status(tr) == 0, x, h);
    ev = x <= h & st > 0;
    wk = zeros(nnz(te), 1);
    wk(ev) = 1 ./ Gx(ev);
    wk(x > h) = 1 / Gh;
    w(te) = wk;
    y(te) = double(x <= h & st == 1);
    fits(k) = struct('sel', r.sel, 'gamma', r.gamma, 'kappa', r.kappa, 'ic', r.ic, ...
                     'sel_wider', r.wide.sel, 'gamma_wider', r.wide.gamma, 'kappa_wider', r.wide.kappa, ...
                     'ic_wider', r.wide.ic, 'init_probes', r.init_probes, 'n_train', nnz(tr), ...
                     'events', [sum(D.status(tr) == 1), sum(D.status(tr) == 2), sum(D.status(tr) == 0)], ...
                     'Gh', Gh, 'Gmin', min([Gx(ev); Gh]), 'elapsed', toc(t));
    fprintf(['GSE5479 validation, partition %d, group %d: %d probes (default rule), %d (wider kappa set); ' ...
             '%.0f s\n'], part, k, numel(r.sel), numel(r.wide.sel), fits(k).elapsed);
end
a = struct('fold', fold, 'pred', pred, 'w', w, 'y', y, 'fits', fits, 'partition', part, ...
           'horizon', h, 'probe', {probe});
end

function [Gx, Gh] = cens_km(t, c, x, h)
% Kaplan-Meier estimate of the censoring distribution: Gx = G(x-), Gh = G(h)
[ux, ~, g] = unique(t(:));
d = accumarray(g, double(c(:)), [numel(ux), 1]);
nk = accumarray(g, 1, [numel(ux), 1]);
Y = flipud(cumsum(flipud(nk)));
Gr = [1; cumprod(1 - d ./ Y)];
Gx = Gr(1 + sum(ux(:)' < x(:), 2));
Gh = Gr(1 + sum(ux <= h));
end
