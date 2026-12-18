function Metabric(mode)
%METABRIC  The METABRIC analyses (Section 5 and Supplementary Section S7).
%
%   Metabric            every analysis of METABRIC_SETTINGS, then output/metabric/metabric_*.csv
%                       and .tex
%   Metabric('check')   the same on 200 genes (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
S = metabric_settings();
na = numel(S.analyses);
run_units(o, 'mb', 1:na);
run_units(o, 'mbsi', S.si);
A = cell(1, na);
for k = 1:na
    f = unit_files(o, 'mb', k);
    A{k} = load(f{1});
end
out = fullfile(o.out, 'metabric');
if ~exist(out, 'dir'), mkdir(out); end
D = metabric_data(o);
if o.check, nmax = o.probes; else, nmax = []; end

an = S.analyses(1);
t = min(D.time, an.horizon);
st = D.status; st(D.time > an.horizon) = 0;
F = fg_prepare(t, double(st > 0), st, D.cohort);
k5 = find(F.ux >= 60, 1); k10 = find(F.ux >= 120, 1);
T = table((1:5)', accumarray(D.cohort, 1, [5 1]), accumarray(D.cohort, double(D.discovery), [5 1]), ...
          accumarray(D.cohort, double(st == 1), [5 1]), accumarray(D.cohort, double(st == 2), [5 1]), ...
          accumarray(D.cohort, double(st == 0), [5 1]), F.Gleft(k5, :)', F.Gleft(k10, :)', ...
          'VariableNames', {'cohort', 'n', 'discovery', 'bc_deaths', 'other_deaths', 'censored', ...
                            'G_5y', 'G_10y'});
writetable(T, fullfile(out, 'metabric_cohorts.csv'));
disp(T);

for a = 1:na
    m = A{a};
    r = m.r;
    has_si = ismember(a, S.si);
    if ~has_si && isempty(r.sel), continue; end
    q = numel(m.clin_names);
    sel = r.sel;
    g = m.gene(sel);
    w = numel(sel);
    ig = q + (1:w);
    if has_si
        f = unit_files(o, 'mbsi', a);
        si = load(f{1});
        if ~isequal(si.r.sel(:), r.sel(:))
            error('Metabric:si', '%s: the screen refit selects other genes (%s) than the fit (%s)', ...
                  S.analyses(a).name, mat2str(si.r.sel), mat2str(r.sel));
        end
        sW = si.r.W(ig); slo = si.r.lo(ig); shi = si.r.hi(ig); sp = si.r.pval(ig);
    else
        sW = nan(w, 1); slo = sW; shi = sW; sp = sW;
    end
    T = table(g(:), r.beta(:), r.b(ig), r.se(ig), r.p(ig), sW(:), slo(:), shi(:), sp(:), ...
              m.val.b(ig), m.val.se(ig), m.val.lo(ig), m.val.hi(ig), m.val.p(ig), ...
              'VariableNames', {'gene', 'sced_estimate', 'disc_refit', 'disc_se', 'disc_wald_p', ...
                                'screen_estimate', 'screen_lower', 'screen_upper', 'screen_p', ...
                                'val_estimate', 'val_se', 'val_lower', 'val_upper', 'val_p'});
    T.val_hr = exp(T.val_estimate);
    T.val_hr_lower = exp(T.val_lower);
    T.val_hr_upper = exp(T.val_upper);
    writetable(T, fullfile(out, ['metabric_genes_' S.analyses(a).name '.csv']));
    fprintf(['%s: gamma = %.3g, kappa = %.3g; discovery %d patients (%d, %d, %d), validation %d ' ...
             '(%d, %d, %d); validation Wald test of the %d genes: chi2 = %.2f, p = %.3g\n'], ...
            S.analyses(a).label, r.gamma, r.kappa, m.counts_disc, m.counts_val, w, m.val.wald, m.val.pwald);
    disp(T);
    L = {sprintf('%% METABRIC, %s: genes selected by SCED on the discovery half and their Fine-Gray coefficients on the validation half', ...
                 S.analyses(a).label), ...
         sprintf('%% SCED: gamma = %.3g, kappa = %.3g; validation Wald test of the genes: chi2 = %.2f on %d df, p = %s.', ...
                 r.gamma, r.kappa, m.val.wald, w, pfmt(m.val.pwald)), ...
         '\begin{tabular}{lrrrrrrr}', '\toprule', ...
         ' & \multicolumn{5}{c}{Discovery half} & \multicolumn{2}{c}{Validation half} \\', ...
         '\cmidrule(lr){2-6}\cmidrule(lr){7-8}', ...
         'Gene & $\hat\beta$ & SE & Wald $p$ & Screen interval & Screen $p$ & $\hat\beta$ (95\% interval) & $p$ \\', ...
         '\midrule'};
    if ~has_si, L{1} = [L{1} ' (no screen)']; end
    for k = 1:w
        L{end + 1} = sprintf('%s & %s & %.3f & %s & %s & %s & %s %s & %s \\\\', g{k}, num3(r.b(ig(k))), ...
                             r.se(ig(k)), pfmt(r.p(ig(k))), ci2(slo(k), shi(k)), ...
                             pfmt(sp(k)), num3(m.val.b(ig(k))), ci2(m.val.lo(ig(k)), m.val.hi(ig(k))), ...
                             pfmt(m.val.p(ig(k))));  %#ok<AGROW>
    end
    if w == 0, L{end + 1} = '\multicolumn{8}{l}{No gene selected} \\'; end
    L = [L, {'\bottomrule', '\end{tabular}'}];  %#ok<AGROW>
    write_lines(fullfile(out, ['metabric_genes_' S.analyses(a).name '.tex']), L);
end

rows = {};
for a = 1:na
    an = S.analyses(a);
    if isinf(an.ngenes), continue; end
    m = A{a};
    ini = m.r.init_genes(:)';
    if isempty(ini), continue; end
    Ad = metabric_design(D, an, nmax);
    v = Ad.v;
    q = size(v.clin, 2);
    Fv = fg_prepare(v.time, double(v.status > 0), v.status, v.strata);
    J = metabric_refit([v.clin, v.G(:, ini)], Fv, q);
    for k = 1:numel(ini)
        s1 = metabric_refit([v.clin, v.G(:, ini(k))], Fv, q);
        rows(end + 1, :) = {an.name, m.gene{ini(k)}, ismember(ini(k), m.r.sel), J.b(q + k), J.se(q + k), ...
                            J.p(q + k), s1.b(q + 1), s1.se(q + 1), s1.p(q + 1)};  %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'analysis', 'gene', 'kept_by_sced', 'val_joint_estimate', ...
               'val_joint_se', 'val_joint_p', 'val_single_estimate', 'val_single_se', 'val_single_p'});
writetable(T, fullfile(out, 'metabric_initial.csv'));
disp(T);
tex_an = {'erpos', 'erpos_h180', 'main', 'h180'};
tex_lab = {'ER-positive patients, ten years (primary analysis)', 'ER-positive patients, fifteen years', ...
           'All patients, ten years', 'All patients, fifteen years'};
L = {'% METABRIC: genes of the relaxed LASSO initial value, kept or removed by SCED, and their Fine-Gray coefficients on the validation half', ...
     '% Joint: with the clinical covariates and the other genes of the initial value; one at a time: with the clinical covariates.', ...
     '\begin{tabular}{llrrrr}', '\toprule', ...
     ' & & \multicolumn{2}{c}{Joint} & \multicolumn{2}{c}{One at a time} \\', ...
     '\cmidrule(lr){3-4}\cmidrule(lr){5-6}', ...
     'Gene & SCED & $\hat\beta$ (SE) & $p$ & $\hat\beta$ (SE) & $p$ \\', '\midrule'};
for k = 1:numel(tex_an)
    ii = find(strcmp(T.analysis, tex_an{k}));
    if isempty(ii), continue; end
    if numel(L) > 8, L{end + 1} = '\addlinespace'; end  %#ok<AGROW>
    L{end + 1} = sprintf('\\multicolumn{6}{l}{\\textit{%s}} \\\\', tex_lab{k});  %#ok<AGROW>
    for i = ii(:)'
        if T.kept_by_sced(i), kept = 'kept'; else, kept = 'removed'; end
        L{end + 1} = sprintf('%s & %s & %s (%.3f) & %s & %s (%.3f) & %s \\\\', strrep(T.gene{i}, '_', '\_'), ...
                             kept, num3(T.val_joint_estimate(i)), T.val_joint_se(i), pfmt(T.val_joint_p(i)), ...
                             num3(T.val_single_estimate(i)), T.val_single_se(i), pfmt(T.val_single_p(i)));  %#ok<AGROW>
    end
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines(fullfile(out, 'metabric_initial.tex'), L);

rows = {};
for a = [1 3]
    m = A{a};
    q = numel(m.clin_names);
    for k = 1:q
        rows(end + 1, :) = {S.analyses(a).name, m.clin_names{k}, m.r.b(k), m.r.se(k), m.val.b(k), m.val.se(k), ...
                            m.val.p(k), m.val_clin.b(k), m.val_clin.se(k), m.val_clin.p(k)};  %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'analysis', 'covariate', 'disc_estimate', 'disc_se', 'val_estimate', ...
               'val_se', 'val_p', 'val_clin_only_estimate', 'val_clin_only_se', 'val_clin_only_p'});
writetable(T, fullfile(out, 'metabric_clinical.csv'));

rows = {};
for k = 1:na
    p = A{k}.pred;
    for j = 1:numel(p.times)
        for i = 1:numel(p.models)
            db = squeeze(p.boot_brier(:, i, j) - p.boot_brier(:, 2, j));
            da = squeeze(p.boot_auc(:, i, j) - p.boot_auc(:, 2, j));
            ipa = 1 - p.brier(i, j) / p.brier(1, j);
            rows(end + 1, :) = {S.analyses(k).name, p.times(j), p.models{i}, p.brier(i, j), ipa, ...
                                p.brier(i, j) - p.brier(2, j), prc(db, 2.5), prc(db, 97.5), p.auc(i, j), ...
                                p.auc(i, j) - p.auc(2, j), prc(da, 2.5), prc(da, 97.5), p.ncase(j), ...
                                p.nctrl(j), p.ncens(j)};  %#ok<AGROW>
        end
    end
end
T = cell2table(rows, 'VariableNames', {'analysis', 'months', 'model', 'brier', 'ipa', ...
               'brier_minus_clinical', 'lower', 'upper', 'auc', 'auc_minus_clinical', 'auc_lower', ...
               'auc_upper', 'cases', 'controls', 'censored'});
writetable(T, fullfile(out, 'metabric_prediction.csv'));
disp(T);

rows = {};
for k = 1:na
    a = A{k};
    gs = a.gene(a.r.sel);
    gi = a.gene(a.r.init_genes);
    rows(end + 1, :) = {S.analyses(k).name, a.counts_disc(1), a.counts_disc(2), a.counts_disc(3), ...
                        a.r.gamma, a.r.kappa, log(max(a.counts_disc(2) + a.counts_disc(3), 2)) * a.r.kappa, ...
                        a.r.ic, numel(a.r.init_genes), numel(a.r.sel), strjoin(reshape(gs, 1, []), ' '), ...
                        a.val.wald, a.val.pwald, strjoin(reshape(gi, 1, []), ' ')};  %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'analysis', 'n_disc', 'bc_deaths', 'other_deaths', 'gamma', ...
               'kappa', 'threshold', 'ic', 'n_init_genes', 'n_genes', 'genes', 'val_wald', 'val_p', ...
               'init_genes'});
T.wider_kappa = nan(na, 1);
T.wider_genes = repmat({''}, na, 1);
for k = 1:na
    if isfield(A{k}.r, 'wide')
        T.wider_kappa(k) = A{k}.r.wide.kappa;
        T.wider_genes{k} = strjoin(reshape(A{k}.gene(A{k}.r.wide.sel), 1, []), ' ');
    end
end
writetable(T, fullfile(out, 'metabric_sensitivity.csv'));
disp(T);

cfg = sced_default_cfg();
xi_of = @(r) fit_xi(r, cfg);
rows = {};
for k = 1:na
    ak = S.analyses(k);
    if ~isinf(ak.ngenes), continue; end
    j = find(arrayfun(@(x) strcmp(x.subset, ak.subset) && x.horizon == ak.horizon && ...
                      x.strata == ak.strata && ~isinf(x.ngenes), S.analyses), 1);
    if isempty(j), continue; end
    Ak = A{k}; Aj = A{j};
    n = Ak.counts_disc(1);
    pk = numel(Ak.clin_names) + numel(Ak.gene);
    pj = numel(Aj.clin_names) + numel(Aj.gene);
    dfj = numel(Aj.clin_names) + numel(Aj.r.sel);
    gj = Aj.gene(Aj.r.sel);
    instart = ismember(gj, Ak.gene(Ak.r.init_genes));
    rows(end + 1, :) = {ak.name, strjoin(reshape(Ak.gene(Ak.r.sel), 1, []), ' '), Ak.r.ic, ...
                        S.analyses(j).name, strjoin(reshape(gj, 1, []), ' '), Aj.r.ic, ...
                        Aj.r.ic + dfj * xi_of(Ak.r) * (log(pk) - log(pj)) / n, ...
                        strjoin(reshape(gj(instart), 1, []), ' ')};  %#ok<AGROW>
end
if ~isempty(rows)
    T = cell2table(rows, 'VariableNames', {'analysis', 'genes', 'ic', 'analysis_2000', 'genes_2000', ...
                   'ic_2000', 'ic_2000_estimate_all_genes', 'genes_2000_in_start'});
    writetable(T, fullfile(out, 'metabric_allgenes.csv'));
    disp(T);
end

rows = {};
for a = 1:na
    an = S.analyses(a);
    if isinf(an.ngenes), continue; end
    Ad = metabric_design(D, an, nmax);
    d = Ad.d;
    Fd = fg_prepare(d.time, double(d.status > 0), d.status, d.strata);
    q = numel(Ad.clin_names);
    sel = A{a}.r.sel(:)';
    n = Fd.n;
    p = q + size(d.G, 2);
    cost = (log(n) + 2 * xi_of(A{a}.r) * log(p)) / 2;
    Z0 = [d.clin, d.G(:, sel)];
    b0 = psh_newton(Z0, Fd);
    f0 = fg_core(Z0 * b0, Fd);
    oth = setdiff(1:size(d.G, 2), sel);
    k = size(Z0, 2);
    [~, g, H] = fg_hess([b0; zeros(numel(oth), 1)], [Z0, d.G(:, oth)], Fd);
    Hcg = H(1:k, k + 1:end);
    heff = diag(H(k + 1:end, k + 1:end)) - sum(Hcg .* (H(1:k, 1:k) \ Hcg), 1)';
    sc = (n / 4) * g(k + 1:end) .^ 2 ./ heff;
    sc(~isfinite(sc)) = -Inf;
    [~, ord] = sort(sc, 'descend');
    ord = ord(1:min(10, numel(ord)));
    gain = zeros(numel(ord), 1);
    for j = 1:numel(ord)
        Z1 = [Z0, d.G(:, oth(ord(j)))];
        b1 = psh_newton(Z1, Fd, [b0; 0]);
        gain(j) = n * (f0 - fg_core(Z1 * b1, Fd)) / 2;
    end
    [gain, jj] = sort(gain, 'descend');
    addg = Ad.gene(oth(ord(jj)));
    rml = nan(1, numel(sel));
    for j = 1:numel(sel)
        Z2 = [d.clin, d.G(:, sel([1:j - 1, j + 1:end]))];
        b2 = psh_newton(Z2, Fd);
        rml(j) = n * (fg_core(Z2 * b2, Fd) - f0) / 2;
    end
    top = strjoin(arrayfun(@(j) sprintf('%s %.2f', addg{j}, gain(j)), 1:min(5, numel(gain)), ...
                           'UniformOutput', false), '; ');
    rmv = strjoin(arrayfun(@(j) sprintf('%s %.2f', Ad.gene{sel(j)}, rml(j)), 1:numel(sel), ...
                           'UniformOutput', false), '; ');
    rows(end + 1, :) = {an.name, n, p, cost, strjoin(reshape(Ad.gene(sel), 1, []), ' '), addg{1}, ...
                        gain(1), top, rmv};  %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'analysis', 'n_disc', 'p', 'cost_per_gene', 'genes', ...
               'best_added_gene', 'best_added_gain', 'added_top5', 'removal_loss'});
writetable(T, fullfile(out, 'metabric_criterion.csv'));
disp(T);
fprintf('written %s/metabric_*.csv\n', out);
end

function v = prc(x, p)
% percentile (linear interpolation between order statistics)
x = sort(x(:));
x = x(isfinite(x));
if isempty(x), v = NaN; return; end
h = (numel(x) - 1) * p / 100 + 1;
lo = floor(h);
v = x(lo) + (h - lo) * (x(min(lo + 1, numel(x))) - x(lo));
end

function s = num3(x)
s = sprintf('%.3f', x);
if strcmp(s, '-0.000'), s = '0.000'; end
if s(1) == '-', s = ['$-' s(2:end) '$']; end
end

function s = ci2(lo, hi)
if isnan(lo) || isnan(hi), s = '--'; return; end
s = sprintf('(%s, %s)', lim2(lo), lim2(hi));
end

function s = lim2(x)
if isinf(x)
    if x < 0, s = '$-\infty$'; else, s = '$\infty$'; end
    return;
end
s = sprintf('%.2f', x);
if strcmp(s, '-0.00'), s = '0.00'; end
if s(1) == '-', s = ['$-' s(2:end) '$']; end
end

function s = pfmt(p)
% p-value: three decimals, below 0.001 in scientific notation with two significant digits
if isnan(p), s = '--'; return; end
if p >= 1e-3, s = sprintf('%.3f', p); return; end
e = floor(log10(p));
m = p / 10 ^ e;
if round(m, 1) >= 10, m = m / 10; e = e + 1; end
s = sprintf('$%.1f\\times10^{%d}$', m, e);
end

function xi = fit_xi(r, cfg)
% the EBIC parameter of the rule of a METABRIC_FIT result
if isfield(r, 'ebic_xi'), xi = r.ebic_xi; else, xi = cfg.ebic_xi; end
end
