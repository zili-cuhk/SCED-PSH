function Table5(mode)
%TABLE5  Table 5 and Supplementary Section S6.1: internal validation of the five-year predictions,
%   GSE5479 data.
%
%   Table5            writes output/table5_gse5479_prediction.tex and .csv,
%                     table5_gse5479_partitions.tex and .csv, and table5_gse5479_summary.txt
%   Table5('check')   the same on the first 200 probes (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
S = gse5479_settings();
P = S.cv_partitions;
run_units(o, 'gse', 1);
run_units(o, 'gsecv', 1:P);
f = unit_files(o, 'gse', 1);
m = load(f{1});
full_sel = m.r.sel(:)';
probe = m.probe;
A = cell(P, 1);
for r = 1:P
    f = unit_files(o, 'gsecv', r);
    A{r} = load(f{1});
end
n = numel(A{1}.fold);
K = numel(A{1}.fits);
for r = 1:P
    a = A{r};
    cnt = accumarray(a.fold(:), 1);
    if numel(cnt) ~= K || any(cnt ~= n / K) || any(~isfinite(a.pred(:))) || any(~isfinite(a.w)) || ...
            any(a.w < 0) || ~isequal(a.probe, probe) || a.horizon ~= S.cv_horizon
        error('Table5:check', 'partition %d is not complete or does not match the settings', r);
    end
end
same = 0;
for r = 1:P
    for q = r + 1:P
        same = same + isequal(A{r}.fold, A{q}.fold);
    end
end
models = {'Clinical only', 'Default grid', 'Wider grid'};
score = zeros(P, 3);
for r = 1:P
    score(r, :) = mean(A{r}.w .* (A{r}.y - A{r}.pred) .^ 2, 1);
end
dif = score(:, 2:3) - score(:, 1);
fits = [];
for r = 1:P
    fits = [fits; A{r}.fits(:)];  %#ok<AGROW>
end
nf = numel(fits);
sel = {fits.sel};
selw = {fits.sel_wider};
ns = [zeros(nf, 1), cellfun(@numel, sel(:)), cellfun(@numel, selw(:))];
PR = zeros(n, P, 3);
for r = 1:P
    PR(:, r, :) = reshape(A{r}.pred, n, 1, 3);
end
vari = reshape(median(std(PR, 0, 2), 1), 1, 3);

T = table(models', min(ns, [], 1)', max(ns, [], 1)', sum(ns == 0, 1)', repmat(nf, 3, 1), ...
          mean(score, 1)', [NaN; mean(dif, 1)'], vari', ...
          'VariableNames', {'model', 'probes_min', 'probes_max', 'fits_without_probes', 'fits', ...
                            'brier_mean', 'brier_difference', 'prediction_variability'});
disp(T);
L = {'% Table 5. Internal validation of five-year cumulative incidence, GSE5479 data (Section 4).', ...
     sprintf(['%% %d random partitions of the %d patients into %d groups (stream mrg32k3a, seed %d); ' ...
              '%d training sets of %d patients; horizon %d months.'], P, n, K, S.cv_seed, nf, n - n / K, ...
             S.cv_horizon), ...
     '\begin{tabular}{lrrrrr}', '\toprule', ...
     '& \multicolumn{2}{c}{Training fits} & \multicolumn{2}{c}{Brier score} & Prediction\\', ...
     '\cmidrule(lr){2-3}\cmidrule(lr){4-5}', ...
     'Model & Probes & No probes & Mean & Difference & variability\\', '\midrule'};
for j = 1:3
    if j == 1
        d = '---';
    else
        d = sgn5(mean(dif(:, j - 1)), true);
    end
    L{end + 1} = sprintf('%s & %s & %d/%d & %.5f & %s & %.4f \\\\', models{j}, range_(ns(:, j)), ...
                         sum(ns(:, j) == 0), nf, mean(score(:, j)), d, vari(j));  %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'table5_gse5479_prediction');
write_lines([base '.tex'], L);
writetable(T, [base '.csv']);

U = table((1:P)', score(:, 1), score(:, 2), score(:, 3), dif(:, 1), dif(:, 2), ...
          'VariableNames', {'partition', 'clinical', 'default', 'wider', 'default_minus_clinical', ...
                            'wider_minus_clinical'});
L = {'% Supplementary Section S6.1. Brier score at five years in each partition of Table 5 (GSE5479 data).', ...
     '\begin{tabular}{crrrrr}', '\toprule', ...
     'Partition & Clinical & Default & Wider & Default minus clinical & Wider minus clinical\\', '\midrule'};
for r = 1:P
    L{end + 1} = sprintf('%d & %.5f & %.5f & %.5f & %s & %s \\\\', r, score(r, :), sgn5(dif(r, 1), false), ...
                         sgn5(dif(r, 2), false));  %#ok<AGROW>
end
L{end + 1} = sprintf('\\midrule Mean & %.5f & %.5f & %.5f & %s & %s \\\\', mean(score, 1), ...
                     sgn5(mean(dif(:, 1)), false), sgn5(mean(dif(:, 2)), false));
L = [L, {'\bottomrule', '\end{tabular}'}];
base2 = fullfile(o.out, 'table5_gse5479_partitions');
write_lines([base2 '.tex'], L);
writetable(U, [base2 '.csv']);

fullname = label_probes(probe(full_sel));
S1 = {};
S1{end + 1} = sprintf(['partitions in which the model had a lower Brier score than the clinical model: ' ...
                       'default grid %d of %d, wider grid %d of %d'], sum(dif(:, 1) < 0), P, sum(dif(:, 2) < 0), P);
S1{end + 1} = sprintf(['probes selected per training set (%d sets): default grid median %g, range %s, none in ' ...
                       '%d; wider grid median %g, range %s, none in %d'], nf, median(ns(:, 2)), range_(ns(:, 2)), ...
                      sum(ns(:, 2) == 0), median(ns(:, 3)), range_(ns(:, 3)), sum(ns(:, 3) == 0));
S1{end + 1} = sprintf('full-sample analysis of Table 4: %d probes (%s)', numel(full_sel), strjoin(fullname, ', '));
for j = 2:3
    if j == 2, ss = sel; else, ss = selw; end
    hit = cellfun(@(s) numel(intersect(s, full_sel)), ss(:));
    h = accumarray(hit + 1, 1, [numel(full_sel) + 1, 1])';
    per = arrayfun(@(k) sum(cellfun(@(s) any(s == full_sel(k)), ss)), 1:numel(full_sel));
    S1{end + 1} = sprintf(['%s: training sets with 0, 1, ..., %d of these probes: %s; each probe ' ...
                           'selected in (%s): %s'], lower(models{j}), numel(full_sel), mat2str(h), ...
                          strjoin(fullname, ', '), mat2str(per));  %#ok<AGROW>
    allsel = [ss{:}];
    if isempty(allsel)
        S1{end + 1} = sprintf('%s: no probe selected in any training set', lower(models{j}));  %#ok<AGROW>
    else
        c = accumarray(allsel(:), 1, [numel(probe), 1]);
        [cs, ord] = sort(c, 'descend');
        top = ord(cs > 0);
        top = top(1:min(6, numel(top)));
        tl = label_probes(probe(top));
        S1{end + 1} = sprintf(['%s: %d different probes selected; most often: %s'], lower(models{j}), nnz(c), ...
                              strjoin(cellfun(@(s, k) sprintf('%s %d', s, k), tl(:)', num2cell(c(top)'), ...
                                              'UniformOutput', false), ', '));  %#ok<AGROW>
    end
    J = jaccard_pairs(ss);
    both = isnan(J);
    S1{end + 1} = sprintf(['%s: Jaccard index over the %d pairs of training sets: %d pairs with two empty ' ...
                           'sets (left out), %d disjoint pairs of the other %d, mean index %.3f'], ...
                          lower(models{j}), numel(J), sum(both), sum(J(~both) == 0), sum(~both), ...
                          mean(J(~both)));  %#ok<AGROW>
end
y0 = A{1}.y;
cens_h = arrayfun(@(r) sum(A{r}.w == 0), 1:P);
S1{end + 1} = sprintf(['held-out patients: events of interest by %d months %d, censored by then (weight 0) %s ' ...
                       'per partition; smallest censoring survival G used: %.3f; partitions with the same groups: %d'], ...
                      S.cv_horizon, sum(y0), mat2str(cens_h), min([fits.Gmin]), same);
S1{end + 1} = sprintf('computing time of the 25 training sets: %.0f s', sum([fits.elapsed]));
write_lines(fullfile(o.out, 'table5_gse5479_summary.txt'), S1);
fprintf('%s\n', S1{:});
fprintf('written %s.tex and .csv, %s.tex and .csv and table5_gse5479_summary.txt\n', base, base2);
end

function s = range_(v)
if min(v) == max(v)
    s = sprintf('%d', min(v));
else
    s = sprintf('%d--%d', min(v), max(v));
end
end

function s = sgn5(x, plus)
% five decimals; minus in math mode; with plus, also the plus sign
if abs(x) < 5e-6, x = 0; end
if x < 0
    s = sprintf('$-%.5f$', -x);
elseif plus
    s = sprintf('$+%.5f$', x);
else
    s = sprintf('%.5f', x);
end
end

function lab = label_probes(pr)
% probe names with their gene symbols (GSE5479_GENES), e.g. SEQ370 (VIM)
gene = gse5479_genes(pr);
lab = pr;
for k = 1:numel(pr)
    if ~isempty(gene{k}), lab{k} = sprintf('%s (%s)', pr{k}, gene{k}); end
end
end

function J = jaccard_pairs(sets)
% Jaccard index of every pair of sets (NaN when both sets are empty)
m = numel(sets);
J = nan(m * (m - 1) / 2, 1);
k = 0;
for i = 1:m
    for j = i + 1:m
        k = k + 1;
        u = numel(union(sets{i}, sets{j}));
        if u > 0
            J(k) = numel(intersect(sets{i}, sets{j})) / u;
        end
    end
end
end
