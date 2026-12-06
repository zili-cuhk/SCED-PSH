function TableS9(mode)
%TABLES9  Supplementary Table S9: path of the SCED fit of the main analysis of the GSE5479 data
%   (Table 4) over kappa = 0.030, 0.035, ..., 0.120, with gamma held at its selected value and the
%   same initial value: the probes in the model and the EBIC of eq. (10) with xi = 1, divided by
%   n.  Consecutive values of kappa with the same probes and the same EBIC (3 decimals) share a
%   row; coefficients that pass the screening of Algorithm 1 but stay below 1e-8 in absolute value
%   are counted as selected and reported separately.
%
%   TableS9            writes output/tableS9_gse5479_kappa_path.tex and .csv (every kappa)
%   TableS9('check')   the same code on the first 200 probes (results/check)
%
%   Computation: the main GSE5479 analysis (GSE5479_UNIT, unit 'gse' 1; shared with Table 4); about
%   a minute.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'gse', 1);
f = unit_files(o, 'gse', 1);
a = load(f{1});
P = a.r.path;
K = numel(P);
key = cell(K, 1);
ebic = zeros(K, 1);
for k = 1:K
    key{k} = sprintf('%d,', P(k).sel);
    ebic(k) = round(2 * P(k).ic, 3);               % 2 x EBIC/(2n) of SCED_EBIC
end
% rows: runs of consecutive kappa with the same probes and the same EBIC
first = 1;
rows = zeros(0, 2);
for k = 2:K + 1
    if k > K || ~strcmp(key{k}, key{first}) || ebic(k) ~= ebic(first)
        rows(end + 1, :) = [first, k - 1]; %#ok<AGROW>
        first = k;
    end
end
[~, init_lab] = gse5479_genes(a.probe(a.r.init_probes));
L = {sprintf(['%% Table S9. Path of the SCED fit of the main analysis over kappa, gamma = %.3g (selected), ' ...
              'the same initial value; EBIC (10) with xi = 1, divided by n.'], a.r.gamma), ...
     ['% Initial value (relaxed LASSO): ' joinc(init_lab, ', ') '.'], ...
     '\begin{tabular}{lll}', '\toprule', '$\kappa$ & Probes in the model & EBIC \\', '\midrule'};
for i = 1:size(rows, 1)
    k1 = rows(i, 1);  k2 = rows(i, 2);
    if k1 == k2
        kl = sprintf('%.3f', P(k1).kappa);
    else
        kl = sprintf('%.3f--%.3f', P(k1).kappa, P(k2).kappa);
    end
    d = describe(a.probe(P(k1).sel), P(k1).b);
    if any(abs([P(k1:k2).kappa] - a.r.kappa) < 1e-12), d = [d ' (selected)']; end %#ok<AGROW>
    L{end + 1} = sprintf('%s & %s & %.3f \\\\', kl, d, ebic(k1)); %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
base = fullfile(o.out, 'tableS9_gse5479_kappa_path');
write_lines([base '.tex'], L);
T = table([P.kappa]', [P.ic]', 2 * [P.ic]', arrayfun(@(x) numel(x.sel), P(:)), ...
          arrayfun(@(x) sum(abs(x.b) < 1e-8), P(:)), ...
          arrayfun(@(x) joinc(a.probe(x.sel), '; '), P(:), 'UniformOutput', false), ...
          arrayfun(@(x) joinc(gse5479_genes(a.probe(x.sel)), '; '), P(:), 'UniformOutput', false), ...
          arrayfun(@(x) joinc(arrayfun(@(v) sprintf('%.3g', v), x.b(:)', 'UniformOutput', false), '; '), ...
                   P(:), 'UniformOutput', false), ...
          'VariableNames', {'kappa', 'ebic_half', 'ebic_over_n', 'n_probes', 'n_below_1e8', 'probes', ...
                            'genes', 'coefficients'});
disp(T);
writetable(T, [base '.csv']);
fprintf('written %s.tex and .csv\n', base);
end


function d = describe(pr, b)
% the probes of one fit: gene symbols, with coefficients below 1e-8 counted separately
[~, lab] = gse5479_genes(pr);
tiny = abs(b(:)') < 1e-8;
nt = nnz(tiny);
if isempty(pr)
    d = 'none';
elseif nt == 0
    d = strjoin(lab, ', ');
elseif nt == 1 && nt < numel(pr)
    d = [strjoin(lab(~tiny), ', ') ', and one probe with $|\hat\beta_j|<10^{-8}$'];
else
    d = sprintf('%d probes, %d of them with $|\\hat\\beta_j|<10^{-8}$', numel(pr), nt);
end
end


function s = joinc(c, d)
% STRJOIN, also for an empty list
if isempty(c), s = ''; else, s = strjoin(c, d); end
end
