function res = table4_gse5479(data, out_dir)
%TABLE4_GSE5479  Section 4 and Table 4: SCED applied to the GSE5479 bladder cancer data.
%
%   res = TABLE4_GSE5479(data, out_dir)
%   data    : folder with the three public files of PREPARE_GSE5479 (GEO processed expression
%             data and supplementary file 1 of Dyrskjot et al., 2007), or the .csv it writes
%   out_dir : folder for the results (default ./output): table4_gse5479.tex/.csv,
%             table4_sensitivity.csv, table4_kappa_path.csv and the analysis data
%             gse5479_analysis.csv
%
%   Data (PREPARE_GSE5479): 300 patients; event of interest progression or death from bladder
%   cancer, competing event death from other or unknown causes; 1341 probes.
%   Model: the probes, standardized, are penalized; the clinical covariates age (per 10 years,
%   centered), male sex, stage T1 (vs Ta), high grade and BCG/MMC instillation are unpenalized.
%   SCED as in the simulations with larger p: lambda = log(n0); block-coordinate update (blocks of
%   10 covariates, updated cyclically); (gamma, kappa) on the candidate set of SCED_DEFAULT_CFG
%   chosen by the EBIC of eq. (10) with xi = 1; initial value by SCED_INIT (relaxed LASSO, with the
%   clinical covariates unpenalized, since p > n1).
%   Table 4: the unpenalized Fine-Gray model with the clinical covariates and the selected probes,
%   with Fine-Gray sandwich standard errors and Wald p-values (descriptive: not adjusted for the
%   selection).
%   Sensitivity analyses (table4_sensitivity.csv): (a) deaths without progression dated at the
%   death instead of the last clinic visit; (b) age as the only unpenalized covariate; (c) blocks
%   visited in a random order in every sweep (fixed seed); each also with the kappa values of
%   the candidate set extended by those of the full grid of the pilot study, 0.10, 0.15 and 0.20
%   (kappa_set = 'wider'; the pilot study chose kappa <= 0.07 because these larger values gave
%   more false negatives).
%   table4_kappa_path.csv: the SCED fits of the main analysis at its gamma for kappa from 0.03
%   to 0.12 (probes in the model, their coefficients and the EBIC/2).
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'output'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
kappa_wide = [0.10 0.15 0.20];                 % the other kappa values of the pilot grid (README)
kappa_path = 0.03:0.005:0.12;
D = gse5479_load(data, fullfile(out_dir, 'gse5479_analysis.csv'));
vn = D.Properties.VariableNames;
probe = vn(startsWith(vn, 'SEQ'));
G = D{:, probe};
G = (G - mean(G, 1)) ./ std(G, 0, 1);
age10 = (D.age - mean(D.age)) / 10;
clin = [age10, D.male, D.stage_T1, D.grade_high, D.bcg_mmc];
clin_names = {'Age (per 10 years)', 'Male', 'Stage T1 (vs Ta)', 'High grade', 'BCG/MMC instillation'};
fprintf('GSE5479: n = %d, %d probes, %d events of interest, %d competing events, %d censored\n', ...
        height(D), numel(probe), sum(D.status == 1), sum(D.status == 2), sum(D.status == 0));

t = tic;
main = gse5479_fit(clin, G, D.time, D.status, ...
                   struct('kappa_wide', kappa_wide, 'kappa_path', kappa_path));
fprintf('main analysis: gamma = %.3g, kappa = %.3g, %d probes selected (%s); %.1f s\n', ...
        main.gamma, main.kappa, numel(main.sel), joinc(probe(main.sel), ', '), toc(t));
sa = gse5479_fit(clin, G, D.time_death, D.status, struct('kappa_wide', kappa_wide));
sb = gse5479_fit(age10, G, D.time, D.status, struct('kappa_wide', kappa_wide));
sc = gse5479_fit(clin, G, D.time, D.status, struct('kappa_wide', kappa_wide, 'random_order', true));

% Table 4
names = [clin_names, probe(main.sel)];
kind = [repmat({'clinical'}, 1, numel(clin_names)), repmat({'probe'}, 1, numel(main.sel))];
T = table(names(:), kind(:), main.b, main.se, main.p, 'VariableNames', ...
          {'Covariate', 'Type', 'Estimate', 'SE', 'p_value'});
disp(T);
writetable(T, fullfile(out_dir, 'table4_gse5479.csv'));
L = {'% Table 4. Fine-Gray model with the clinical covariates and the probes selected by SCED, GSE5479 data', ...
     sprintf('%% (n = %d; %d events of interest, %d competing events). SCED: gamma = %.3g, kappa = %.3g.', ...
             height(D), sum(D.status == 1), sum(D.status == 2), main.gamma, main.kappa), ...
     '% Sandwich standard errors; p-values are descriptive (not adjusted for the selection).', ...
     '\begin{tabular}{lrrr}', '\toprule', 'Covariate & $\hat\beta$ & SE & $p$-value \\', '\midrule', ...
     '\multicolumn{4}{l}{\textit{Clinical covariates (unpenalized)}} \\'};
for k = 1:numel(names)
    if k == numel(clin_names) + 1
        L = [L, {'\addlinespace', '\multicolumn{4}{l}{\textit{Probes selected by SCED}} \\'}]; %#ok<AGROW>
    end
    L{end + 1} = sprintf('%s & %.3f & %.3f & %s \\\\', names{k}, main.b(k), main.se(k), pfmt(main.p(k))); %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
fid = fopen(fullfile(out_dir, 'table4_gse5479.tex'), 'w', 'n', 'UTF-8');
fprintf(fid, '%s\n', L{:});
fclose(fid);

% sensitivity analyses, each on the candidate set and on the wider kappa set
an = {'main'; 'deaths dated at death'; 'age only unpenalized'; 'random block order'};
rs = {main; sa; sb; sc};
S = cell(2 * numel(rs), 8);
for k = 1:numel(rs)
    for w = 1:2
        if w == 1, r = rs{k}; ks = 'candidate set'; else, r = rs{k}.wide; ks = 'wider'; end
        q = numel(r.b) - numel(r.sel);
        est = arrayfun(@(j) sprintf('%s %.3f (%.3f)', probe{r.sel(j)}, r.b(q + j), r.se(q + j)), ...
                       1:numel(r.sel), 'UniformOutput', false);
        S(2 * k - 2 + w, :) = {an{k}, ks, r.gamma, r.kappa, r.ic, numel(r.sel), ...
                               joinc(probe(r.sel), '; '), joinc(est, '; ')};
    end
end
TS = cell2table(S, 'VariableNames', {'analysis', 'kappa_set', 'gamma', 'kappa', 'ebic_half', ...
                                     'n_selected', 'probes', 'estimate_se'});
disp(TS);
writetable(TS, fullfile(out_dir, 'table4_sensitivity.csv'));

% kappa path of the main analysis
P = main.path;
TP = table([P.kappa]', [P.ic]', arrayfun(@(x) numel(x.sel), P), ...
           arrayfun(@(x) joinc(probe(x.sel), '; '), P, 'UniformOutput', false), ...
           arrayfun(@(x) joinc(arrayfun(@(v) sprintf('%.3g', v), x.b(:)', 'UniformOutput', false), '; '), ...
                    P, 'UniformOutput', false), ...
           'VariableNames', {'kappa', 'ebic_half', 'n_probes', 'probes', 'coefficients'});
disp(TP);
writetable(TP, fullfile(out_dir, 'table4_kappa_path.csv'));
fprintf('written %s (table4_gse5479.tex/.csv, table4_sensitivity.csv, table4_kappa_path.csv)\n', out_dir);
res = struct('table', T, 'sensitivity', TS, 'kappa_path', TP, 'main', main, 'probe', {probe}, ...
             'n', height(D));
end


function s = pfmt(p)
if p < 1e-3, s = '$<10^{-3}$'; else, s = sprintf('%.3f', p); end
end


function s = joinc(c, d)
% STRJOIN, also for an empty selection
if isempty(c), s = ''; else, s = strjoin(c, d); end
end
