function TableS10(mode)
%TABLES10  Supplementary Table S10: bootstrap selection frequencies for the GSE5479 data
%   (Section 4).  200 bootstrap resamples of the 300 patients (with replacement; stream
%   mrg32k3a, seed 5479); in each, the probes are standardized again and the main analysis of
%   Table 4 is repeated, with (gamma, kappa) chosen on the candidate set and on the wider kappa
%   set of Table S8.  The table lists the probes selected in at least 10% of the resamples with
%   the candidate set; gene symbols from GSE5479_GENES.
%
%   TableS10            writes output/tableS10_gse5479_bootstrap.tex, tableS10_gse5479_bootstrap.csv
%                       (every probe selected at least once) and
%                       tableS10_gse5479_bootstrap_resamples.csv (selected probes of every resample)
%   TableS10('check')   the same code on 2 resamples and the first 200 probes (results/check)
%
%   Computation: GSE5479_UNIT, units 'boot' of 10 resamples each; about an hour from scratch on
%   one MATLAB process (run_all.sh computes the units in parallel).
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
S = gse5479_settings();
nu = ceil(o.B / S.chunk);
run_units(o, 'boot', 1:nu);
R = [];
for id = 1:nu
    f = unit_files(o, 'boot', id);
    s = load(f{1});
    R = [R, s.R]; %#ok<AGROW>
    probe = s.probe;
end
B = numel(R);
cnt = zeros(1, numel(probe));
cntw = cnt;
for b = 1:B
    cnt(R(b).sel) = cnt(R(b).sel) + 1;
    cntw(R(b).sel_wider) = cntw(R(b).sel_wider) + 1;
end
[~, ord] = sortrows([cnt(:), cntw(:)], [-1, -2]);
ord = ord(:);
ord = ord(cnt(ord) + cntw(ord) > 0);
pr = probe(ord);
fr = cnt(ord) / B;
frw = cntw(ord) / B;
gene = gse5479_genes(pr);
T = table(pr(:), gene(:), fr(:), frw(:), 'VariableNames', {'probe', 'gene', 'frequency', 'frequency_wider'});
base = fullfile(o.out, 'tableS10_gse5479_bootstrap');
writetable(T, [base '.csv']);

nsel = arrayfun(@(x) numel(x.sel), R(:));
nselw = arrayfun(@(x) numel(x.sel_wider), R(:));
TS = table([R.resample]', [R.gamma]', [R.kappa]', nsel, ...
           arrayfun(@(x) joinc(probe(x.sel), '; '), R(:), 'UniformOutput', false), ...
           [R.gamma_wider]', [R.kappa_wider]', nselw, ...
           arrayfun(@(x) joinc(probe(x.sel_wider), '; '), R(:), 'UniformOutput', false), ...
           'VariableNames', {'resample', 'gamma', 'kappa', 'n_selected', 'probes', 'gamma_wider', ...
                             'kappa_wider', 'n_selected_wider', 'probes_wider'});
writetable(TS, [base '_resamples.csv']);

nobs = height_of(o);
L = {sprintf(['%% Table S10. Bootstrap selection frequencies (%%) for the GSE5479 data, %d resamples of n = %d ' ...
              'drawn with replacement (seed %d);'], B, nobs, S.seed), ...
     '% probes selected in at least 10% of the resamples with the candidate set of kappa values.', ...
     sprintf(['%% Selected probes per resample: median %g (range %d-%d) with the candidate set, median %g ' ...
              '(range %d-%d) with the wider set; %d resamples with no probe with the wider set.'], ...
             median(nsel), min(nsel), max(nsel), median(nselw), min(nselw), max(nselw), sum(nselw == 0)), ...
     sprintf('%% Probes selected at least once: %d with the candidate set, %d with either set.', ...
             nnz(cnt), numel(ord)), ...
     '\begin{tabular}{llrr}', '\toprule', 'Probe & Gene & Candidate set & Wider set \\', '\midrule'};
for k = 1:numel(ord)
    if fr(k) < 0.10 - 1e-12, continue; end
    g = gene{k};
    if isempty(g), g = '--'; end
    L{end + 1} = sprintf('%s & %s & %.1f & %.1f \\\\', pr{k}, g, 100 * fr(k), 100 * frw(k)); %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines([base '.tex'], L);
fprintf('%d resamples; selected probes per resample: median %g (range %d-%d), wider set median %g (range %d-%d)\n', ...
        B, median(nsel), min(nsel), max(nsel), median(nselw), min(nselw), max(nselw));
disp(T(1:min(20, height(T)), :));
fprintf('written %s.tex, .csv and %s_resamples.csv\n', base, base);
end


function n = height_of(o)
% number of patients of the analysis data
[D, ~] = gse5479_data(o);
n = height(D);
end


function s = joinc(c, d)
% STRJOIN, also for an empty list
if isempty(c), s = ''; else, s = strjoin(c, d); end
end
