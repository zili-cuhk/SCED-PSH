function T = table4_bootstrap(data, out_dir, B)
%TABLE4_BOOTSTRAP  Stability of the SCED selection for the GSE5479 data (Section 4).
%
%   T = TABLE4_BOOTSTRAP(data, out_dir, B)
%   data : as in TABLE4_GSE5479;  out_dir : default ./output;  B : resamples (default 200)
%
%   B bootstrap resamples of the patients (with replacement; stream mrg32k3a, seed 5479).  In
%   each, the probes are standardized and SCED is applied as in the main analysis of
%   TABLE4_GSE5479 (GSE5479_FIT: clinical covariates unpenalized, EBIC with xi = 1, cyclic
%   block-coordinate update), with (gamma, kappa) chosen on the candidate set and on the wider
%   kappa set of TABLE4_GSE5479.  Writes table4_bootstrap.csv (the proportion of resamples in
%   which each probe is selected, frequency for the candidate set and frequency_wider for the
%   wider set, for the probes selected at least once, in decreasing order) and
%   table4_bootstrap_sets.csv (selected sets and (gamma, kappa) of every resample).
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'output'); end
if nargin < 3 || isempty(B), B = 200; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
kappa_wide = [0.10 0.15 0.20];                   % as in TABLE4_GSE5479
D = gse5479_load(data);
vn = D.Properties.VariableNames;
probe = vn(startsWith(vn, 'SEQ'));
G0 = D{:, probe};
age10 = (D.age - mean(D.age)) / 10;
clin = [age10, D.male, D.stage_T1, D.grade_high, D.bcg_mmc];
n = height(D);
s = RandStream('mrg32k3a', 'Seed', 5479);
cnt = zeros(1, numel(probe));  cntw = cnt;
sets = cell(B, 1);  gam = nan(B, 1);  kap = nan(B, 1);  nsel = zeros(B, 1);
setsw = sets;  gamw = gam;  kapw = kap;  nselw = nsel;
t = tic;
for b = 1:B
    idx = randi(s, n, n, 1);
    G = G0(idx, :);
    sd = std(G, 0, 1);
    G = (G - mean(G, 1)) ./ sd;
    G(:, sd == 0) = 0;                          % (a probe constant in a resample cannot enter)
    r = gse5479_fit(clin(idx, :), G, D.time(idx), D.status(idx), struct('kappa_wide', kappa_wide));
    cnt(r.sel) = cnt(r.sel) + 1;
    sets{b} = joinc(probe(r.sel));
    gam(b) = r.gamma;  kap(b) = r.kappa;  nsel(b) = numel(r.sel);
    cntw(r.wide.sel) = cntw(r.wide.sel) + 1;
    setsw{b} = joinc(probe(r.wide.sel));
    gamw(b) = r.wide.gamma;  kapw(b) = r.wide.kappa;  nselw(b) = numel(r.wide.sel);
    if mod(b, 10) == 0 || b == B
        fprintf('resample %d / %d (%.0f s so far)\n', b, B, toc(t));
    end
end
[~, o] = sortrows([cnt(:), cntw(:)], [-1, -2]);
o = o(:);
o = o(cnt(o(:)') + cntw(o(:)') > 0);
pr = probe(o);  f1 = cnt(o) / B;  f2 = cntw(o) / B;
T = table(pr(:), f1(:), f2(:), 'VariableNames', {'probe', 'frequency', 'frequency_wider'});
writetable(T, fullfile(out_dir, 'table4_bootstrap.csv'));
TS = table((1:B)', gam, kap, nsel, sets, gamw, kapw, nselw, setsw, 'VariableNames', ...
           {'resample', 'gamma', 'kappa', 'n_selected', 'probes', 'gamma_wider', 'kappa_wider', ...
            'n_selected_wider', 'probes_wider'});
writetable(TS, fullfile(out_dir, 'table4_bootstrap_sets.csv'));
fprintf('selected probes per resample: candidate set median %g (range %d-%d), wider set median %g (range %d-%d)\n', ...
        median(nsel), min(nsel), max(nsel), median(nselw), min(nselw), max(nselw));
disp(T(1:min(20, height(T)), :));
fprintf('written %s (table4_bootstrap.csv, table4_bootstrap_sets.csv)\n', out_dir);
end


function s = joinc(c)
if isempty(c), s = ''; else, s = strjoin(c, '; '); end
end
