function A = metabric_design(D, an, nmax)
%METABRIC_DESIGN  Discovery and validation data of one METABRIC analysis.
%
%   A = METABRIC_DESIGN(D, an)
%   A = METABRIC_DESIGN(D, an, nmax)    at most nmax genes
if nargin < 3, nmax = []; end
n = numel(D.id);
use = true(n, 1);
if strcmp(an.subset, 'erpos'), use = (D.er == 1); end
disc = D.discovery & use;
val = ~D.discovery & use;
time = min(D.time, an.horizon);
status = D.status;
status(D.time > an.horizon) = 0;

age10 = (D.age - mean(D.age(disc))) / 10;
clin = double([age10, log(D.size), D.grade == 2, D.grade == 3, log1p(D.nodes), D.er, D.her2, ...
               D.chemo, D.hormone, D.radio, D.cohort == 2, D.cohort == 3, D.cohort == 4, D.cohort == 5]);
names = {'Age (per 10 years)', 'log tumour size (mm)', 'Grade 2 (vs 1)', 'Grade 3 (vs 1)', ...
         'log(1 + positive nodes)', 'ER positive (IHC)', 'HER2 positive', 'Chemotherapy', ...
         'Hormone therapy', 'Radiotherapy', 'Cohort 2', 'Cohort 3', 'Cohort 4', 'Cohort 5'};
if strcmp(an.subset, 'erpos')
    clin(:, 6) = [];
    names(6) = [];
end

v = var(D.expr(disc, :), 0, 1);
ng = min(an.ngenes, numel(v));
if ~isempty(nmax), ng = min(ng, nmax); end
[~, ord] = sort(v, 'descend');
keep = sort(ord(1:ng));
mu = mean(D.expr(disc, keep), 1);
sd = std(D.expr(disc, keep), 0, 1);
sd(sd == 0) = Inf;
if an.strata, s = D.cohort; else, s = []; end
half = @(w) struct('clin', clin(w, :), 'G', (D.expr(w, keep) - mu) ./ sd, 'time', time(w), ...
                   'status', status(w), 'strata', pick(s, w), 'id', {D.id(w)}, ...
                   'time_full', D.time(w), 'status_full', D.status(w));
A = struct('d', half(disc), 'v', half(val), 'clin_names', {names}, 'gene', {D.gene(keep)}, ...
           'gene_mu', mu, 'gene_sd', sd, 'analysis', an);
end

function y = pick(s, w)
if isempty(s), y = []; else, y = s(w); end
end
