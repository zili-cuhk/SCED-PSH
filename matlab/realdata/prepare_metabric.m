function D = prepare_metabric(data_dir)
%PREPARE_METABRIC  Analysis data of the METABRIC analyses from the public cBioPortal files
%   (README.md).
%
%   D = PREPARE_METABRIC(data_dir)
S = metabric_settings();
dd = fullfile(data_dir, 'brca_metabric');
need = {'data_clinical_patient.txt', 'data_clinical_sample.txt', 'data_mrna_illumina_microarray.txt'};
for k = 1:numel(need)
    if exist(fullfile(dd, need{k}), 'file') ~= 2
        error('metabric:nodata', ['The METABRIC files are not in %s: the cBioPortal study brca_metabric, ' ...
              'https://datahub.assets.cbioportal.org/brca_metabric.tar.gz, extracted there (README.md).'], dd);
    end
end
P = read_cbio(fullfile(dd, 'data_clinical_patient.txt'));
C = read_cbio(fullfile(dd, 'data_clinical_sample.txt'));
[sample, sym, E] = read_expr(fullfile(dd, 'data_mrna_illumina_microarray.txt'));

[ok, ip] = ismember(sample, P.PATIENT_ID);
[ok2, ic] = ismember(sample, C.SAMPLE_ID);
if ~all(ok) || ~all(ok2) || ~isequal(C.PATIENT_ID(ic), sample)
    error('prepare_metabric: expression profiles without clinical records.');
end
vital = P.VITAL_STATUS(ip);
time = str2double(P.OS_MONTHS(ip));
age = str2double(P.AGE_AT_DIAGNOSIS(ip));
nodes = str2double(P.LYMPH_NODES_EXAMINED_POSITIVE(ip));
grade = str2double(C.GRADE(ic));
tsize = str2double(C.TUMOR_SIZE(ic));
er_ihc = P.ER_IHC(ip);
her2 = C.HER2_STATUS(ic);
chemo = yesno(P.CHEMOTHERAPY(ip));
hormone = yesno(P.HORMONE_THERAPY(ip));
radio = yesno(P.RADIO_THERAPY(ip));
cohort = str2double(P.COHORT(ip));

status = nan(numel(sample), 1);
status(strcmp(vital, 'Living')) = 0;
status(strcmp(vital, 'Died of Disease')) = 1;
status(strcmp(vital, 'Died of Other Causes')) = 2;
er = nan(numel(sample), 1);
er(ismember(er_ihc, {'Positve', 'Positive'})) = 1;
er(strcmp(er_ihc, 'Negative')) = 0;
h2 = nan(numel(sample), 1);
h2(strcmp(her2, 'Positive')) = 1;
h2(strcmp(her2, 'Negative')) = 0;
keep = ~isnan(status) & isfinite(time) & time > 0 & ~isnan(nodes) & ismember(grade, 1:3) & tsize > 0 & ...
       ~isnan(er) & ~isnan(h2) & ~isnan(age) & ~isnan(chemo) & ~isnan(hormone) & ~isnan(radio) & ...
       ismember(cohort, 1:5);
counts = struct('profiles', numel(sample), 'status_missing', sum(isnan(status)), ...
                'nodes_missing', sum(isnan(nodes)), 'grade_missing', sum(~ismember(grade, 1:3)), ...
                'size_missing', sum(~(tsize > 0)), 'er_ihc_missing', sum(isnan(er)), 'analysis', sum(keep));

bad = any(isnan(E), 2);
E = E(~bad, :);
sym = sym(~bad);
[gene, ~, gi] = unique(sym);
A = sparse(gi, (1:numel(gi))', 1, numel(gene), numel(gi));
E = (A * E) ./ full(sum(A, 2));
counts.rows = numel(bad);
counts.rows_missing = sum(bad);
counts.genes = numel(gene);

id = sample(keep);
D = struct('id', {id}, 'time', time(keep), 'status', status(keep), 'age', age(keep), ...
           'nodes', nodes(keep), 'grade', grade(keep), 'size', tsize(keep), 'er', er(keep), ...
           'her2', h2(keep), 'chemo', chemo(keep), 'hormone', hormone(keep), 'radio', radio(keep), ...
           'cohort', cohort(keep), 'discovery', [], 'expr', E(:, keep)', 'gene', {gene}, ...
           'counts', counts);
D.discovery = split_halves(D, S);
fprintf(['METABRIC: %d of %d patients with an expression profile (status unknown %d, nodes %d, grade %d, ' ...
         'size %d, ER_IHC %d missing); %d deaths from breast cancer, %d from other causes, %d alive; ' ...
         '%d genes (%d of %d rows with missing values removed); discovery %d, validation %d\n'], ...
        numel(id), numel(sample), counts.status_missing, counts.nodes_missing, counts.grade_missing, ...
        counts.size_missing, counts.er_ihc_missing, sum(D.status == 1), sum(D.status == 2), ...
        sum(D.status == 0), numel(gene), counts.rows_missing, counts.rows, sum(D.discovery), sum(~D.discovery));
end

function disc = split_halves(D, S)
% random split stratified by cohort and status at the main horizon (see PREPARE_METABRIC)
n = numel(D.id);
st = D.status;
st(D.time > S.horizon) = 0;
[~, ord] = sort(D.id);
s = RandStream('mrg32k3a', 'Seed', S.split_seed);
disc = false(n, 1);
extra = true;
for c = 1:5
    for k = 0:2
        grp = ord(D.cohort(ord) == c & st(ord) == k);
        m = numel(grp);
        if m == 0, continue; end
        [~, pp] = sort(rand(s, m, 1));
        grp = grp(pp);
        h = floor(m / 2);
        if mod(m, 2) == 1
            h = h + extra;
            extra = ~extra;
        end
        disc(grp(1:h)) = true;
    end
end
end

function x = yesno(v)
% 1 for 'YES', 0 for 'NO', NaN otherwise
x = nan(numel(v), 1);
x(strcmp(v, 'YES')) = 1;
x(strcmp(v, 'NO')) = 0;
end

function T = read_cbio(file)
% columns of a cBioPortal clinical file, as a struct of cell arrays of text
L = regexp(fileread(file), '\r?\n', 'split');
L = L(~cellfun(@isempty, L) & ~startsWith(L, '#'));
R = cellfun(@(l) strsplit(l, sprintf('\t'), 'CollapseDelimiters', false), L, 'UniformOutput', false);
h = R{1};
nc = numel(h);
if any(cellfun(@numel, R) ~= nc)
    error('prepare_metabric: rows of %s with a wrong number of fields.', file);
end
R = vertcat(R{2:end});
T = struct();
for j = 1:nc
    T.(h{j}) = strtrim(R(:, j));
end
end

function [sample, sym, E] = read_expr(file)
% genes x profiles matrix of log2 intensities ('NA' = missing), gene symbols, profile names
fid = fopen(file, 'r');
if fid < 0, error('prepare_metabric: cannot open %s', file); end
cleaner = onCleanup(@() fclose(fid));
h = strsplit(fgetl(fid), sprintf('\t'), 'CollapseDelimiters', false);
if ~isequal(h(1:2), {'Hugo_Symbol', 'Entrez_Gene_Id'})
    error('prepare_metabric: unexpected header of %s', file);
end
sample = strtrim(h(3:end))';
ns = numel(sample);
cap = 21000;
sym = cell(cap, 1);
E = zeros(cap, ns);
k = 0;
while true
    l = fgetl(fid);
    if ~ischar(l), break; end
    if isempty(l), continue; end
    t = find(l == 9, 2);
    v = sscanf(strrep(l(t(2) + 1:end), 'NA', 'NaN'), '%f');
    if numel(v) ~= ns
        error('prepare_metabric: row %d of %s has %d values, not %d.', k + 1, file, numel(v), ns);
    end
    k = k + 1;
    if k > cap
        cap = 2 * cap;
        sym{cap} = '';
        E(cap, :) = 0;
    end
    sym{k} = strtrim(l(1:t(1) - 1));
    E(k, :) = v';
end
sym = sym(1:k);
E = E(1:k, :);
end
