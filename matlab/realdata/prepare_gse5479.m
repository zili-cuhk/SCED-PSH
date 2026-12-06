function D = prepare_gse5479(data_dir, out_file)
%PREPARE_GSE5479  Analysis data of Section 4 (GSE5479 bladder cancer data) from the public files.
%
%   D = PREPARE_GSE5479(data_dir)            table with one row per patient
%   D = PREPARE_GSE5479(data_dir, out_file)  also written as .csv
%
%   data_dir must contain
%     GSE5479_Final_processed_data_1.txt and GSE5479_Final_processed_data_2.txt
%         processed expression data of GEO series GSE5479 (1381 probes x 404 tumors), supplementary
%         files of the series: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE5nnn/GSE5479/suppl/
%     Supplemental_file_1.xls
%         clinical data with follow-up, supplementary file 1 of Dyrskjot et al. (2007), Clinical
%         Cancer Research 13: 3545-3551 (the GEO series has no follow-up information); or its
%         only sheet saved as tab-delimited text, Supplemental_file_1.txt, which is used when
%         present (some MATLAB installations cannot read .xls files)
%
%   Analysis set, as in Dyrskjot et al. (2007) and the later analyses of these data: tumors used
%   for training or validating the progression classifier, with known age.  Expression profiles
%   are matched to the clinical records by sample name (tumor 1082-1 is named 1082-1_DK in GEO);
%   a record whose name matches more than one expression profile is excluded (692-1: two
%   different tumors carry this name in GEO).
%   Event of interest (status 1): progression (to T1 or to T2+) or death from bladder cancer;
%   competing event (status 2): death from another specific or an unknown cause without
%   progression; censored (status 0) otherwise.
%   time: progression-free survival time of Dyrskjot et al. (months); deaths without progression
%   are dated there at the last clinic visit.  time_death: the same, with deaths without
%   progression dated at the death (total follow-up), for the sensitivity analysis.
%   Probes: the 1381 rows of the processed data without the features of platform GPL4060 that are
%   not transcript probes, i.e. the blank spots SEQ1379-SEQ1390 (two rows each) and the LNA control
%   probes SEQ1046-SEQ1061: 1341 probes.
%   Columns: id, time, time_death, status, age, male, stage_T1 (reevaluated stage T1 vs Ta/Tis),
%   grade_high (reevaluated WHO grade high vs low/PUNLMP), bcg_mmc (BCG and/or MMC instillation),
%   country, and the 1341 probes (SEQ...).
if nargin < 2, out_file = ''; end
[probe, X1, s1] = read_expr(fullfile(data_dir, 'GSE5479_Final_processed_data_1.txt'));
[probe2, X2, s2] = read_expr(fullfile(data_dir, 'GSE5479_Final_processed_data_2.txt'));
if ~isequal(probe, probe2)
    error('prepare_gse5479: the two expression files have different probes.');
end
X = [X1, X2];                                   % probes x tumors
sname = [s1, s2];
if any(isnan(X(:))), error('prepare_gse5479: missing expression values.'); end
nonbio = [arrayfun(@(k) sprintf('SEQ%d', k), 1046:1061, 'UniformOutput', false), ...   % LNA controls
          arrayfun(@(k) sprintf('SEQ%d', k), 1379:1390, 'UniformOutput', false)];     % blank spots
drop = ismember(probe, nonbio);
X = X(~drop, :);
probe = probe(~drop);
if numel(unique(probe)) ~= numel(probe), error('prepare_gse5479: duplicated probe names.'); end

ftxt = fullfile(data_dir, 'Supplemental_file_1.txt');
if exist(ftxt, 'file')
    C = read_tab(ftxt);
else
    try
        C = readcell(fullfile(data_dir, 'Supplemental_file_1.xls'));
    catch err
        error(['prepare_gse5479: Supplemental_file_1.xls could not be read (%s). Save its sheet ' ...
               'as tab-delimited text, Supplemental_file_1.txt, in the same folder.'], err.message);
    end
end
H = cellfun(@txt, C(1, :), 'UniformOutput', false);
want = {'id', 'Sample ID'; 'country', 'Country'; 'stage', 'Reevaluated pathological disease stage';
        'grade', 'Reevaluated WHO grade'; 'prog', 'Progression (0'; 'pfs', 'Progression free survival';
        'futot', 'Follow-up (total)'; 'death', 'Death cause'; 'bcg', 'BCG/MMC'; 'sex', 'SEX';
        'age', 'AGE'; 'train', 'Samples used for training progression';
        'valid', 'Samples used for validating progression'};
ci = struct();
for k = 1:size(want, 1)
    j = find(startsWith(H, want{k, 2}), 1);
    if isempty(j), error('prepare_gse5479: column "%s..." not found in Supplemental_file_1.xls', want{k, 2}); end
    ci.(want{k, 1}) = j;
end
R = C(2:end, :);
R = R(~cellfun(@(c) isempty(txt(c)), R(:, ci.id)), :);      % drop empty rows
id = cellfun(@txt, R(:, ci.id), 'UniformOutput', false);
age = cellfun(@num, R(:, ci.age));
prog = cellfun(@num, R(:, ci.prog));
death = cellfun(@num, R(:, ci.death));
pfs = cellfun(@num, R(:, ci.pfs));
futot = cellfun(@num, R(:, ci.futot));
use = (cellfun(@num, R(:, ci.train)) == 1 | cellfun(@num, R(:, ci.valid)) == 1) & ~isnan(age);

alias = {'1082-1', '1082-1_DK'};
rows = find(use);
col = zeros(numel(rows), 1);
keep = true(numel(rows), 1);
for r = 1:numel(rows)
    nm = id{rows(r)};
    k = find(strcmp(alias(:, 1), nm), 1);
    if ~isempty(k), nm = alias{k, 2}; end
    m = find(strcmp(sname, nm));
    if numel(m) == 1
        col(r) = m;
    else
        keep(r) = false;
        fprintf('excluded: %s (%d matching expression profiles)\n', id{rows(r)}, numel(m));
    end
end
rows = rows(keep);  col = col(keep);

status = zeros(numel(rows), 1);
ev1 = prog(rows) >= 1 | death(rows) == 1;
ev2 = prog(rows) == 0 & (death(rows) == 2 | death(rows) == 3);
status(ev1) = 1;  status(ev2) = 2;
time = pfs(rows);
time_death = time;
dd = prog(rows) == 0 & ismember(death(rows), [1 2 3]);
time_death(dd) = max(time(dd), futot(rows(dd)));
stg = cellfun(@(c) upper(strrep(txt(c), '*', '')), R(rows, ci.stage), 'UniformOutput', false);
stg = regexprep(stg, '^P', '');
stage_T1 = double(startsWith(stg, 'T1'));
grade_high = double(startsWith(cellfun(@(c) upper(txt(c)), R(rows, ci.grade), 'UniformOutput', false), 'HIGH'));
male = double(strcmpi(cellfun(@txt, R(rows, ci.sex), 'UniformOutput', false), 'M'));
bcg_mmc = double(~cellfun(@(c) isempty(txt(c)), R(rows, ci.bcg)));
country = cellfun(@txt, R(rows, ci.country), 'UniformOutput', false);
D = table(id(rows), time, time_death, status, age(rows), male, stage_T1, grade_high, bcg_mmc, country, ...
          'VariableNames', {'id', 'time', 'time_death', 'status', 'age', 'male', 'stage_T1', ...
                            'grade_high', 'bcg_mmc', 'country'});
D = [D, array2table(X(:, col)', 'VariableNames', probe(:)')];
fprintf(['GSE5479: %d patients, %d probes (%d blank or control features removed); %d events of ' ...
         'interest (progression or death from bladder cancer), %d competing events (death from other ' ...
         'or unknown causes), %d censored\n'], height(D), numel(probe), sum(drop), sum(status == 1), ...
        sum(status == 2), sum(status == 0));
if ~isempty(out_file)
    writetable(D, out_file);
    fprintf('written %s\n', out_file);
end
end


function [probe, X, names] = read_expr(file)
% probes x tumors matrix of a GSE5479 processed-data file, with probe and tumor names
fid = fopen(file, 'r');
if fid < 0, error('prepare_gse5479: cannot open %s', file); end
cleaner = onCleanup(@() fclose(fid));
h = strsplit(strtrim(fgetl(fid)), sprintf('\t'));
names = strtrim(h(2:end));
T = textscan(fid, ['%s', repmat('%f', 1, numel(names))], 'Delimiter', '\t', 'CollectOutput', true);
probe = strtrim(T{1});
X = T{2};
if size(X, 1) ~= numel(probe) || size(X, 2) ~= numel(names)
    error('prepare_gse5479: unexpected layout of %s', file);
end
end


function C = read_tab(file)
% cell array of the tab-delimited text file (one row per line, '' for empty fields)
L = regexp(fileread(file), '\r?\n', 'split');
L = L(~cellfun(@(l) isempty(strtrim(l)), L));
R = cellfun(@(l) strsplit(l, sprintf('\t'), 'CollapseDelimiters', false), L, 'UniformOutput', false);
nc = max(cellfun(@numel, R));
R = cellfun(@(r) [r, repmat({''}, 1, nc - numel(r))], R, 'UniformOutput', false);
C = vertcat(R{:});
end


function s = txt(c)
% cell content as trimmed text ('' for empty or missing; integers without decimals)
if isa(c, 'missing') || isempty(c)
    s = '';
elseif isnumeric(c) || islogical(c)
    if isnan(c), s = '';
    elseif c == round(c), s = sprintf('%d', c);
    else, s = sprintf('%.15g', c);
    end
else
    s = strtrim(char(string(c)));
end
end


function v = num(c)
% cell content as a number (NaN for text, empty or missing)
if isnumeric(c) || islogical(c)
    if isempty(c), v = NaN; else, v = double(c); end
elseif ischar(c) || isstring(c)
    v = str2double(c);
else
    v = NaN;
end
end
