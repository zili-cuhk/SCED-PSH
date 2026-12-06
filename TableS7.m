function TableS7(mode)
%TABLES7  Supplementary Table S7: selection by GSELO with different zero thresholds and by SCED
%   (no threshold), on the data sets of Tables 1-2 (cells 13-44 of PAPER_CELLS, 200 replications).
%
%   GSELO sets coefficients with |b| < t to zero (t = 1e-4 in Tables 1-2, 2e-4 in the authors'
%   code); its theta path does not depend on t, and theta is chosen for each t by the same
%   criterion (RUN_THRESHOLD_CELL, CMP_GSELO).  SCED's zeros come from the KKT screening of
%   Algorithm 1, with no threshold; its results are those of Tables 1-2 (RUN_SCED_CELL).  When
%   the GSELO results of Tables 1-2 are in results/, the column t = 1e-4 is checked against them
%   (the same data, initial value and path, so the same selected sets).
%
%   TableS7            writes to output/
%                        tableS7_gselo_threshold.tex   selected thresholds
%                        tableS7_gselo_threshold.csv   every threshold: Pcorr (%) averaged over all
%                                                      settings, Case A, Case B and the hardest
%                                                      settings (Case A, n = 300, 45% censoring);
%                                                      FP, FN and MSE averaged over all settings
%                        tableS7_gselo_threshold_cells.csv   every setting and threshold
%   TableS7('check')   the same code on 2 replications of a few settings (results/check); an
%                      error if the column t = 1e-4 differs from GSELO of Tables 1-2
%
%   Computation: GSELO refitted with 19 thresholds (RUN_THRESHOLD_CELL) and SCED (RUN_SCED_CELL)
%   in the 32 settings of Tables 1-2; about 20 minutes from scratch on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main');
run_units(o, 'sced', ids);
run_units(o, 'thr', ids);
res_dir = o.res;
out_dir = o.out;
check = o.check;
C = load_cells(res_dir);
tdir = fullfile(res_dir, 'threshold');
G = {};  ks = [];
for k = 1:numel(C)
    f = fullfile(tdir, ['GSELO_THR_' C(k).tag '_arrays.mat']);
    if exist(f, 'file')
        G{end + 1} = load(f); %#ok<AGROW>
        ks(end + 1) = k; %#ok<AGROW>
    end
end
if isempty(ks)
    error('tableS7:noFiles', 'no GSELO threshold results (GSELO_THR_*_arrays.mat) in %s', tdir);
end
[~, ord] = sort([C(ks).cell]);
ks = ks(ord);  G = G(ord);
tl = G{1}.thr_list(:)';
K = numel(tl);
nc = numel(ks);
q4 = find(abs(tl - 1e-4) < 1e-12, 1);

% per setting: columns 1..K GSELO with threshold tl(q), column K + 1 SCED
PC = nan(nc, K + 1);  FP = PC;  FN = PC;  MSE = PC;  SZ = PC;
isA = false(nc, 1);  hard = false(nc, 1);
nchk = 0;  nsame = 0;  dmax = 0;  dcr = 0;
for i = 1:nc
    k = ks(i);  g = G{i};  a = C(k).a;
    if ~isequal(g.thr_list(:)', tl)
        error('tableS7:thr', 'cell %d: threshold list differs from that of cell %d', g.cell, G{1}.cell);
    end
    m = min(size(g.beta_thr, 2), size(a.beta_hat, 2));        % replications in both
    dcr = max(dcr, max(abs(reshape(g.censoring_rate(1:m), [], 1) - ...
                           reshape(a.censoring_rate(1:m), [], 1))));
    for q = 1:K
        s = sel_metrics(g.beta_thr(:, 1:m, q), a.truth, a.act, a.rho);
        PC(i, q) = s.Pcorr;  FP(i, q) = s.FP;  FN(i, q) = s.FN;  MSE(i, q) = s.MSE;  SZ(i, q) = s.Size;
    end
    s = sel_metrics(a.beta_hat(:, 1:m), a.truth, a.act, a.rho);
    PC(i, K + 1) = s.Pcorr;  FP(i, K + 1) = s.FP;  FN(i, K + 1) = s.FN;
    MSE(i, K + 1) = s.MSE;  SZ(i, K + 1) = s.Size;
    isA(i) = C(k).case_ == 'A';
    hard(i) = isA(i) && C(k).n == 300 && abs(C(k).cr - 0.45) < 1e-9;
    fm = fullfile(res_dir, ['GSELO_' C(k).tag '_arrays.mat']);
    if ~isempty(q4) && exist(fm, 'file')
        sm = load(fm, 'beta_hat');
        mm = min(size(g.beta_thr, 2), size(sm.beta_hat, 2));
        B1 = g.beta_thr(:, 1:mm, q4);  B0 = sm.beta_hat(:, 1:mm);
        nchk = nchk + 1;
        nsame = nsame + isequal(B1 ~= 0, B0 ~= 0);
        dmax = max(dmax, max(abs(B1(:) - B0(:))));
    end
end
fprintf('settings: %d (Case A %d, Case B %d, hardest %d)\n', nc, sum(isA), sum(~isA), sum(hard));
fprintf('data check: largest difference of the censoring rates from the SCED run %.3g\n', dcr);
if nchk > 0
    fprintf(['GSELO with threshold 1e-4 vs GSELO of Tables 1-2: the same selected sets in every ' ...
             'replication in %d of %d settings; largest difference of the estimates %.3g\n'], ...
            nsame, nchk, dmax);
end
if check && (dcr > 0 || (nchk > 0 && (nsame < nchk || dmax > 1e-6)))
    error('TableS7:check', ['GSELO with the threshold 1e-4 differs from GSELO of Tables 1-2, or ' ...
          'the data differ from those of the SCED run']);
end

% summary over the settings
grp = @(X, r) [mean(X(:, r)), mean(X(isA, r)), mean(X(~isA, r)), mean(X(hard, r))];
meth = [repmat({'GSELO'}, 1, K), {'SCED'}];
thr = [tl, NaN];
S = cell(K + 1, 10);
for r = [K + 1, 1:K]
    S(r, :) = [meth(r), {thr(r)}, num2cell(grp(PC, r)), {mean(FP(:, r)), mean(FN(:, r)), ...
               mean(MSE(:, r)), nc}];
end
S = S([K + 1, 1:K], :);
hdr = {'method', 'threshold', 'Pcorr_all', 'Pcorr_caseA', 'Pcorr_caseB', 'Pcorr_hardest', ...
       'FP', 'FN', 'MSE', 'settings'};
T = cell2table(S, 'VariableNames', hdr);
disp(T);
base = fullfile(out_dir, 'tableS7_gselo_threshold');
write_csv([base '.csv'], hdr, S);

% every setting
R = cell(0, 12);
for i = 1:nc
    c = C(ks(i));
    for r = [K + 1, 1:K]
        R(end + 1, :) = {c.case_, c.n, c.rho, c.p, c.cr, meth{r}, thr(r), PC(i, r), MSE(i, r), ...
                         FP(i, r), FN(i, r), SZ(i, r)}; %#ok<AGROW>
    end
end
write_csv([base '_cells.csv'], {'Case', 'n', 'rho', 'p', 'censoring', 'method', 'threshold', ...
                                'Pcorr', 'MSE', 'FP', 'FN', 'Size'}, R);

% TeX: SCED and selected thresholds
show = [1e-5 2e-5 3e-5 5e-5 7e-5 1e-4 2e-4 5e-4 1e-3];
L = {'% Table S7. Selection by GSELO with different zero thresholds and by SCED (no threshold), on', ...
     '% the data sets of Tables 1-2.', ...
     sprintf(['%% All: the %d settings of Tables 1-2; Hardest: Case A, n = 300, 45%% censoring ' ...
              '(%d settings); FP, FN, MSE: averages over all settings.'], nc, sum(hard)), ...
     '% *: threshold of Tables 1-2; \dag: threshold of the authors'' code.', ...
     '\begin{tabular}{llrrrrrrr}', '\toprule', ...
     ' & & \multicolumn{4}{c}{Pcorr (\%)} & & & \\', '\cmidrule(lr){3-6}', ...
     'Method & Threshold & All & Case A & Case B & Hardest & FP & FN & MSE \\', '\midrule'};
L{end + 1} = sprintf('SCED & none & %s \\\\', strjoin(fmt_row([grp(PC, K + 1), mean(FP(:, K + 1)), ...
    mean(FN(:, K + 1)), mean(MSE(:, K + 1))], [1 1 1 1 3 3 4]), ' & '));
L{end + 1} = '\addlinespace';
for t = show
    q = find(abs(tl - t) < 1e-12 * t, 1);
    if isempty(q), continue; end
    L{end + 1} = sprintf('GSELO & %s & %s \\\\', thr_tex(t), strjoin(fmt_row([grp(PC, q), ...
        mean(FP(:, q)), mean(FN(:, q)), mean(MSE(:, q))], [1 1 1 1 3 3 4]), ' & ')); %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}'}];
write_lines([base '.tex'], L);
fprintf('written %s.tex, .csv and %s_cells.csv\n', base, base);
end


function s = thr_tex(t)
% threshold for the table: 10^{-5}, 2 \times 10^{-5}, ...; marks for Tables 1-2 and the authors' code
e = floor(log10(t) + 1e-9);
c = t / 10 ^ e;
if abs(c - 1) < 1e-9
    s = sprintf('$10^{%d}$', e);
else
    s = sprintf('$%g \\times 10^{%d}$', round(c, 6), e);
end
if abs(t - 1e-4) < 1e-12, s = [s '\textsuperscript{*}']; end
if abs(t - 2e-4) < 1e-12, s = [s '\textsuperscript{\dag}']; end
end
