function XiStudy(mode, ids, xis)
%XISTUDY  The xi of the EBIC in SCED's default rule.
%
%   XiStudy('pretest')    Pcorr, FP and FN for each xi on the pre-test data
%                         (results/xi_study/xi_pretest.csv)
%   XiStudy('run', ids)   RUN_XI_CELL on the data of the simulation study, cells ids
%   XiStudy('check')      cell 22, 5 data sets
%   XiStudy('csh', ids)   the same with data from cause-specific hazards
%   XiStudy('checkcsh')   cell 22 with data from cause-specific hazards, 5 data sets
%   XiStudy('summary')    results/xi_study/xi_reported.csv

if nargin < 1 || isempty(mode), mode = 'summary'; end
if nargin < 3 || isempty(xis)
    xis = unique(round([0.5:0.025:1, 0.74:0.0025:0.76] * 1e4) / 1e4);
end
root = fileparts(mfilename('fullpath'));
switch lower(mode)
    case 'pretest'
        pretest_curve(root, xis);
    case {'run', 'csh'}
        if strcmpi(mode, 'run')
            design = 'psh';
            if nargin < 2 || isempty(ids), ids = 13:44; end
        else
            design = 'csh';
            if nargin < 2 || isempty(ids), ids = paper_cell_ids('csh'); end
        end
        for id = ids(:)'
            t0 = tic;
            run_xi_cell(id, fullfile(root, 'results'), xis, 200, design);
            fprintf('cell %d done (%.0f s)\n', id, toc(t0));
        end
    case {'check', 'checkcsh'}
        if strcmpi(mode, 'check'), design = 'psh'; else, design = 'csh'; end
        a = run_xi_cell(22, fullfile(root, 'results'), xis, 5, design);
        if ~(a.check_support == 1)
            error('XiStudy:check', ['The default rule does not reproduce the selections of ' ...
                  'RUN_SCED_CELL (same set in %.0f%% of the data sets).'], 100 * a.check_support);
        end
        j = find(abs(a.xis - 0.75) < 1e-9) + 1;
        fprintf('default rule: Pcorr %.0f, FP %.2f, FN %.2f; xi = 0.75: Pcorr %.0f, FP %.2f, FN %.2f\n', ...
                a.Pcorr(1), a.FP(1), a.FN(1), a.Pcorr(j), a.FP(j), a.FN(j));
        fprintf('xi check passed (%s data)\n', upper(design));
    case 'summary'
        summarize(root);
    otherwise
        error('XiStudy:mode', ['mode must be ''pretest'', ''run'', ''check'', ''csh'', ' ...
              '''checkcsh'' or ''summary''.']);
end
end

function pretest_curve(root, xis)
def = sced_default_cfg();
pdir = fullfile(root, 'results', 'psh', 'pretest');
L = dir(fullfile(pdir, 'cell*_pretest.mat'));
nx = numel(xis);
rows = {};
worst = 0;
for i = 1:numel(L)
    a = load(fullfile(pdir, L(i).name));
    if a.cell < 13 || a.cell > 44, continue; end
    cand = ismembertol(a.path_kappa(:), def.kappa_grid(:), 1e-9) & ...
           ismembertol(a.path_gamma(:), def.gamma_grid(:), 1e-9);
    loss = a.path_loss(cand, :);  df = a.path_df(cand, :);  ok = isfinite(a.path_ic(cand, :));
    fp = a.path_fp(cand, :);  fn = a.path_fn(cand, :);
    N = size(loss, 2);
    pc = zeros(1, nx);  fpm = pc;  fnm = pc;
    for j = 1:nx
        e = sced_ebic(loss, df, a.n, a.p, xis(j));
        e(~ok) = Inf;
        k = first_min(e);
        none = ~any(ok, 1);
        idx = sub2ind(size(e), k, 1:N);
        fj = fp(idx);  nj = fn(idx);
        fj(none) = a.p - 3;  nj(none) = 0;
        pc(j) = 100 * mean(fj == 0 & nj == 0);
        fpm(j) = mean(fj);  fnm(j) = mean(nj);
    end
    tf = fullfile(root, 'results', 'psh', 'tuned', [a.tag '_tuned.mat']);
    if exist(tf, 'file')
        t = load(tf, 'pre_label', 'pre_Pcorr');
        for x = [0.5 0.75 1]
            r = find(strcmp(cellstr(t.pre_label), sprintf('kappa <= 0.07, EBIC xi = %g', x)), 1);
            j = find(abs(xis - x) < 1e-9, 1);
            if ~isempty(r) && ~isempty(j)
                worst = max(worst, abs(t.pre_Pcorr(r) - pc(j)));
            end
        end
    end
    rows(end + 1, :) = {a.cell, a.case_, a.n, a.p, a.rho, round(100 * a.target_cr), pc, fpm, fnm};  %#ok<AGROW>
end
if isempty(rows)
    error('XiStudy:none', 'No pre-test results for cells 13-44 in %s.', pdir);
end
[~, o] = sort(cell2mat(rows(:, 1)));
rows = rows(o, :);
isA = strcmp(rows(:, 2), 'A');
P = cell2mat(rows(:, 7));  FPm = cell2mat(rows(:, 8));  FNm = cell2mat(rows(:, 9));
fprintf(['\nSCED''s default candidate set (unpenalized initial value) with the EBIC for each xi, on\n' ...
         'the pre-test data sets of cells 13-44 (%d settings, %d data sets each; substreams 401-600).\n' ...
         'Largest difference from TUNED_RULES at xi = 0.5, 0.75, 1: %.3g (0 expected).\n\n'], ...
        size(rows, 1), 200, worst);
fprintf('%8s %8s %8s %8s %8s %8s %8s\n', 'xi', 'Pcorr A', 'Pcorr B', 'average', 'FN A', 'FP A', 'FP B');
for j = 1:nx
    mark = '';
    if abs(xis(j) - 1) < 1e-9, mark = '  (default)'; end
    fprintf('%8.4f %8.2f %8.2f %8.2f %8.3f %8.3f %8.3f%s\n', xis(j), mean(P(isA, j)), mean(P(~isA, j)), ...
            mean(P(:, j)), mean(FNm(isA, j)), mean(FPm(isA, j)), mean(FPm(~isA, j)), mark);
end
T = table(xis(:), mean(P(isA, :), 1)', mean(P(~isA, :), 1)', mean(P, 1)', mean(FNm(isA, :), 1)', ...
          mean(FPm(isA, :), 1)', mean(FPm(~isA, :), 1)', 'VariableNames', ...
          {'xi', 'Pcorr_A', 'Pcorr_B', 'Pcorr_all', 'FN_A', 'FP_A', 'FP_B'});
sdir = fullfile(root, 'results', 'xi_study');
if ~exist(sdir, 'dir'), mkdir(sdir); end
f = fullfile(sdir, 'xi_pretest.csv');
writetable(T, f);
fprintf('Written: %s\n', f);
end

function k = first_min(e)
% the first minimum of each column within 1e-12, in the order of SCED_TUNE
[m, N] = size(e);
best = Inf(1, N);
k = ones(1, N);
for i = 1:m
    upd = e(i, :) < best - 1e-12;
    best(upd) = e(i, upd);
    k(upd) = i;
end
end

function summarize(root)
sdir = fullfile(root, 'results', 'xi_study');
A = load_runs(sdir, '*_xi.mat');
C = load_runs(sdir, '*_xicsh.mat');
if isempty(A) && isempty(C)
    error('XiStudy:none', 'No results of XiStudy(''run'') or XiStudy(''csh'') in %s.', sdir);
end
out = cell(0, 10);
if ~isempty(A)
    fprintf('\nThe data of the simulation study (substreams 1-200, PSH data): SCED with the candidate set\n');
    fprintf('of its default rule and the EBIC with each xi; default = the rule of the paper (xi = 1 for\n');
    fprintf('the unpenalized initial value, 0.75 for the relaxed LASSO).  Against RUN_SCED_CELL: largest\n');
    fprintf('difference of the default fits %.3g, same selected set in %.1f%% of the data sets (0 and 100\n', ...
            max([A.check_main]), 100 * min([A.check_support]));
    fprintf('expected).\n');
    ids = [A.cell];
    out = [out; group_rows(root, A(ids >= 13), 'cells 13-44', 'psh')];
    out = [out; group_rows(root, A(ids <= 12), 'cells 1-12', 'psh')];
end
if ~isempty(C)
    fprintf('\nData from cause-specific hazards (the settings of Table S11; substreams 1-200): the same\n');
    fprintf('rules, accuracy against the pseudo-true PSH coefficients.  Against RUN_SCED_CELL: largest\n');
    fprintf('difference of the default fits %.3g, same selected set in %.1f%% of the data sets (0 and 100\n', ...
            max([C.check_main]), 100 * min([C.check_support]));
    fprintf('expected).\n');
    out = [out; group_rows(root, C, 'CSH data (Table S11)', 'csh')];
end
T = cell2table(out, 'VariableNames', {'cells', 'rule', 'Pcorr_A', 'Pcorr_B', 'Pcorr_all', 'FN_A', ...
                                      'FP_A', 'FP_B', 'MSE_A', 'MSE_B'});
f = fullfile(sdir, 'xi_reported.csv');
writetable(T, f);
fprintf('\nWritten: %s\n', f);
end

function A = load_runs(sdir, pat)
% the saved results of RUN_XI_CELL matching pat, as a struct array sorted by cell ([] if none)
L = dir(fullfile(sdir, pat));
A = [];
keep = {'xis', 'Pcorr', 'FP', 'FN', 'MSE', 'check_main', 'check_support', 'cell', 'rho', 'case_', 'tag'};
for i = 1:numel(L)
    a = load(fullfile(sdir, L(i).name), keep{:});
    b = struct();
    for k = 1:numel(keep), b.(keep{k}) = a.(keep{k}); end
    if isempty(A), A = b; else, A(end + 1) = b; end  %#ok<AGROW>
end
if ~isempty(A)
    [~, o] = sort([A.cell]);
    A = A(o);
end
end

function out = group_rows(root, A, label, design)
% printed rows (and rows of xi_reported.csv) for the cells of A
out = cell(0, 10);
if isempty(A), return; end
xis = A(1).xis;
nb = numel(xis) + 1;
labels = [{'default'}, arrayfun(@(x) sprintf('%.4f', x), xis, 'UniformOutput', false)];
sA = strcmp({A.case_}, 'A');  sB = ~sA;
P = reshape([A.Pcorr], nb, [])';  F = reshape([A.FP], nb, [])';  N = reshape([A.FN], nb, [])';
M = reshape([A.MSE], nb, [])';
fprintf('\n%s (%d settings: %d Case A, %d Case B)\n', label, numel(A), sum(sA), sum(sB));
fprintf('%-9s %8s %8s %8s %8s %8s %8s %8s %8s\n', 'xi', 'Pcorr A', 'Pcorr B', 'average', 'FN A', ...
        'FP A', 'FP B', 'MSE A', 'MSE B');
for j = 1:nb
    v = [mean(P(sA, j)), mean(P(sB, j)), mean(P(:, j)), mean(N(sA, j)), mean(F(sA, j)), ...
         mean(F(sB, j)), mean(M(sA, j)), mean(M(sB, j))];
    fprintf('%-9s %8.2f %8.2f %8.2f %8.3f %8.3f %8.3f %8.4f %8.4f\n', labels{j}, v);
    out(end + 1, :) = [{label, labels{j}}, num2cell(v)];  %#ok<AGROW>
end
for meth = {'GSELO', 'LSELO', 'SELO'}
    r = method_rows(root, meth{1}, A, design);
    if isempty(r), continue; end
    v = [mean(r(sA, 1)), mean(r(sB, 1)), mean(r(:, 1)), mean(r(sA, 3)), mean(r(sA, 2)), ...
         mean(r(sB, 2)), mean(r(sA, 4)), mean(r(sB, 4))];
    fprintf('%-9s %8.2f %8.2f %8.2f %8.3f %8.3f %8.3f %8.4f %8.4f\n', meth{1}, v);
    out(end + 1, :) = [{label, meth{1}}, num2cell(v)];  %#ok<AGROW>
end
end

function r = method_rows(root, meth, A, design)
% Pcorr, FP, FN, MSE of a competing method on the cells of A ([] if missing)
r = zeros(numel(A), 4);
for i = 1:numel(A)
    f = fullfile(root, 'results', design, sprintf('%s_%s_arrays.mat', meth, A(i).tag));
    if ~exist(f, 'file'), r = []; return; end
    m = load(f, 'beta_hat', 'Beta', 'truth');
    B = m.beta_hat;
    act = m.Beta(:) ~= 0;
    if strcmp(design, 'csh'), b0 = m.truth(:); else, b0 = m.Beta(:); end
    p = numel(b0);
    ix = 1:p;
    Sigma = A(i).rho .^ abs(ix - ix');
    nz = B ~= 0;
    D = B - b0;
    r(i, :) = [100 * mean(all(nz(act, :), 1) & ~any(nz(~act, :), 1)), mean(sum(nz(~act, :), 1)), ...
               mean(sum(~nz(act, :), 1)), mean(sum(D .* (Sigma * D), 1))];
end
end
