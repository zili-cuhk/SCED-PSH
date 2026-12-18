function SeloAlgStudy(mode, varargin)
%SELOALGSTUDY  Authors' code or coordinate descent for GSELO and LSELO in the larger-dimensional
%   settings, on the pilot data.
%
%   SeloAlgStudy('test')                 checks (results/selo_alg_check)
%   SeloAlgStudy('run', ids, subs)       cells ids on substreams subs (results/selo_alg)
%   SeloAlgStudy('summary', first, last) Pcorr, FP, FN, MSE and time on substreams first-last
if nargin < 1 || isempty(mode), mode = 'summary'; end
root = fileparts(mfilename('fullpath'));
res = fullfile(root, 'results');
switch lower(mode)
    case 'test'
        ok1 = thresh_test();
        ok2 = test_competitors();
        a = run_selo_alg_cell(11, 201:202, fullfile(res, 'selo_alg_check'));
        ok3 = all(isfinite(a.Pcorr)) && all(isfinite(a.MSE)) && all(a.time(:) > 0);
        fprintf('\nthreshold rule: %d; comparator tests: %d; four variants on cell 11: %d\n', ok1, ok2, ok3);
        if ~(ok1 && ok2 && ok3)
            error('SeloAlgStudy:test', 'A check failed (see above).');
        end
        fprintf('selo_alg test passed\n');
    case 'run'
        if numel(varargin) < 2
            error('SeloAlgStudy:run', 'Give the cells and the substreams.');
        end
        for id = varargin{1}(:)'
            t0 = tic;
            run_selo_alg_cell(id, varargin{2}, fullfile(res, 'selo_alg'));
            fprintf('cell %d done (%.0f s)\n', id, toc(t0));
        end
    case 'summary'
        first = 201;  last = 240;
        if numel(varargin) >= 2, first = varargin{1};  last = varargin{2}; end
        summarize(res, first, last);
    otherwise
        error('SeloAlgStudy:mode', 'mode must be ''test'', ''run'' or ''summary''.');
end
end

function ok = thresh_test()
% CMP_LSELO_THRESH against a grid search on [0, |u|]
s = RandStream('mt19937ar', 'Seed', 1);
K = 5000;
bad = 0;  nzero = 0;
for t = 1:K
    mu = 10 ^ (3 + 2 * rand(s));
    lam = 10 ^ (-6 + 5 * rand(s));
    u = randn(s) * 10 ^ (-4 + 4 * rand(s));
    [b, C] = cmp_lselo_thresh(u, lam, mu);
    a = abs(u);
    grid = linspace(0, a, 200001);
    phi = 0.5 * (grid - a) .^ 2 + lam * (1 - 1 ./ (1 + mu * grid .^ 2));
    [pmin, i] = min(phi);
    bstar = grid(i);
    if b == 0
        nzero = nzero + 1;
        if a > 0 && ~(C.two && bstar <= C.b1 * (1 + 1e-3) + a / 2e5), bad = bad + 1; end
    else
        pb = 0.5 * (abs(b) - a) ^ 2 + lam * (1 - 1 / (1 + mu * b ^ 2));
        if pb > pmin + 1e-12 * max(1, pmin) + 1e-15 && abs(abs(b) - bstar) > 2 * a / 2e5 + 1e-9
            bad = bad + 1;
        end
        if C.two && abs(b) < C.b2 * (1 - 1e-9), bad = bad + 1; end
    end
end
fprintf('CMP_LSELO_THRESH against a grid search: %d cases (%d zero), %d failures\n', K, nzero, bad);
ok = bad == 0;
end

function summarize(res, first, last)
sdir = fullfile(res, 'selo_alg');
L = dir(fullfile(sdir, sprintf('*_seloalg_%d_%d.mat', first, last)));
if isempty(L)
    error('SeloAlgStudy:none', 'No results on substreams %d-%d in %s.', first, last, sdir);
end
A = cell(numel(L), 1);
for i = 1:numel(L)
    A{i} = load(fullfile(sdir, L(i).name), 'variants', 'Pcorr', 'MSE', 'FP', 'FN', 'time', 'cell', ...
                'n', 'p', 'case_', 'N', 'init_used');
end
A = [A{:}];
[~, o] = sort([A.cell]);
A = A(o);
V = A(1).variants;
nv = numel(V);
fprintf('\nGSELO and LSELO by the authors'' code (LQA) and by coordinate descent (CD), cells 1-12,\n');
fprintf('substreams %d-%d (%d data sets per cell; the pilot data, not the data sets of the paper).\n', ...
        first, last, A(1).N);
fprintf('%-24s', 'cell');
fprintf('%12s', V{:});
fprintf('   (Pcorr; initial value relaxed LASSO in %%)\n');
for i = 1:numel(A)
    fprintf('%-24s', sprintf('%d %s n%d p%d', A(i).cell, A(i).case_, A(i).n, A(i).p));
    fprintf('%12.1f', A(i).Pcorr);
    fprintf('   %3.0f\n', 100 * mean(A(i).init_used ~= 1));
end
P = reshape([A.Pcorr], nv, [])';  M = reshape([A.MSE], nv, [])';
FPm = reshape([A.FP], nv, [])';  FNm = reshape([A.FN], nv, [])';
Tm = cell2mat(arrayfun(@(a) mean(a.time, 2)', A(:), 'UniformOutput', false));
isA = strcmp({A.case_}, 'A');
fprintf('\n%-10s %8s %8s %8s %7s %7s %8s %9s\n', 'variant', 'Pcorr A', 'Pcorr B', 'all', 'FP', 'FN', ...
        'MSE', 'time (s)');
for v = 1:nv
    fprintf('%-10s %8.2f %8.2f %8.2f %7.3f %7.3f %8.4f %9.2f\n', V{v}, mean(P(isA, v)), ...
            mean(P(~isA, v)), mean(P(:, v)), mean(FPm(:, v)), mean(FNm(:, v)), mean(M(:, v)), ...
            mean(Tm(:, v)));
end
if first == 201 && last == 240 && numel(A) == 12
    fprintf('\nRule fixed in advance: CD if its average Pcorr exceeds LQA''s by at least 1 point.\n');
    for m = {'GSELO', 'LSELO'}
        jl = find(strcmp(V, [m{1} '-LQA']));
        jc = find(strcmp(V, [m{1} '-CD']));
        d = mean(P(:, jc)) - mean(P(:, jl));
        if d >= 1, pick = 'CD'; else, pick = 'LQA (the authors'' code)'; end
        fprintf('  %s: CD - LQA = %+.2f points -> %s\n', m{1}, d, pick);
    end
else
    fprintf('\n(not the full pilot comparison: no choice is made from these data sets)\n');
end
end
