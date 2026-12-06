function ok = repro_check(work_dir)
%REPRO_CHECK  Checks before the full run (a few minutes):
%   (1) TEST_SCED: the Fine-Gray loss, gradient, Hessian, SCED fits, BIC tuning, sandwich and
%       initial value against reference values of an independent Python implementation, and
%       internal consistency checks;
%   (2) TEST_COMPETITORS: the competing methods against reference values of an independent
%       Python implementation;
%   (3) a miniature of the whole pipeline: 2 replications of cells 37 (p = 10), 21 (p = 40) and
%       12 (p = 100, block update) for SCED, of cells 37 and 21 for the competing methods, of
%       the path cell 45, every display script on these results, the pilot study for the
%       candidate set on 2 data sets of cells 37 and 12, and GSELO's threshold sensitivity
%       (Table S7) on 2 data sets of cell 37, whose column for the threshold 1e-4 must equal
%       GSELO of the competing-methods run.
%   work_dir: folder for the miniature results (default: results/check).  On success the file
%   PASSED is written there.
here = fileparts(mfilename('fullpath'));
addpath(genpath(here));
if nargin < 1 || isempty(work_dir), work_dir = fullfile(here, '..', 'results', 'check'); end
if ~exist(work_dir, 'dir'), mkdir(work_dir); end
if exist(fullfile(work_dir, 'PASSED'), 'file'), delete(fullfile(work_dir, 'PASSED')); end
res = fullfile(work_dir, 'results');
out = fullfile(work_dir, 'output');
if exist(res, 'dir'), rmdir(res, 's'); end
if exist(out, 'dir'), rmdir(out, 's'); end
nfail = 0;

fprintf('\n==== (1) test_sced\n');
try
    ok1 = test_sced();
catch err
    fprintf('ERROR %s\n', err.message);  ok1 = false;
end
nfail = nfail + ~ok1;

fprintf('\n==== (2) test_competitors\n');
try
    ok2 = test_competitors();
catch err
    fprintf('ERROR %s\n', err.message);  ok2 = false;
end
nfail = nfail + ~ok2;

fprintf('\n==== (3) miniature pipeline\n');
steps = {@() run_sced_cell(37, res, 2), @() run_sced_cell(21, res, 2), @() run_sced_cell(12, res, 2), ...
         @() run_competitors_cell(37, [], 2, res, res), @() run_competitors_cell(21, [], 2, res, res), ...
         @() run_sced_cell(45, res, 2), @() make_all_displays(res, out), ...
         @() run_pilot_cell(37, res, 201:202), @() run_pilot_cell(12, res, 201:202), ...
         @() pilot_grid_summary(res, out), @() run_threshold_cell(37, fullfile(res, 'threshold'), 2), ...
         @() threshold_check(res, out)};
names = {'SCED, cell 37', 'SCED, cell 21', 'SCED, cell 12 (block)', 'competitors, cell 37', ...
         'competitors, cell 21', 'paths, cell 45', 'all display scripts', 'pilot, cell 37', ...
         'pilot, cell 12 (block)', 'pilot summary', 'GSELO thresholds, cell 37', ...
         'Table S7, threshold 1e-4 check'};
for k = 1:numel(steps)
    t = tic;
    try
        evalc('steps{k}();');
        fprintf('  PASS  %-28s %.1f s\n', names{k}, toc(t));
    catch err
        fprintf('  FAIL  %-28s %s\n', names{k}, err.message);
        nfail = nfail + 1;
    end
end
want = {'table1_selection_caseA.tex', ...
        'table2_selection_caseB.tex', 'table3_estimation_caseA.tex', 'figure3_large_p.pdf', ...
        'figure4_paths_gamma.pdf', 'figure5_paths_kappa.pdf', 'figure6_times.pdf', ...
        'tableS2_estimation_large_p.tex', 'pilot_grid.csv', 'pilot_grid.tex', ...
        'tableS7_gselo_threshold.tex', 'tableS7_gselo_threshold.csv'};
miss = want(~cellfun(@(f) exist(fullfile(out, f), 'file') == 2, want));
if isempty(miss)
    fprintf('  PASS  every display file written\n');
else
    fprintf('  FAIL  missing: %s\n', strjoin(miss, ', '));
    nfail = nfail + 1;
end
ok = nfail == 0;
if ok
    fid = fopen(fullfile(work_dir, 'PASSED'), 'w');  fprintf(fid, '%s\n', datestr(now));  fclose(fid);
    fprintf('\nREPRODUCTION CHECK PASSED\n');
else
    fprintf('\nREPRODUCTION CHECK FAILED (%d problem(s))\n', nfail);
end
end


function threshold_check(res, out)
% Table S7 on the miniature results; GSELO with the threshold 1e-4 must be GSELO of the
% competing-methods run (same data, same initial value, same path: the same selected sets, and
% the same estimates up to rounding)
tableS7(res, out);
c = paper_cells(37);
g = load(fullfile(res, 'threshold', ['GSELO_THR_' c.tag '_arrays.mat']));
s = load(fullfile(res, ['GSELO_' c.tag '_arrays.mat']), 'beta_hat', 'censoring_rate');
q = find(abs(g.thr_list - 1e-4) < 1e-12, 1);
if isempty(q) || ~isequal(size(g.beta_thr(:, :, q)), size(s.beta_hat)) || ...
        ~isequal(g.beta_thr(:, :, q) ~= 0, s.beta_hat ~= 0) || ...
        max(abs(reshape(g.beta_thr(:, :, q) - s.beta_hat, [], 1))) > 1e-6 || ...
        ~isequal(g.censoring_rate, s.censoring_rate)
    error('GSELO with the threshold 1e-4 differs from GSELO of the competing-methods run');
end
end
