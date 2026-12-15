function ok = repro_check()
%REPRO_CHECK  Checks of the code before the full run (run_all.sh check; a few minutes):
%   (1) TEST_SCED, TEST_KKT, TEST_CERT and (2) TEST_COMPETITORS: the Fine-Gray loss, SCED, the
%       KKT-calibrated threshold, the explicit ranges of Proposition 5 and the competing methods
%       against reference values of an independent implementation, and internal consistency checks;
%   (3) every display file in check mode (REPRO_SETUP('check')): 2 replications in cells 11, 12,
%       21, 37, 38, 41, 42 and 45, the pilot study on 2 data sets, the threshold study of GSELO in its
%       authors' code (Table S7), and the GSE5479 analyses on
%       200 probes with 2 bootstrap resamples (skipped when the data are not in data/GSE5479);
%       every display must write its files.
%   The miniature results are recomputed every time (results/check/results); on success the
%   file results/check/PASSED is written.
o = repro_setup('check');
work = fileparts(o.res);                               % results/check
if exist(fullfile(work, 'PASSED'), 'file'), delete(fullfile(work, 'PASSED')); end
if exist(o.res, 'dir'), rmdir(o.res, 's'); end
if exist(o.out, 'dir'), rmdir(o.out, 's'); end
o = repro_setup('check');                              % creates the folders again
nfail = 0;

fprintf('\n==== (1) test_sced\n');
try
    ok1 = test_sced();
catch err
    fprintf('ERROR %s\n', err.message);
    ok1 = false;
end
nfail = nfail + ~ok1;

fprintf('\n==== (1b) test_kkt\n');
try
    ok1b = test_kkt();
catch err
    fprintf('ERROR %s\n', err.message);
    ok1b = false;
end
nfail = nfail + ~ok1b;

fprintf('\n==== (1c) test_cert\n');
try
    ok1c = test_cert();
catch err
    fprintf('ERROR %s\n', err.message);
    ok1c = false;
end
nfail = nfail + ~ok1c;

fprintf('\n==== (2) test_competitors\n');
try
    ok2 = test_competitors();
catch err
    fprintf('ERROR %s\n', err.message);
    ok2 = false;
end
nfail = nfail + ~ok2;

fprintf('\n==== (3) every display file on a miniature of its computations\n');
addpath(o.root);
[names, files] = repro_display_names();
for k = 1:numel(names)
    t = tic;
    try
        evalc('feval(names{k}, ''check'');');
        miss = files{k}(~cellfun(@(f) exist(fullfile(o.out, f), 'file') == 2, files{k}));
        if isempty(miss)
            fprintf('  PASS  %-9s %6.1f s\n', names{k}, toc(t));
        else
            fprintf('  FAIL  %-9s not written: %s\n', names{k}, strjoin(miss, ', '));
            nfail = nfail + 1;
        end
    catch err
        if strcmp(err.identifier, 'gse5479:nodata')
            fprintf('  skip  %-9s (the GSE5479 files are not in %s)\n', names{k}, o.data);
        else
            fprintf('  FAIL  %-9s %s\n', names{k}, err.message);
            for j = 1:min(3, numel(err.stack))
                fprintf('          in %s, line %d\n', err.stack(j).name, err.stack(j).line);
            end
            nfail = nfail + 1;
        end
    end
end
ok = nfail == 0;
if ok
    write_lines(fullfile(work, 'PASSED'), {char(datetime('now'))});
    fprintf('\nREPRODUCTION CHECK PASSED\n');
else
    fprintf('\nREPRODUCTION CHECK FAILED (%d problem(s))\n', nfail);
end
end
