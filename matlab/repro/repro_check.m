function ok = repro_check()
%REPRO_CHECK  Tests and every display file in check mode (run_all.sh check); writes
%   results/check/PASSED on success.
o = repro_setup('check');
work = fileparts(o.res);
if exist(fullfile(work, 'PASSED'), 'file'), delete(fullfile(work, 'PASSED')); end
if exist(o.res, 'dir'), rmdir(o.res, 's'); end
if exist(o.out, 'dir'), rmdir(o.out, 's'); end
o = repro_setup('check');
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

fprintf('\n==== (1d) test_strata\n');
try
    ok1d = test_strata();
catch err
    fprintf('ERROR %s\n', err.message);
    ok1d = false;
end
nfail = nfail + ~ok1d;

fprintf('\n==== (1e) test_init\n');
try
    ok1e = test_init();
catch err
    fprintf('ERROR %s\n', err.message);
    ok1e = false;
end
nfail = nfail + ~ok1e;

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
        elseif strcmp(err.identifier, 'fresh:nodata')
            fprintf('  skip  %-9s (%s)\n', names{k}, err.message);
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
