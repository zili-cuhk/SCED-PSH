function FreshStudy(mode, varargin)
%FRESHSTUDY  The simulation study on new data sets (substreams 1001-1200), Supplementary Section S8.
%
%   FreshStudy('check')             checks the runner against saved results
%   FreshStudy('lock', xi)          fixes SCED's rule and records the code (results/fresh/LOCK.mat)
%   FreshStudy('run', group, w, W)  group 'main', 'csh' or 'big'; worker w of W
%   FreshStudy('summary')           results/fresh/fresh_summary.csv and fresh_settings.csv

if nargin < 1 || isempty(mode), mode = 'summary'; end
root = fileparts(mfilename('fullpath'));
res = fullfile(root, 'results');
switch lower(mode)
    case 'check'
        fresh_check(res);
    case 'lock'
        if isempty(varargin) || ~isnumeric(varargin{1}) || ~isscalar(varargin{1}) || ...
                ~(varargin{1} > 0)
            error('FreshStudy:lock', ['Give the xi of the EBIC: FreshStudy(''lock'', 0.75) or ' ...
                  'FreshStudy(''lock'', 1).']);
        end
        make_lock(root, res, varargin{1});
    case 'run'
        if isempty(varargin)
            error('FreshStudy:run', 'Give the group: ''main'', ''csh'' or ''big''.');
        end
        w = 1;  W = 1;
        if numel(varargin) >= 3, w = varargin{2};  W = varargin{3}; end
        run_group(root, res, varargin{1}, w, W);
    case 'summary'
        summarize(res);
    otherwise
        error('FreshStudy:mode', 'mode must be ''check'', ''lock'', ''run'' or ''summary''.');
end
end

function s = fresh_subs()
s = 1001:1200;
end

function m = fresh_methods()
m = {'lasso', 'alasso', 'scad', 'mcp', 'selo', 'mic', 'gselo', 'lselo'};
end

function [ids, design] = group_cells(group)
switch lower(group)
    case 'main'
        ids = paper_cell_ids('main');  design = 'psh';
    case 'csh'
        ids = paper_cell_ids('csh');  design = 'csh';
    case 'big'
        ids = paper_cell_ids('large');  design = 'psh';
    otherwise
        error('FreshStudy:group', 'The group must be ''main'', ''csh'' or ''big''.');
end
end

function fresh_check(res)
cdir = fullfile(res, 'fresh_check');
if ~exist(cdir, 'dir'), mkdir(cdir); end
pf = fullfile(cdir, 'PASSED');
if exist(pf, 'file'), delete(pf); end
def = sced_default_cfg();
c = paper_cells(22);
ok = true;
ref = load(fullfile(res, 'psh', [c.tag '_arrays.mat']), 'beta_hat');
a = run_fresh_cell(22, cdir, def.ebic_xi, 1:5, 'psh');
[d1, s1] = compare(a.beta_hat, ref.beta_hat(:, 1:5));
a = run_fresh_cell(22, cdir, def.ebic_xi, 3:4, 'psh');
[d2, s2] = compare(a.beta_hat, ref.beta_hat(:, 3:4));
fprintf(['SCED (RUN_FRESH_CELL, xi = %g) against RUN_SCED_CELL: substreams 1-5 largest ' ...
         'difference %.3g (same selections: %d), substreams 3-4 %.3g (%d)\n'], def.ebic_xi, d1, s1, d2, s2);
ok = ok && d1 <= 1e-8 && s1 && d2 <= 1e-8 && s2;
meth = {'lasso', 'mic', 'gselo', 'lselo'};
d12 = fullfile(cdir, 'subs12');
d23 = fullfile(cdir, 'subs23');
run_competitors_cell(22, meth, 2, d12, '', 'psh');
run_competitors_cell(22, meth, [], d23, '', 'psh', 2:3);
for m = meth
    f = sprintf('%s_%s_arrays.mat', upper(m{1}), c.tag);
    x = load(fullfile(d12, f), 'beta_hat');
    y = load(fullfile(d23, f), 'beta_hat');
    r = load(fullfile(res, 'psh', f), 'beta_hat');
    e1 = max(abs(x.beta_hat(:, 2) - y.beta_hat(:, 1)));
    [e2, s2] = compare(x.beta_hat, r.beta_hat(:, 1:2));
    [e3, s3] = compare(y.beta_hat, r.beta_hat(:, 2:3));
    fprintf(['%-6s substream 2 in both runs: difference %.3g; against the saved results: ' ...
             'substreams 1-2 %.3g (same selections: %d), 2-3 %.3g (%d)\n'], upper(m{1}), e1, e2, s2, e3, s3);
    ok = ok && e1 == 0 && e2 <= 1e-8 && s2 && e3 <= 1e-8 && s3;
end
if ~ok
    error('FreshStudy:check', 'The check failed (see the differences above).');
end
fid = fopen(pf, 'w');
fprintf(fid, 'FreshStudy check passed %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
fclose(fid);
fprintf('fresh check passed\n');
end

function [d, same] = compare(B1, B2)
d = max(abs(B1(:) - B2(:)));
same = isequal(B1 ~= 0, B2 ~= 0);
end

function F = locked_files(root)
F = {};
for d = {fullfile('matlab', 'sced'), fullfile('matlab', 'competitors'), fullfile('matlab', 'simulation')}
    L = dir(fullfile(root, d{1}, '*.m'));
    for i = 1:numel(L)
        F{end + 1} = fullfile(d{1}, L(i).name);  %#ok<AGROW>
    end
end
F = sort(F);
end

function h = md5_file(f)
if ~usejava('jvm')
    error('FreshStudy:java', 'The MD5 of the code needs Java (run MATLAB without -nojvm).');
end
fid = fopen(f, 'r');
if fid < 0, error('FreshStudy:file', 'Cannot read %s.', f); end
b = fread(fid, inf, '*uint8');
fclose(fid);
md = java.security.MessageDigest.getInstance('MD5');
if ~isempty(b), md.update(b); end
h = sprintf('%02x', typecast(md.digest(), 'uint8'));
end

function make_lock(root, res, xi)
fdir = fullfile(res, 'fresh');
lf = fullfile(fdir, 'LOCK.mat');
if exist(lf, 'file')
    L = load(lf, 'time', 'xi');
    error('FreshStudy:lock', 'The rule was locked on %s (xi = %g); a lock is made once only.', ...
          L.time, L.xi);
end
if ~exist(fullfile(res, 'fresh_check', 'PASSED'), 'file')
    error('FreshStudy:lock', 'Run FreshStudy(''check'') first.');
end
if exist(fdir, 'dir') && ~isempty(dir(fullfile(fdir, '**', '*_arrays.mat')))
    error('FreshStudy:lock', 'Results on new data sets already exist in %s.', fdir);
end
def = sced_default_cfg();
files = locked_files(root);
md5 = cellfun(@(f) md5_file(fullfile(root, f)), files, 'UniformOutput', false);
L = struct('time', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), 'xi', xi, ...
           'xi_paper', def.ebic_xi, 'xi_lasso', def.ebic_xi_lasso, 'gamma_grid', def.gamma_grid, ...
           'kappa_grid', def.kappa_grid, 'gamma_grid_lasso', def.gamma_grid_lasso, ...
           'kappa_grid_lasso', def.kappa_grid_lasso, 'substreams', fresh_subs(), ...
           'methods', {fresh_methods()}, 'cells_main', paper_cell_ids('main'), ...
           'cells_csh', paper_cell_ids('csh'), 'cells_big', paper_cell_ids('large'), ...
           'files', {files}, 'md5', {md5}, 'matlab', version);
if ~exist(fdir, 'dir'), mkdir(fdir); end
save(lf, '-struct', 'L');
s = L.substreams;
lines = {sprintf('SCED replication on new data sets: rule locked %s (MATLAB %s)', L.time, L.matlab), ...
         sprintf(['New data sets: substreams %d-%d of the random-number stream of every cell ' ...
                  '(seed = cell number); the paper uses 1-200, the pilot study 201-240, the ' ...
                  'pre-test 401-600.'], min(s), max(s)), ...
         sprintf(['SCED, unpenalized initial value (cells 13-44, Table S11 settings): gamma in ' ...
                  '{%s} x kappa in {%s}, EBIC with xi = %g (the paper so far: xi = %g).'], ...
                 num2str(L.gamma_grid, '%.3g '), num2str(L.kappa_grid, '%.2g '), L.xi, L.xi_paper), ...
         sprintf(['SCED, relaxed-LASSO initial value (cells 1-12): gamma in {%s} x kappa in {%s}, ' ...
                  'EBIC with xi = %g (unchanged).'], num2str(L.gamma_grid_lasso, '%.3g '), ...
                 num2str(L.kappa_grid_lasso, '%.2g '), L.xi_lasso), ...
         sprintf('Competing methods (their own procedures, RUN_COMPETITORS_CELL): %s.', ...
                 strjoin(upper(L.methods), ', ')), ...
         sprintf('Cells: main %s; csh %s; big %s.', mat2str(L.cells_main), mat2str(L.cells_csh), ...
                 mat2str(L.cells_big)), ...
         'Whatever they show, the results on these data sets are to be reported.', ...
         'MD5 of the code (matlab/sced, matlab/competitors, matlab/simulation):'};
for i = 1:numel(files)
    lines{end + 1} = sprintf('  %s  %s', md5{i}, strrep(files{i}, '\', '/'));  %#ok<AGROW>
end
fid = fopen(fullfile(fdir, 'LOCK.txt'), 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
fprintf('%s\n', lines{1:7});
fprintf('Written: %s and LOCK.txt (%d code files)\n', lf, numel(files));
end

function L = verify_lock(root, res)
lf = fullfile(res, 'fresh', 'LOCK.mat');
if ~exist(lf, 'file')
    error('FreshStudy:run', 'No lock: run FreshStudy(''lock'', xi) first.');
end
L = load(lf);
files = locked_files(root);
if ~isequal(files, L.files)
    error('FreshStudy:run', 'The code files differ from those of the lock (%s).', L.time);
end
for i = 1:numel(files)
    if ~strcmp(md5_file(fullfile(root, files{i})), L.md5{i})
        error('FreshStudy:run', '%s has changed since the lock (%s).', files{i}, L.time);
    end
end
end

function run_group(root, res, group, w, W)
if ~exist(fullfile(res, 'fresh_check', 'PASSED'), 'file')
    error('FreshStudy:run', 'Run FreshStudy(''check'') first.');
end
L = verify_lock(root, res);
[ids, design] = group_cells(group);
ids = ids(w:W:end);
d = fullfile(res, 'fresh', design);
if ~exist(d, 'dir'), mkdir(d); end
meth = fresh_methods();
fprintf(['New data sets (substreams %d-%d), group %s, worker %d of %d: cells %s; SCED with ' ...
         'xi = %g (locked %s)\n'], min(L.substreams), max(L.substreams), group, w, W, ...
        mat2str(ids), L.xi, L.time);
for id = ids(:)'
    t0 = tic;
    c = paper_cells(id);
    if ~exist(fullfile(d, [c.tag '_arrays.mat']), 'file')
        run_fresh_cell(id, d, L.xi, L.substreams, design);
    end
    have = cellfun(@(m) exist(fullfile(d, sprintf('%s_%s_arrays.mat', upper(m), c.tag)), 'file') == 2, ...
                   meth);
    if ~all(have)
        run_competitors_cell(id, meth(~have), [], d, d, design, L.substreams);
    end
    fprintf('cell %d done (%.0f s)\n', id, toc(t0));
end
end

function summarize(res)
lf = fullfile(res, 'fresh', 'LOCK.mat');
if ~exist(lf, 'file')
    error('FreshStudy:summary', 'No lock yet: FreshStudy(''lock'', xi).');
end
L = load(lf);
groups = {'main', 'csh', 'big'};
titles = {'Cells 13-44 (Tables 1-2; PSH data)', ...
          'Settings of Table S11 (data from cause-specific hazards)', ...
          'Cells 1-12 (larger dimensions; PSH data)'};
rows = cell(0, 14);
dcs = [];
for g = 1:numel(groups)
    [ids, design] = group_cells(groups{g});
    d = fullfile(res, 'fresh', design);
    for id = ids(:)'
        c = paper_cells(id);
        fS = fullfile(d, [c.tag '_arrays.mat']);
        if ~exist(fS, 'file'), continue; end
        a = load(fS, 'truth', 'act', 'beta_hat', 'beta_alt', 'ebic_xi_alt');
        base = {groups{g}, id, c.case_, c.n, c.p, c.rho, round(100 * c.cr)};
        rows = add_row(rows, base, 'new', 'SCED', sel_vals(a.beta_hat, a, c.rho));
        for k = 1:numel(a.ebic_xi_alt)
            rows = add_row(rows, base, 'new', sprintf('SCED, xi = %g', a.ebic_xi_alt(k)), ...
                           sel_vals(a.beta_alt(:, :, k), a, c.rho));
        end
        for M = upper(fresh_methods())
            f = fullfile(d, sprintf('%s_%s_arrays.mat', M{1}, c.tag));
            if exist(f, 'file')
                b = load(f, 'beta_hat', 'data_check');
                rows = add_row(rows, base, 'new', M{1}, sel_vals(b.beta_hat, a, c.rho));
                dcs(end + 1) = b.data_check;  %#ok<AGROW>
            end
        end
        fP = fullfile(res, design, [c.tag '_arrays.mat']);
        if ~exist(fP, 'file'), continue; end
        ap = load(fP, 'truth', 'act', 'beta_hat');
        rows = add_row(rows, base, 'paper', 'SCED', sel_vals(ap.beta_hat, ap, c.rho));
        if abs(L.xi - L.xi_paper) > 1e-12 && ~strcmp(groups{g}, 'big')
            if strcmp(design, 'psh'), sfx = '_xi.mat'; else, sfx = '_xicsh.mat'; end
            fX = fullfile(res, 'xi_study', [c.tag sfx]);
            if exist(fX, 'file')
                x = load(fX, 'xis', 'Pcorr', 'MSE', 'FP', 'FN', 'Size');
                j = find(abs(x.xis - L.xi) < 1e-9, 1) + 1;
                if ~isempty(j)
                    rows = add_row(rows, base, 'paper', 'SCED, locked rule', ...
                                   [x.Pcorr(j), x.MSE(j), x.FP(j), x.FN(j), x.Size(j)]);
                end
            end
        end
        for M = upper(fresh_methods())
            f = fullfile(res, design, sprintf('%s_%s_arrays.mat', M{1}, c.tag));
            if exist(f, 'file')
                b = load(f, 'beta_hat');
                rows = add_row(rows, base, 'paper', M{1}, sel_vals(b.beta_hat, ap, c.rho));
            end
        end
    end
end
if isempty(rows)
    error('FreshStudy:summary', 'No results on the new data sets yet.');
end
T = cell2table(rows, 'VariableNames', {'group', 'data', 'cell', 'case_', 'n', 'p', 'rho', 'cr', ...
                                       'method', 'Pcorr', 'MSE', 'FP', 'FN', 'Size'});
writetable(T, fullfile(res, 'fresh', 'fresh_settings.csv'));
fprintf(['\nSCED''s rule locked %s: xi = %g for the unpenalized initial value (the paper so far: ' ...
         '%g); relaxed-LASSO rule (cells 1-12) xi = %g.\n'], L.time, L.xi, L.xi_paper, L.xi_lasso);
fprintf(['New data sets: substreams %d-%d.  SCED: on the new data sets the locked rule, on the ' ...
         'data sets of the paper the rule of the paper;\n"SCED, locked rule": the locked rule on ' ...
         'the data sets of the paper (XiStudy); "SCED, xi = x": the same fits as SCED with xi = x.\n'], ...
        min(L.substreams), max(L.substreams));
fprintf(['Same data sets for SCED and the competing methods (censoring rates and tau): largest ' ...
         'difference %.3g in %d runs, %d not checked (0 and 0 expected).\n'], max([dcs, 0]), ...
        sum(~isnan(dcs)), sum(isnan(dcs)));
S = cell(0, 13);
for g = 1:numel(groups)
    Tg = T(strcmp(T.group, groups{g}), :);
    if isempty(Tg), continue; end
    done = unique(Tg.cell(strcmp(Tg.data, 'new')));
    fprintf('\n%s: %d settings on the new data sets\n', titles{g}, numel(done));
    fprintf('%-18s %7s %7s %7s %7s %7s %7s %8s %8s | %7s %7s %7s\n', '', 'new', '', '', '', '', '', ...
            '', '', 'paper', '', '');
    fprintf('%-18s %7s %7s %7s %7s %7s %7s %8s %8s | %7s %7s %7s\n', 'method', 'Pcorr A', 'Pcorr B', ...
            'all', 'FN A', 'FP A', 'FP B', 'MSE A', 'MSE B', 'Pcorr A', 'Pcorr B', 'all');
    labels = unique(Tg.method, 'stable');
    for i = 1:numel(labels)
        vn = avg_vals(Tg, 'new', labels{i}, done);
        vp = avg_vals(Tg, 'paper', labels{i}, done);
        fprintf('%-18s %7.2f %7.2f %7.2f %7.3f %7.3f %7.3f %8.4f %8.4f | %7.2f %7.2f %7.2f\n', ...
                labels{i}, vn(1:8), vp(1:3));
        S(end + 1, :) = [{groups{g}, labels{i}}, num2cell([vn(1:8), vp(1:3)])];  %#ok<AGROW>
    end
    isnew = strcmp(Tg.data, 'new');
    for M = upper(fresh_methods())
        w = 0;  t = 0;  l = 0;  mw = 0;  k = 0;
        for cid = done(:)'
            x = Tg.Pcorr(isnew & strcmp(Tg.method, 'SCED') & Tg.cell == cid);
            y = Tg.Pcorr(isnew & strcmp(Tg.method, M{1}) & Tg.cell == cid);
            xm = Tg.MSE(isnew & strcmp(Tg.method, 'SCED') & Tg.cell == cid);
            ym = Tg.MSE(isnew & strcmp(Tg.method, M{1}) & Tg.cell == cid);
            if isempty(x) || isempty(y), continue; end
            k = k + 1;
            w = w + (x > y);  t = t + (x == y);  l = l + (x < y);  mw = mw + (xm < ym);
        end
        if k > 0
            fprintf(['SCED vs %-6s (new data sets): Pcorr higher / equal / lower in %d / %d / %d of %d ' ...
                     'settings; MSE lower in %d\n'], M{1}, w, t, l, k, mw);
        end
    end
end
U = cell2table(S, 'VariableNames', {'group', 'method', 'new_Pcorr_A', 'new_Pcorr_B', 'new_Pcorr_all', ...
                                    'new_FN_A', 'new_FP_A', 'new_FP_B', 'new_MSE_A', 'new_MSE_B', ...
                                    'paper_Pcorr_A', 'paper_Pcorr_B', 'paper_Pcorr_all'});
writetable(U, fullfile(res, 'fresh', 'fresh_summary.csv'));
fprintf('\nWritten: %s and fresh_settings.csv\n', fullfile(res, 'fresh', 'fresh_summary.csv'));
end

function v = sel_vals(B, a, rho)
% Pcorr (%), MSE = (b - b0)' Sigma (b - b0), FP, FN and Size, as SEL_METRICS
p = size(B, 1);
ix = 1:p;
Sigma = rho .^ abs(ix - ix');
act = a.act(:);
inact = setdiff((1:p)', act);
nz = B ~= 0;
correct = all(nz(act, :), 1) & ~any(nz(inact, :), 1);
D = B - a.truth(:);
v = [100 * mean(correct), mean(sum(D .* (Sigma * D), 1)), mean(sum(nz(inact, :), 1)), ...
     mean(sum(~nz(act, :), 1)), mean(sum(nz, 1))];
end

function rows = add_row(rows, base, data, label, v)
rows(end + 1, :) = [base(1), {data}, base(2:7), {label}, num2cell(v)];
end

function v = avg_vals(T, data, label, cells)
% Pcorr A, Pcorr B, Pcorr (all), FN A, FP A, FP B, MSE A, MSE B over the given cells (NaN if none)
k = strcmp(T.data, data) & strcmp(T.method, label) & ismember(T.cell, cells);
A = k & strcmp(T.case_, 'A');
B = k & strcmp(T.case_, 'B');
v = [mean(T.Pcorr(A)), mean(T.Pcorr(B)), mean(T.Pcorr(k)), mean(T.FN(A)), mean(T.FP(A)), ...
     mean(T.FP(B)), mean(T.MSE(A)), mean(T.MSE(B))];
end
