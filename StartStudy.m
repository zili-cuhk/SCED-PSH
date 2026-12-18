function StartStudy(mode, ids, design)
%STARTSTUDY  Pilot study of initial values for SCED in the larger-dimensional settings.
%
%   StartStudy('check')                    cell 11, two data sets
%   StartStudy('run', ids, design)         initial values in cells ids
%   StartStudy('summary', [], design)      results/start_study/start_study_<design>.csv
%   StartStudy('multi', ids, design)       SCED from several initial values
%   StartStudy('multisummary', [], design) results/start_study/start_study_multi_<design>.csv
%   StartStudy('gap', ids, design)         search and criterion misses of SCED
%   StartStudy('gapcheck')                 cells 11 and 22, two data sets each
%   StartStudy('gapsummary', [], design)   results/start_study/start_study_gap_<design>.csv

if nargin < 1 || isempty(mode), mode = 'run'; end
all_cells = nargin < 2 || isempty(ids);
if all_cells, ids = 1:12; end
if nargin < 3 || isempty(design), design = 'csh'; end
root = fileparts(mfilename('fullpath'));
switch lower(mode)
    case 'check'
        a = run_start_cell(11, fullfile(root, 'results', 'start_study_check'), 201:202, 'csh', 'all');
        fprintf('\nactive covariates missed (rows: data sets; columns: initial values):\n');
        disp(array2table(a.fn, 'VariableNames', a.names));
        fprintf('initial-value sizes:\n');
        disp(array2table(a.nsel, 'VariableNames', a.names));
        fprintf('largest difference between rl_bic and SCED''s initial value: %.3g (0 expected)\n', ...
                max(a.same_init));
        if ~(max(a.same_init) <= 1e-12) || ~all(a.ok(:))
            error('StartStudy:check', 'check failed');
        end
        fprintf('check passed (%.1f s per data set)\n', mean(a.secs));
    case 'run'
        for id = ids(:)'
            t0 = tic;
            run_start_cell(id, fullfile(root, 'results'), 201:240, design, 'first');
            fprintf('cell %d done (%.0f s)\n', id, toc(t0));
        end
    case 'summary'
        summarize(fullfile(root, 'results', 'start_study'), design);
    case 'multi'
        for id = ids(:)'
            t0 = tic;
            run_multistart_cell(id, fullfile(root, 'results'), design);
            fprintf('cell %d done (%.0f s)\n', id, toc(t0));
        end
    case 'multisummary'
        summarize_multi(fullfile(root, 'results', 'start_study'), design);
    case 'gap'
        if all_cells, ids = 1:44; end
        for id = ids(:)'
            t0 = tic;
            run_ebic_gap_cell(id, fullfile(root, 'results'), design);
            fprintf('cell %d done (%.0f s)\n', id, toc(t0));
        end
    case 'gapcheck'
        for id = [11 22]
            a = run_ebic_gap_cell(id, fullfile(root, 'results'), 'psh', 201:202);
            fprintf(['cell %d: SCED correct %s, kind %s, refit correct %s, polish correct %s ' ...
                     '(moves %s), seconds %s\n'], id, mat2str(a.correct), mat2str(a.kind), ...
                    mat2str(a.rp_correct), mat2str(a.pol_correct), mat2str(a.pol_moves), ...
                    mat2str(round(a.secs, 1)));
        end
        fprintf('gap check passed\n');
    case 'gapsummary'
        summarize_gap(fullfile(root, 'results', 'start_study'), design);
    otherwise
        error('StartStudy:mode', ['mode must be ''check'', ''run'', ''summary'', ''multi'', ' ...
              '''multisummary'', ''gap'', ''gapcheck'' or ''gapsummary''.']);
end
end

function summarize_gap(sdir, design)
L = dir(fullfile(sdir, sprintf('*_%s_gap.mat', design)));
if isempty(L)
    error('StartStudy:none', 'No results of the EBIC study for the %s design in %s.', design, sdir);
end
A = cell(numel(L), 1);
for i = 1:numel(L)
    A{i} = load(fullfile(sdir, L(i).name));
end
old = cellfun(@(x) ~isfield(x, 'pol_correct'), A);
if any(old)
    fprintf('Skipped (an earlier version of the study): %s\n', strjoin({L(old).name}, ', '));
    A = A(~old);
end
if isempty(A), error('StartStudy:none', 'No results of the current EBIC study.'); end
A = [A{:}];
[~, o] = sort([A.cell]);
A = A(o);
nc = numel(A);
xis = A(1).xis;
pc = nan(nc, 1);  k1 = pc;  k2 = pc;  onp = pc;  pr = pc;  pp = pc;
fp = pc;  fn = pc;  pfp = pc;  pfn = pc;  mv = pc;  pt = nan(nc, numel(xis));
for i = 1:nc
    a = A(i);
    miss = ~a.correct(:);
    pc(i) = 100 * mean(a.correct);
    k1(i) = 100 * mean(a.kind == 1);
    k2(i) = 100 * mean(a.kind == 2);
    onp(i) = 100 * mean(a.onpath(:) & miss);
    pr(i) = 100 * mean(a.rp_correct);
    pp(i) = 100 * mean(a.pol_correct);
    fp(i) = mean(a.fp);  fn(i) = mean(a.fn);
    pfp(i) = mean(a.pol_fp);  pfn(i) = mean(a.pol_fn);
    mv(i) = mean(a.pol_moves);
    pt(i, :) = 100 * mean(a.prefer_true & miss, 1);
end
fprintf(['\nSCED''s misses and two searches under its own criterion, on the pilot data (%s design,\n' ...
         'substreams 201-240). e(S): the EBIC of SCED''s rule at the unpenalized refit on the support S.\n' ...
         'Pcorr: SCED as it is (%% of data sets). search: misses in which the true model S0 beats\n' ...
         'SCED''s model and every model one covariate away from S0 (a search under e could find it).\n' ...
         'criterion: misses in which SCED''s model or a neighbour of S0 is not worse than S0 under e\n' ...
         '(no search under e selects S0). on path: misses with S0 among the candidate fits.\n' ...
         'refit: the candidate fit with the smallest e. polish: SCED, then add/remove moves while e\n' ...
         'decreases. FP, FN: means per data set (SCED; polish).\n\n'], design);
fprintf('%-5s %-4s %4s %4s %5s %3s %7s %7s %9s %8s %7s %7s %6s %6s %6s %6s\n', 'cell', 'case', ...
        'n', 'p', 'rho', 'cr', 'Pcorr', 'search', 'criterion', 'on path', 'refit', 'polish', ...
        'FP', 'FN', 'pFP', 'pFN');
for i = 1:nc
    fprintf('%-5d %-4s %4d %4d %5.2f %3d %7.1f %7.1f %9.1f %8.1f %7.1f %7.1f %6.2f %6.2f %6.2f %6.2f\n', ...
            A(i).cell, A(i).case_, A(i).n, A(i).p, A(i).rho, round(100 * A(i).cr), pc(i), k1(i), ...
            k2(i), onp(i), pr(i), pp(i), fp(i), fn(i), pfp(i), pfn(i));
end
ids = [A.cell];
cs = {A.case_};
nn = [A.n];
gnames = {'all settings', 'cells 1-12 (larger p)', 'cells 13-44 (main)', 'Case A, n = 300', ...
          'Case A, n = 500', 'Case B, n = 300', 'Case B, n = 500'};
gsel = {true(1, nc), ids <= 12, ids >= 13, strcmp(cs, 'A') & nn == 300, ...
        strcmp(cs, 'A') & nn == 500, strcmp(cs, 'B') & nn == 300, strcmp(cs, 'B') & nn == 500};
fprintf('\nAverages over settings\n');
fprintf('%-23s %3s %7s %7s %9s %8s %7s %7s %6s %6s %6s %6s\n', '', 'k', 'Pcorr', 'search', ...
        'criterion', 'on path', 'refit', 'polish', 'FP', 'FN', 'pFP', 'pFN');
for g = 1:numel(gnames)
    s = gsel{g};
    if ~any(s), continue; end
    fprintf('%-23s %3d %7.1f %7.1f %9.1f %8.1f %7.1f %7.1f %6.2f %6.2f %6.2f %6.2f\n', gnames{g}, ...
            sum(s), mean(pc(s)), mean(k1(s)), mean(k2(s)), mean(onp(s)), mean(pr(s)), mean(pp(s)), ...
            mean(fp(s)), mean(fn(s)), mean(pfp(s)), mean(pfn(s)));
end
xl = strcat('xi=', strsplit(num2str(xis)));
fprintf('\nMisses in which e(S0) < e(SCED''s model) with another xi (%% of data sets, all settings):');
tmp = [xl; num2cell(mean(pt, 1))];
fprintf(' %s %.1f;', tmp{:});
fprintf('\n');
isB = strcmp(cs, 'B');
fprintf(['\nCriterion fixed before the run (PSH data, all 44 settings): a variant is adopted only if its\n' ...
         'Pcorr exceeds SCED''s by at least 1 point on average over the 44 settings and Case B (22\n' ...
         'settings) loses no more than 0.5 point on average.\n']);
names = {'refit', 'polish'};
vals = {pr, pp};
for v = 1:2
    d_all = mean(vals{v} - pc);
    d_B = mean(vals{v}(isB) - pc(isB));
    fprintf('%-7s %+.1f points over the %d settings, %+.1f over Case B: ', names{v}, d_all, nc, d_B);
    if nc < 44
        fprintf('only %d of the 44 settings are done, no decision yet.\n', nc);
    elseif ~strcmp(design, 'psh')
        fprintf('the decision uses the PSH data.\n');
    elseif d_all >= 1 && d_B >= -0.5
        fprintf('criterion met.\n');
    else
        fprintf('criterion not met.\n');
    end
end
vn = [{'cell', 'n', 'p', 'rho', 'cr', 'Pcorr', 'search', 'criterion', 'on_path', 'refit', ...
       'polish', 'FP', 'FN', 'polish_FP', 'polish_FN', 'polish_moves'}, ...
      strcat('true_preferred_xi_', strrep(strsplit(num2str(xis)), '.', '_'))];
M = [ids', nn', [A.p]', [A.rho]', [A.cr]', pc, k1, k2, onp, pr, pp, fp, fn, pfp, pfn, mv, pt];
T = array2table(M, 'VariableNames', vn);
T.case_ = cs';
T = movevars(T, 'case_', 'After', 'cell');
f = fullfile(sdir, sprintf('start_study_gap_%s.csv', design));
writetable(T, f);
fprintf('Written: %s\n', f);
end

function summarize_multi(sdir, design)
L = dir(fullfile(sdir, sprintf('*_%s_multi.mat', design)));
if isempty(L)
    error('StartStudy:none', 'No step-2 results for the %s design in %s.', design, sdir);
end
A = cell(numel(L), 1);
for i = 1:numel(L)
    A{i} = load(fullfile(sdir, L(i).name));
end
A = [A{:}];
[~, o] = sort([A.cell]);
A = A(o);
strat = A(1).strategies;
S = numel(strat);
nc = numel(A);
pc = nan(nc, S);  fpm = nan(nc, S);  fnm = nan(nc, S);  takemax = nan(nc, 1);  secs = nan(nc, 1);
kp = find(strcmp(strat, 'bic+max'));
for i = 1:nc
    a = A(i);
    pc(i, :) = 100 * mean(a.correct, 1);
    fpm(i, :) = mean(a.fp, 1);
    fnm(i, :) = mean(a.fn, 1);
    takemax(i) = 100 * mean(a.chosen(:, kp) == 2);
    secs(i) = mean(a.secs);
end

fprintf('\nStep 2: SCED from several initial values on the pilot data (%s design, substreams\n', design);
fprintf('201-240): %% of data sets in which the true model is selected (Pcorr)\n\n');
fprintf('%-5s %-4s %4s %4s', 'cell', 'case', 'n', 'p');
fprintf(' %13s', strat{:});
fprintf(' %13s\n', 'rl_max taken');
for i = 1:nc
    fprintf('%-5d %-4s %4d %4d', A(i).cell, A(i).case_, A(i).n, A(i).p);
    fprintf(' %13.1f', pc(i, :));
    fprintf(' %13.1f\n', takemax(i));
end

cs = {A.case_};
nn = [A.n];
gnames = {'all settings', 'Case A, n = 300', 'Case A, n = 500', 'Case B, n = 300', ...
          'Case B, n = 500', 'Case B'};
gsel = {true(1, nc), strcmp(cs, 'A') & nn == 300, strcmp(cs, 'A') & nn == 500, ...
        strcmp(cs, 'B') & nn == 300, strcmp(cs, 'B') & nn == 500, strcmp(cs, 'B')};
fprintf('\nBy group (cells weighted equally): Pcorr, mean false positives, mean false negatives\n\n');
fprintf('%-16s %-6s', 'group', '');
fprintf(' %13s', strat{:});
fprintf('\n');
for g = 1:numel(gnames)
    s = gsel{g};
    if ~any(s), continue; end
    fprintf('%-16s %-6s', gnames{g}, 'Pcorr');
    fprintf(' %13.1f', mean(pc(s, :), 1));
    fprintf('\n%-16s %-6s', '', 'FP');
    fprintf(' %13.3f', mean(fpm(s, :), 1));
    fprintf('\n%-16s %-6s', '', 'FN');
    fprintf(' %13.3f', mean(fnm(s, :), 1));
    fprintf('\n');
end

sB = strcmp(cs, 'B');
d_all = mean(pc(:, kp)) - mean(pc(:, 1));
d_B = mean(pc(sB, kp)) - mean(pc(sB, 1));
fprintf(['\nStrategy fixed in advance (bic+max) against SCED as now (rl_bic): %+.1f points over the\n' ...
         '%d settings, %+.1f in Case B.\n'], d_all, nc, d_B);
if nc == 12 && d_all >= 2 && d_B >= 0
    fprintf('Criterion met (at least +2 points over the 12 settings, Case B not lower).\n');
elseif nc == 12
    fprintf('Criterion not met (it needs at least +2 points over the 12 settings and Case B not lower).\n');
else
    fprintf('Only %d of the 12 settings are done: no decision yet.\n', nc);
end

vn = [{'cell', 'n', 'p'}, strcat('Pcorr_', matlab.lang.makeValidName(strat)), ...
      strcat('FP_', matlab.lang.makeValidName(strat)), strcat('FN_', matlab.lang.makeValidName(strat)), ...
      {'rl_max_taken_pct', 'secs_per_dataset'}];
M = [[A.cell]', [A.n]', [A.p]', pc, fpm, fnm, takemax, secs];
T = array2table(M, 'VariableNames', vn);
T.case_ = cs';
T = movevars(T, 'case_', 'After', 'cell');
f = fullfile(sdir, sprintf('start_study_multi_%s.csv', design));
writetable(T, f);
fprintf('Written: %s\n', f);
end

function summarize(sdir, design)
L = dir(fullfile(sdir, sprintf('*_%s_starts.mat', design)));
if isempty(L)
    error('StartStudy:none', 'No results in %s.', sdir);
end
A = cell(numel(L), 1);
for i = 1:numel(L)
    A{i} = load(fullfile(sdir, L(i).name));
end
A = [A{:}];
[~, o] = sort([A.cell]);
A = A(o);
names = A(1).names;
K = numel(names);
nc = numel(A);
cont = nan(nc, K);  fnm = nan(nc, K);  szm = nan(nc, K);  pair = nan(nc, K);
anyc = nan(nc, 1);  Nuse = zeros(nc, 1);  N1 = zeros(nc, 1);  same = nan(nc, 1);  secs = nan(nc, 1);
for i = 1:nc
    a = A(i);
    use = a.used(:) ~= 1;
    Nuse(i) = sum(use);
    N1(i) = sum(~use);
    C = a.contains(use, :);
    cont(i, :) = 100 * mean(C, 1);
    fnm(i, :) = mean(a.fn(use, :), 1);
    szm(i, :) = mean(a.nsel(use, :), 1);
    pair(i, :) = 100 * mean(C(:, 1) | C, 1);
    anyc(i) = 100 * mean(any(C, 2));
    v = a.same_init(~isnan(a.same_init));
    if ~isempty(v), same(i) = max(v); end
    secs(i) = mean(a.secs);
end

fprintf('\nInitial values on the pilot data (%s design, substreams 201-240), data sets with the\n', design);
fprintf('relaxed-LASSO start (p > n1): %% of data sets whose initial value contains all three\n');
fprintf('active covariates\n\n');
fprintf('%-5s %-4s %4s %4s %3s', 'cell', 'case', 'n', 'p', 'N');
fprintf(' %8s', names{:});
fprintf(' %8s\n', 'any');
for i = 1:nc
    fprintf('%-5d %-4s %4d %4d %3d', A(i).cell, A(i).case_, A(i).n, A(i).p, Nuse(i));
    fprintf(' %8.1f', cont(i, :));
    fprintf(' %8.1f\n', anyc(i));
end

gnames = {'Case A, n = 300', 'Case A, n = 500', 'Case B, n = 300', 'Case B, n = 500'};
cs = {A.case_};
nn = [A.n];
gsel = {strcmp(cs, 'A') & nn == 300, strcmp(cs, 'A') & nn == 500, ...
        strcmp(cs, 'B') & nn == 300, strcmp(cs, 'B') & nn == 500};
fprintf('\nBy group (cells weighted equally): %% containing all active covariates; %% for rl_bic\n');
fprintf('together with the initial value (either contains them); mean number missed; mean size\n\n');
fprintf('%-16s %-9s', 'group', '');
fprintf(' %8s', names{:});
fprintf(' %8s\n', 'any');
for g = 1:numel(gnames)
    s = gsel{g};
    if ~any(s), continue; end
    fprintf('%-16s %-9s', gnames{g}, 'contains');
    fprintf(' %8.1f', mean(cont(s, :), 1));
    fprintf(' %8.1f\n', mean(anyc(s)));
    fprintf('%-16s %-9s', '', '+rl_bic');
    fprintf(' %8.1f', mean(pair(s, :), 1));
    fprintf('\n');
    fprintf('%-16s %-9s', '', 'missed');
    fprintf(' %8.2f', mean(fnm(s, :), 1));
    fprintf('\n');
    fprintf('%-16s %-9s', '', 'size');
    fprintf(' %8.1f', mean(szm(s, :), 1));
    fprintf('\n');
end

s = gsel{1};
if any(s)
    base = mean(cont(s, 1));
    gain = mean(pair(s, :), 1) - base;
    gain(1) = 0;
    [gbest, jb] = max(gain);
    fprintf(['\nCase A, n = 300: rl_bic contains all active covariates in %.1f%% of the data sets;\n' ...
             'with %s as a second initial value, %.1f%% (+%.1f points); all initial values\n' ...
             'together, %.1f%%.\n'], base, names{jb}, base + gbest, gbest, mean(anyc(s)));
    if gbest >= 10
        fprintf(['Criterion met (at least +10 points): step 2, SCED from rl_bic and %s with the\n' ...
                 'EBIC over all fits, is worth running on the pilot data.\n'], names{jb});
    else
        fprintf(['Criterion not met (less than +10 points): no initial value is clearly better;\n' ...
                 'stop here.\n']);
    end
end
fprintf('Data sets with the unpenalized start (p <= n1), left out: %d.\n', sum(N1));
fprintf('Largest difference between rl_bic and SCED''s initial value: %.3g (0 expected).\n', max(same));

vn = [{'cell', 'n', 'p', 'N', 'N_unpenalized_start'}, strcat('contains_', names), ...
      strcat('missed_', names), strcat('size_', names), strcat('with_rl_bic_', names), ...
      {'any_start', 'same_init_max', 'secs_per_dataset'}];
M = [[A.cell]', [A.n]', [A.p]', Nuse, N1, cont, fnm, szm, pair, anyc, same, secs];
T = array2table(M, 'VariableNames', vn);
T.case_ = cs';
T = movevars(T, 'case_', 'After', 'cell');
f = fullfile(sdir, sprintf('start_study_%s.csv', design));
writetable(T, f);
fprintf('Written: %s\n', f);
end
