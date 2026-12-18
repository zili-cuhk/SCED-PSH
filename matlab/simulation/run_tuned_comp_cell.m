function res = run_tuned_comp_cell(id, out_dir, N, main_dir, subs)
%RUN_TUNED_COMP_CELL  The competing methods, each with its tuning rule chosen on the pre-test data
%   of cell id (Table S15).
%
%   res = RUN_TUNED_COMP_CELL(id, out_dir, N, main_dir, subs)
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4, main_dir = ''; end
if nargin < 5 || isempty(subs), subs = 401:600; end
c = paper_cells(id);
if ~strcmp(c.schedule, 'full')
    error('run_tuned_comp_cell:cell', 'cell %d is not a setting of Tables 1-2.', id);
end
methods = {'LSELO', 'GSELO', 'MIC', 'SELO', 'SCAD', 'MCP', 'ALASSO', 'LASSO'};
M = numel(methods);
pdir = fullfile(out_dir, 'pretest');
tdir = fullfile(out_dir, 'tuned');
if ~exist(pdir, 'dir'), mkdir(pdir); end
if ~exist(tdir, 'dir'), mkdir(tdir); end

n = c.n;  p = c.p;
if strcmp(c.signal, 'weak'), amp = 0.5; else, amp = 1.0; end
Beta = amp * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
cfg = sced_default_cfg();
cfg.model = 'psh';
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = calibrate_tau(Beta, Beta2, cfg.model, cfg.p0, Sigma, c.cr, 2e5, id + 1e6);
truth = pseudo_true(Beta, Beta2, cfg.model, cfg.p0, Sigma, tau, 2e5, id + 2e6);
act = find(Beta ~= 0);
inact = setdiff((1:p)', act);
design = struct('Beta', Beta, 'truth', truth, 'act', act, 'tau', tau, 'n', n, 'p', p, ...
                'rho', c.rho, 'target_cr', c.cr, 'signal', c.signal, 'case_', c.case_, ...
                'cell', id, 'tag', c.tag, 'model', 'psh');

stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
sann = RandStream('mrg32k3a', 'Seed', id + 1e6);

ver = struct('LSELO', 1, 'GSELO', 3, 'MIC', 1, 'SELO', 1, 'SCAD', 1, 'MCP', 1, 'ALASSO', 1, ...
             'LASSO', 1);
fpre = fullfile(pdir, [c.tag '_pretest_comp.mat']);
pre = [];
if exist(fpre, 'file') == 2
    pre = load(fpre);
    if ~isequal(pre.substreams(:)', subs(:)'), pre = []; end
end
redo = true(1, M);
if isempty(pre)
    pre = struct('methods', {methods}, 'substreams', subs, 'censoring_rate', zeros(1, numel(subs)));
else
    for m = 1:M
        v = 1;
        if isfield(pre, ['ver_' methods{m}]), v = pre.(['ver_' methods{m}]); end
        redo(m) = ~isfield(pre, ['FP_' methods{m}]) || v ~= ver.(methods{m});
    end
end
if any(redo)
    fprintf('pre-test, cell %d (psh): %s, substreams %d-%d, methods %s\n', id, c.tag, ...
            min(subs), max(subs), strjoin(methods(redo), ' '));
    J = numel(subs);
    for m = find(redo)
        R = tuning_grid(methods{m});
        pre.(['FP_' methods{m}]) = nan(numel(R.h), numel(R.xi), J);
        pre.(['FN_' methods{m}]) = nan(numel(R.h), numel(R.xi), J);
    end
    t_all = tic;
    for j = 1:J
        stream.Substream = subs(j);
        Z = randn(n, p) * Rchol;
        [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
        F = fg_prepare(X, Delta, Iota);
        pre.censoring_rate(j) = 1 - mean(Delta);
        for m = find(redo)
            R = tuning_grid(methods{m});
            for h = 1:numel(R.h)
                B = cmp_rule_fit(Z, F, methods{m}, R.h(h), 1:numel(R.xi), sann, subs(j));
                nz = B ~= 0;
                pre.(['FP_' methods{m}])(h, :, j) = sum(nz(inact, :), 1);
                pre.(['FN_' methods{m}])(h, :, j) = sum(~nz(act, :), 1);
            end
        end
        if mod(j, 10) == 0 || j == J
            fprintf('pre-test data set %d / %d  (%.1f s so far)\n', j, J, toc(t_all));
        end
    end
    fs = fullfile(pdir, [c.tag '_pretest.mat']);
    if exist(fs, 'file') == 2
        s = load(fs, 'censoring_rate', 'substreams');
        if isequal(s.substreams(:)', subs(:)')
            d = max(abs(s.censoring_rate(:) - pre.censoring_rate(:)));
            fprintf('pre-test data check against SCED''s pre-test: largest difference %.3g\n', d);
        end
    end
    for m = 1:M, pre.(['ver_' methods{m}]) = ver.(methods{m}); end
    pre.methods = methods;
    pre = catstruct(pre, design);
    save(fpre, '-struct', 'pre', '-v7');
end

rules = cell(1, M);  tabs = cell(1, M);
for m = 1:M
    R = tuning_grid(methods{m});
    [rules{m}, tabs{m}] = tuned_choice(R, pre.(['FP_' methods{m}]), pre.(['FN_' methods{m}]));
    fprintf('cell %d: %-6s rule chosen on %d pre-test data sets: %s (pre-test Pcorr %.1f%%)%s\n', ...
            id, methods{m}, rules{m}.N, rules{m}.label, rules{m}.Pcorr, ...
            repmat(' [own rule]', 1, double(rules{m}.default)));
end

fit = redo;
for m = 1:M
    fit(m) = fit(m) || exist(fullfile(tdir, sprintf('%s_%s_tuned.mat', methods{m}, c.tag)), 'file') ~= 2;
end
if ~any(fit), fit(:) = true; end
fprintf('tuned fits, cell %d: %s\n', id, strjoin(methods(fit), ' '));
Bt = zeros(p, N, M);  ft = zeros(M, N);  cr = zeros(1, N);
t_all = tic;
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    for m = find(fit)
        t = tic;
        Bt(:, r, m) = cmp_rule_fit(Z, F, methods{m}, rules{m}.value, rules{m}.c, sann, r);
        ft(m, r) = toc(t);
    end
    if mod(r, 20) == 0 || r == N
        fprintf('replication %d / %d  (%.1f s so far)\n', r, N, toc(t_all));
    end
end

res = struct('methods', {methods}, 'tag', c.tag, 'cell', id, 'Pcorr', nan(1, M), ...
             'check_main', nan(1, M));
for m = find(fit)
    u = rules{m};  T = tabs{m};
    check_main = NaN;
    if u.default && ~isempty(main_dir)
        g = fullfile(main_dir, [methods{m} '_' c.tag '_arrays.mat']);
        if exist(g, 'file') == 2
            s = load(g, 'beta_hat');
            mm = min(N, size(s.beta_hat, 2));
            D = Bt(:, 1:mm, m) - s.beta_hat(:, 1:mm);
            check_main = max(abs(D(:)));
        end
    end
    nz = Bt(:, :, m) ~= 0;
    res.Pcorr(m) = 100 * mean(all(nz(act, :), 1) & ~any(nz(inact, :), 1));
    res.check_main(m) = check_main;
    a = struct('method', methods{m}, 'beta_hat', Bt(:, :, m), 'fit_time', ft(m, :), ...
               'censoring_rate', cr, 'rule_value', u.value, 'rule_xi', u.xi, ...
               'rule_label', u.label, 'rule_default', u.default, 'rule_pre_Pcorr', u.Pcorr, ...
               'rule_pre_FP', u.FP, 'rule_pre_FN', u.FN, 'pre_N', u.N, ...
               'pre_value', [T.value], 'pre_xi', [T.xi], 'pre_label', {{T.label}}, ...
               'pre_Pcorr', [T.Pcorr], 'pre_FP', [T.FP], 'pre_FN', [T.FN], 'N', N, ...
               'check_main', check_main);
    a = catstruct(a, design);
    save(fullfile(tdir, sprintf('%s_%s_tuned.mat', methods{m}, c.tag)), '-struct', 'a', '-v7');
end
lab = arrayfun(@(m) sprintf('%s %.1f', methods{m}, res.Pcorr(m)), find(fit), 'UniformOutput', false);
fprintf('tuned rules, Pcorr (%%): %s (%.1f s)\n', strjoin(lab, ', '), toc(t_all));
chk = res.check_main(~isnan(res.check_main));
if ~isempty(chk)
    fprintf('own rule chosen for %d method(s); largest difference from Tables 1-2: %.3g\n', ...
            numel(chk), max(chk));
end
end

function a = catstruct(a, b)
% the fields of b added to a
f = fieldnames(b);
for k = 1:numel(f), a.(f{k}) = b.(f{k}); end
end
