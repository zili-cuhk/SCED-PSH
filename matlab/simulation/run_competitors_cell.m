function res = run_competitors_cell(id, methods, N, out_dir, sced_dir, design, subs)
%RUN_COMPETITORS_CELL  The competing methods on the data sets of cell id.
%
%   res = RUN_COMPETITORS_CELL(id)
%   res = RUN_COMPETITORS_CELL(id, methods, N, out_dir, sced_dir, design, subs)
%     methods    'lasso', 'alasso', 'scad', 'mcp', 'selo', 'mic', 'gselo', 'lselo' (default all)
%     sced_dir   folder of SCED's results, to check that the data sets are the same
%     design     'psh' (default) or 'csh'
%     subs       substreams of the replications (default 1:N)
all_methods = {'lasso', 'alasso', 'scad', 'mcp', 'selo', 'mic', 'gselo', 'lselo'};
if nargin < 2 || isempty(methods), methods = all_methods; end
if ischar(methods) || isstring(methods), methods = cellstr(methods); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 5, sced_dir = ''; end
if nargin < 6 || isempty(design), design = 'psh'; end
if nargin < 7 || isempty(subs)
    subs = 1:N;
    keep_subs = false;
else
    subs = subs(:)';
    N = numel(subs);
    keep_subs = true;
end
methods = lower(methods(:)');
bad = setdiff(methods, all_methods);
if ~isempty(bad), error('run_competitors_cell: unknown method(s): %s', strjoin(bad, ', ')); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
if ~any(strcmp(c.schedule, {'full', 'block'}))
    error('run_competitors_cell: cell %d is not a simulation cell (Tables 1-2).', id);
end
n = c.n;  p = c.p;
if strcmp(c.signal, 'weak'), amp = 0.5; else, amp = 1.0; end
Beta = amp * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
cfg = sced_default_cfg();
cfg.model = design;
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = calibrate_tau(Beta, Beta2, cfg.model, cfg.p0, Sigma, c.cr, 2e5, id + 1e6);
truth = pseudo_true(Beta, Beta2, cfg.model, cfg.p0, Sigma, tau, 2e5, id + 2e6);
act = find(Beta ~= 0);
inact = setdiff((1:p)', act);
fprintf('cell %d (%s): %s, methods %s, N = %d\n', id, design, c.tag, strjoin(methods, ' '), N);

M = numel(methods);
B = zeros(p, N, M);  Be = zeros(p, N, M);
lam = nan(M, N);  ftime = zeros(M, N);  cr = zeros(1, N);
extra = cell(M, N);
Bcrit = zeros(p, N, 3);
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
sann = RandStream('mrg32k3a', 'Seed', id + 1e6);
t_all = tic;
for r = 1:N
    stream.Substream = subs(r);
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    for m = 1:M
        t = tic;
        switch methods{m}
            case {'lasso', 'scad', 'mcp', 'selo'}
                o = cmp_fit(Z, F, methods{m});
                extra{m, r} = struct('k', o.k, 'k_ebic', o.k_ebic, 'path_len', numel(o.path.lambda), ...
                                     'iter', sum(o.path.iter));
            case 'alasso'
                b0 = [];
                if p < F.n1
                    b0 = psh_newton(Z, F);
                    if any(~isfinite(b0)) || max(abs(b0)) > 20, b0 = []; end
                end
                init = 'mple';
                if isempty(b0)
                    init = 'lasso';
                    ol = cmp_fit(Z, F, 'lasso');
                    b0 = ol.beta;
                end
                o = cmp_fit(Z, F, 'alasso', b0);
                extra{m, r} = struct('k', o.k, 'k_ebic', o.k_ebic, 'path_len', numel(o.path.lambda), ...
                                     'iter', sum(o.path.iter), 'init', init);
            case 'gselo'
                if strcmp(c.schedule, 'block')
                    o = cmp_fit(Z, F, 'gselo');
                    extra{m, r} = struct('k', o.k, 'k_ebic', o.k_ebic, ...
                                         'path_len', numel(o.path.lambda), 'iter', sum(o.path.iter));
                else
                    [b0, used] = sced_init(Z, F, 'auto', cfg.init_ratio);
                    o = cmp_gselo(Z, F, b0);
                    extra{m, r} = struct('k', o.k, 'k_ebic', o.k_ebic, 'iter', sum(o.path.iter), ...
                                         'all_converged', all(o.path.converged), 'init_used', used);
                end
            case 'lselo'
                [b0, used] = sced_init(Z, F, 'auto', cfg.init_ratio);
                o = cmp_lselo(Z, F, b0);
                extra{m, r} = struct('k', o.k, 'k_ebic', o.k_ebic, 'iter', sum(o.path.iter), ...
                                     'all_converged', all(o.path.converged), 'init_used', used);
                dfl = sum(o.path.beta ~= 0, 1);
                hl = o.path.bic - dfl * log(n) / n;
                vc = [o.path.bic; hl + dfl * log(n) / (2 * n); ...
                      hl + dfl * (log(n) + 2 * log(p)) / (2 * n)];
                for q = 1:3
                    Bcrit(:, r, q) = o.path.beta(:, find(vc(q, :) == min(vc(q, :)), 1, 'last'));
                end
            case 'mic'
                sann.Substream = subs(r);
                o = cmp_mic(Z, F, sann);
                extra{m, r} = struct('obj', o.obj, 'obj_start', o.obj_start, 'iter', o.iter, ...
                                     'start', o.start);
        end
        ftime(m, r) = toc(t);
        B(:, r, m) = o.beta;
        Be(:, r, m) = o.beta_ebic;
        lam(m, r) = o.lambda;
    end
    if mod(r, 10) == 0 || r == N
        fprintf('replication %d / %d  (%.1f s so far)\n', r, N, toc(t_all));
    end
end

data_check = NaN;
if ~isempty(sced_dir)
    fr = fullfile(sced_dir, [c.tag '_arrays.mat']);
    ref = [];
    if exist(fr, 'file')
        try
            ref = load(fr, 'censoring_rate', 'tau');
        catch
            ref = [];
        end
    end
    if ~isempty(ref) && numel(ref.censoring_rate) >= N
        data_check = max(abs(cr(:) - reshape(ref.censoring_rate(1:N), [], 1)));
        data_check = max(data_check, abs(tau - ref.tau));
        if data_check == 0
            fprintf('data check: identical to the SCED run (censoring rates and tau)\n');
        else
            warning('run_competitors_cell:data', 'data differ from the SCED run (max diff %.3g)', data_check);
        end
    else
        fprintf('data check: SCED results for this cell not available yet\n');
    end
end

res = struct('methods', {methods}, 'tag', c.tag, 'cell', id, 'table', []);
rows = cell(M, 1);
for m = 1:M
    Bm = B(:, :, m);
    nz = Bm ~= 0;
    correct = all(nz(act, :), 1) & ~any(nz(inact, :), 1);
    d = Bm - truth;
    mse = sum(d .* (Sigma * d), 1);
    rows{m} = {upper(methods{m}), mean(correct), mean(mse), mean(sum(nz(inact, :), 1)), ...
               mean(sum(~nz(act, :), 1)), mean(sum(nz, 1)), median(ftime(m, :)), mean(ftime(m, :))};
    a = struct('method', upper(methods{m}), 'cell', id, 'tag', c.tag, 'n', n, 'p', p, 'rho', c.rho, ...
               'target_cr', c.cr, 'signal', c.signal, 'Beta', Beta, 'truth', truth, 'tau', tau, ...
               'beta_hat', Bm, 'beta_ebic', Be(:, :, m), 'lambda', lam(m, :), ...
               'fit_time', ftime(m, :), 'censoring_rate', cr, 'data_check', data_check, 'N', N, ...
               'model', design);
    a.extra = extra(m, :);
    if keep_subs, a.substreams = subs; end
    if strcmp(methods{m}, 'lselo')
        a.crit = {'ic9', 'bic', 'ebic'};
        a.beta_crit = Bcrit;
    end
    save(fullfile(out_dir, sprintf('%s_%s_arrays.mat', upper(methods{m}), c.tag)), '-struct', 'a', '-v7');
end
T = cell2table(vertcat(rows{:}), 'VariableNames', {'Method', 'Pcorr', 'MSE', 'FP', 'FN', 'Size', ...
                                                   'MedianTime', 'MeanTime'});
disp(T);
res.table = T;
res.censoring_rate = cr;
res.fit_time = ftime;
res.data_check = data_check;
end
