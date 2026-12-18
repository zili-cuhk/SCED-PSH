function res = run_crit_cell(id, out_dir, N, main_dir)
%RUN_CRIT_CELL  SCED and the competing methods tuned by three common criteria in cell id
%   (Table S12).
%
%   res = RUN_CRIT_CELL(id)
%   res = RUN_CRIT_CELL(id, out_dir, N, main_dir)
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'crit'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4, main_dir = ''; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
if ~strcmp(c.schedule, 'full')
    error('run_crit_cell:cell', 'cell %d is not a setting of Tables 1-2.', id);
end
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
fprintf('cell %d (psh): %s, common criteria, N = %d\n', id, c.tag, N);

methods = {'SCED', 'GSELO', 'SELO', 'SCAD', 'MCP', 'ALASSO', 'LASSO'};
crit = {'ic9', 'bic', 'ebic'};
M = numel(methods);
Bc = zeros(p, N, M, 3);
Bdef = zeros(p, N);
cr = zeros(1, N);
fitopt = struct('blocks', {{(1:p)'}}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                'maxit', cfg.maxit);

stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
t_all = tic;
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);

    b0 = sced_init(Z, F, cfg.init, cfg.init_ratio);
    fitopt.df_max = max(10, floor(F.n1 / 2));
    [~, tpath] = sced_tune(Z, F, b0, cfg.gamma_grid, cfg.kappa_grid, [], fitopt, cfg.ebic_xi);
    for q = 1:4
        bi = 0;  vbest = inf;
        for k = 1:numel(tpath)
            if ~isfinite(tpath(k).ic), continue; end
            if q == 4
                v = sced_ebic(tpath(k).loss, tpath(k).df, n, p, cfg.ebic_xi);
            else
                switch crit{q}
                    case 'ic9',  v = sced_ic(tpath(k).loss, tpath(k).df, n, p);
                    case 'bic',  v = sced_ebic(tpath(k).loss, tpath(k).df, n, p, 0);
                    case 'ebic', v = sced_ebic(tpath(k).loss, tpath(k).df, n, p, 1);
                end
            end
            if v < vbest - 1e-12, vbest = v; bi = k; end
        end
        if bi > 0, bq = tpath(bi).beta; else, bq = b0; end
        if q == 4, Bdef(:, r) = bq; else, Bc(:, r, 1, q) = bq; end
    end

    og = cmp_gselo(Z, F, sced_init(Z, F, 'auto', cfg.init_ratio));
    dfg = sum(og.path.beta ~= 0, 1);
    hl = og.path.bic - dfg * log(n) / n;
    for q = 1:3
        if strcmp(crit{q}, 'ic9'), v = og.path.bic; else, v = crit_value(crit{q}, hl, dfg, n, p); end
        k = find(v == min(v), 1, 'last');
        Bc(:, r, 2, q) = og.path.beta(:, k);
    end

    [~, ~, sd] = cmp_std(Z, 0);
    for m = 3:M
        if strcmp(methods{m}, 'ALASSO')
            bA = [];
            if p < F.n1
                bA = psh_newton(Z, F);
                if any(~isfinite(bA)) || max(abs(bA)) > 20, bA = []; end
            end
            if isempty(bA)
                ol = cmp_fit(Z, F, 'lasso');
                bA = ol.beta;
            end
            o = cmp_fit(Z, F, 'alasso', bA);
        else
            o = cmp_fit(Z, F, lower(methods{m}));
        end
        P = o.path;
        if isempty(P.lambda), continue; end
        hl = P.ic - P.df * log(n) / n;
        for q = 1:3
            if strcmp(crit{q}, 'ic9'), v = P.ic; else, v = crit_value(crit{q}, hl, P.df, n, p); end
            [~, k] = min(v);
            Bc(:, r, m, q) = P.beta(:, k) ./ sd;
        end
    end
    if mod(r, 20) == 0 || r == N
        fprintf('replication %d / %d  (%.1f s so far)\n', r, N, toc(t_all));
    end
end

own = [0, 1, 1, 1, 1, 1, 1];
check_main = nan(M, 1);
if ~isempty(main_dir)
    for m = 1:M
        if m == 1
            f = fullfile(main_dir, [c.tag '_arrays.mat']);
        else
            f = fullfile(main_dir, [methods{m} '_' c.tag '_arrays.mat']);
        end
        if exist(f, 'file') ~= 2, continue; end
        s = load(f, 'beta_hat');
        mm = min(N, size(s.beta_hat, 2));
        if m == 1
            D = Bdef(:, 1:mm) - s.beta_hat(:, 1:mm);
        else
            D = Bc(:, 1:mm, m, own(m)) - s.beta_hat(:, 1:mm);
        end
        check_main(m) = max(abs(D(:)));
    end
    lab = cellfun(@(a, b) sprintf('%s %.3g', a, b), methods, num2cell(check_main'), ...
                  'UniformOutput', false);
    fprintf('own rule vs the run with the own rule, largest difference: %s\n', strjoin(lab, ', '));
end

res = struct('methods', {methods}, 'crit', {crit}, 'beta', Bc, 'beta_sced_default', Bdef, ...
             'xi_default', cfg.ebic_xi, 'Beta', Beta, 'truth', truth, ...
             'act', act, 'tau', tau, 'n', n, 'p', p, 'rho', c.rho, 'target_cr', c.cr, ...
             'signal', c.signal, 'case_', c.case_, 'cell', id, 'tag', c.tag, 'model', 'psh', ...
             'censoring_rate', cr, 'check_main', check_main, 'N', N);
save(fullfile(out_dir, [c.tag '_crit.mat']), '-struct', 'res', '-v7');
end

function v = crit_value(name, hl, df, n, p)
% criterion on the scale of eq. (9); hl = loss/2 = -l_n/n
switch name
    case 'ic9',  v = hl + df * log(n) / n;
    case 'bic',  v = hl + df * log(n) / (2 * n);
    case 'ebic', v = hl + df * (log(n) + 2 * log(p)) / (2 * n);
    otherwise, error('run_crit_cell:crit', 'unknown criterion %s', name);
end
end
