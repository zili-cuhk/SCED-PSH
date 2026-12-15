function res = run_competitors_cell(id, methods, N, out_dir, sced_dir, design)
%RUN_COMPETITORS_CELL  Competing methods on the data sets of simulation cell ID of PAPER_CELLS.
%
%   res = RUN_COMPETITORS_CELL(id)                         all methods, 200 replications
%   res = RUN_COMPETITORS_CELL(id, methods, N, out_dir, sced_dir)
%     methods  : cellstr of 'lasso', 'alasso', 'scad', 'mcp', 'selo', 'mic', 'gselo', 'lselo'
%                (default: all)
%     N        : replications (default 200; quick checks use fewer)
%     out_dir  : folder for the results (default ./results)
%     sced_dir : folder with SCED's <tag>_arrays.mat (RUN_SCED_CELL); if given, the censoring
%                rates of the replications are compared with SCED's to confirm identical data
%     design   : data from the PSH model ('psh', default) or cause-specific hazards ('csh')
%
%   The data are generated exactly as in SCED_SIM for that cell: random stream 'mrg32k3a' with
%   seed = id, substream r for replication r, Z = randn(n, p) * chol(Sigma), then GEN_CR_DATA
%   (design 'psh' or 'csh') with the censoring limit from CALIBRATE_TAU (seed
%   id + 1e6).  Settings of Section 3.1 of the paper: SCAD a = 3.7, MCP gamma = 2.7, SELO
%   tau = 0.01, MIC a = n0; lambda (GSELO: theta; LSELO: mu) by the criterion (9), SCED_IC.
%   MIC's simulated annealing uses its own stream (seed id + 1e6, substream r), so it does not
%   disturb the data.
%   ALASSO starts from the PSH MPLE when p < n1 (and the MPLE is finite), otherwise from the
%   LASSO estimate (Huang, Ma and Zhang, 2008); its fitting time includes the initial estimate.
%   LASSO, SCAD, MCP and SELO are fitted along the same lambda path by the same coordinate descent
%   (CMP_FIT); GSELO by the authors' code (CMP_GSELO) from SCED's initial value (SCED_INIT), and
%   its time includes it, except in the larger-dimensional cells (1-12), where GSELO is fitted by
%   the same coordinate descent (CMP_FIT, theta = 2 log(2) / 0.01^2).  LSELO (Liu and Wang, 2026)
%   by the authors' code (CMP_LSELO) from SCED's initial value in every cell, its time including
%   the initial value.
%
%   Saved for every method M: <M>_<tag>_arrays.mat with beta_hat (p x N, BIC; MIC: its own rule),
%   beta_ebic (p x N, EBIC xi = 0.5 on the same path), lambda (GSELO: theta; LSELO: mu = gamma^-2),
%   fit_time, censoring_rate, and the design (Beta, truth, tau, n, p, rho, target_cr, signal, cell,
%   tag).  For LSELO also crit = {'ic9', 'bic', 'ebic'} and beta_crit (p x N x 3): the estimates
%   chosen on the same mu path by the three common criteria of RUN_CRIT_CELL (Table S12).
all_methods = {'lasso', 'alasso', 'scad', 'mcp', 'selo', 'mic', 'gselo', 'lselo'};
if nargin < 2 || isempty(methods), methods = all_methods; end
if ischar(methods) || isstring(methods), methods = cellstr(methods); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 5, sced_dir = ''; end
if nargin < 6 || isempty(design), design = 'psh'; end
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
Bcrit = zeros(p, N, 3);                     % LSELO: (9), BIC and EBIC (xi = 1) on its mu path
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
sann = RandStream('mrg32k3a', 'Seed', id + 1e6);
t_all = tic;
for r = 1:N
    stream.Substream = r;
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
                if strcmp(c.schedule, 'block')          % larger dimensions: coordinate descent
                    o = cmp_fit(Z, F, 'gselo');
                    extra{m, r} = struct('k', o.k, 'k_ebic', o.k_ebic, ...
                                         'path_len', numel(o.path.lambda), 'iter', sum(o.path.iter));
                else                                    % the authors' code
                    [b0, used] = sced_init(Z, F, 'auto', cfg.init_ratio);
                    o = cmp_gselo(Z, F, b0);
                    extra{m, r} = struct('k', o.k, 'k_ebic', o.k_ebic, 'iter', sum(o.path.iter), ...
                                         'all_converged', all(o.path.converged), 'init_used', used);
                end
            case 'lselo'                                % the authors' code, in every cell
                [b0, used] = sced_init(Z, F, 'auto', cfg.init_ratio);
                o = cmp_lselo(Z, F, b0);
                extra{m, r} = struct('k', o.k, 'k_ebic', o.k_ebic, 'iter', sum(o.path.iter), ...
                                     'all_converged', all(o.path.converged), 'init_used', used);
                % the three criteria of RUN_CRIT_CELL on the same path (last minimum, as CMP_LSELO)
                dfl = sum(o.path.beta ~= 0, 1);
                hl = o.path.bic - dfl * log(n) / n;                   % loss/2 = -l_n/n
                vc = [o.path.bic; hl + dfl * log(n) / (2 * n); ...
                      hl + dfl * (log(n) + 2 * log(p)) / (2 * n)];
                for q = 1:3
                    Bcrit(:, r, q) = o.path.beta(:, find(vc(q, :) == min(vc(q, :)), 1, 'last'));
                end
            case 'mic'
                sann.Substream = r;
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

% same data as SCED?
data_check = NaN;
if ~isempty(sced_dir)
    fr = fullfile(sced_dir, [c.tag '_arrays.mat']);
    ref = [];
    if exist(fr, 'file')
        try
            ref = load(fr, 'censoring_rate', 'tau');
        catch
            ref = [];                      % being written by another process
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
