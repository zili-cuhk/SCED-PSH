function res = run_crit_cell(id, out_dir, N, main_dir)
%RUN_CRIT_CELL  SCED and the competing methods with a tuning parameter, each tuned on its own
%   path by three common criteria (Supplementary Section S3.8, Table S12), in cell id of
%   PAPER_CELLS (cells 13-44, data from the PSH model: the same data sets, initial values and
%   paths as RUN_SCED_CELL and RUN_COMPETITORS_CELL).
%
%   res = RUN_CRIT_CELL(id)                          200 replications, results in ./results/psh/crit
%   res = RUN_CRIT_CELL(id, out_dir, N, main_dir)    main_dir: folder with the runs with the own
%                                                    rules (SCED: default rule; others: Tables 1-2)
%                                                    (<tag>_arrays.mat, <METHOD>_<tag>_arrays.mat),
%                                                    used to check that each method's own rule
%                                                    reproduces them ('' = no check)
%
%   The criteria, all on the scale of eq. (9) of the paper, with loss = l(beta) = -2 l_n(beta)/n
%   and df the number of nonzero coefficients:
%     'ic9'   loss/2 + df log(n)/n                    eq. (9): the rule of the competing methods
%     'bic'   loss/2 + df log(n)/(2n)                 the BIC (eq. 10 with xi = 0), halved
%     'ebic'  loss/2 + df {log(n) + 2 log(p)}/(2n)    the EBIC with xi = 1 (eq. 10), halved: SCED's rule
%   SCED: its 20 fits on the candidate set (SCED_TUNE, abandoned fits excluded); SELO, SCAD, MCP,
%   ALASSO and LASSO: their lambda paths (CMP_FIT, first minimum as in CMP_FIT); GSELO: its theta
%   path (CMP_GSELO, last minimum as in CMP_GSELO).  MIC has no tuning parameter and is left out.
%
%   Saved: out_dir/<tag>_crit.mat with methods (1 x 7 cellstr), crit (1 x 3 cellstr),
%   beta (p x N x 7 x 3), the design (Beta, truth, act, tau, n, p, rho, target_cr, signal, case_,
%   cell, tag, model), censoring_rate and check_main (7 x 1: the largest absolute difference
%   between the estimates of each method's own rule and those of its run with that rule (SCED:
%   the default rule, RUN_SCED_CELL; the others: Tables 1-2); NaN = not checked).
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
cr = zeros(1, N);
fitopt = struct('blocks', {{(1:p)'}}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                'maxit', cfg.maxit);

stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
t_all = tic;
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);

    % SCED: the fits on the candidate set from the initial value of the paper (as SCED_SIM)
    b0 = sced_init(Z, F, cfg.init, cfg.init_ratio);
    fitopt.df_max = max(10, floor(F.n1 / 2));
    [~, tpath] = sced_tune(Z, F, b0, cfg.gamma_grid, cfg.kappa_grid, [], fitopt, cfg.ebic_xi);
    for q = 1:3
        bi = 0;  vbest = inf;
        for k = 1:numel(tpath)
            if ~isfinite(tpath(k).ic), continue; end                 % abandoned (dense) fit
            switch crit{q}
                case 'ic9',  v = sced_ic(tpath(k).loss, tpath(k).df, n, p);
                case 'bic',  v = sced_ebic(tpath(k).loss, tpath(k).df, n, p, 0);
                case 'ebic', v = tpath(k).ic;                        % SCED_TUNE: EBIC, xi = 1
            end
            if v < vbest - 1e-12, vbest = v; bi = k; end
        end
        if bi > 0, Bc(:, r, 1, q) = tpath(bi).beta; else, Bc(:, r, 1, q) = b0; end
    end

    % GSELO: its theta path from SCED's initial value (as RUN_COMPETITORS_CELL)
    og = cmp_gselo(Z, F, sced_init(Z, F, 'auto', cfg.init_ratio));
    dfg = sum(og.path.beta ~= 0, 1);
    hl = og.path.bic - dfg * log(n) / n;                              % loss/2 along the path
    for q = 1:3
        if strcmp(crit{q}, 'ic9'), v = og.path.bic; else, v = crit_value(crit{q}, hl, dfg, n, p); end
        k = find(v == min(v), 1, 'last');
        Bc(:, r, 2, q) = og.path.beta(:, k);
    end

    % SELO, SCAD, MCP, ALASSO, LASSO: lambda paths (CMP_FIT; ALASSO as RUN_COMPETITORS_CELL)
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
        if isempty(P.lambda), continue; end                           % no fit: all zero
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

% each method's own rule against its run with that rule (SCED: default rule; others: Tables 1-2)
own = [3, 1, 1, 1, 1, 1, 1];                    % SCED: EBIC; the others: eq. (9)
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
        D = Bc(:, 1:mm, m, own(m)) - s.beta_hat(:, 1:mm);
        check_main(m) = max(abs(D(:)));
    end
    lab = cellfun(@(a, b) sprintf('%s %.3g', a, b), methods, num2cell(check_main'), ...
                  'UniformOutput', false);
    fprintf('own rule vs the run with the own rule, largest difference: %s\n', strjoin(lab, ', '));
end

res = struct('methods', {methods}, 'crit', {crit}, 'beta', Bc, 'Beta', Beta, 'truth', truth, ...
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
