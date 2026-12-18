function a = run_start_cell(id, out_dir, subs, design, verify)
%RUN_START_CELL  Initial values for SCED on the pilot data sets of cell id (StartStudy.m).
%
%   a = RUN_START_CELL(id)
%   a = RUN_START_CELL(id, out_dir, subs, design, verify)

if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 3 || isempty(subs), subs = 201:240; end
if nargin < 4 || isempty(design), design = 'csh'; end
if nargin < 5 || isempty(verify), verify = 'first'; end
c = paper_cells(id);
if ~strcmp(c.schedule, 'block')
    error('run_start_cell:cell', 'The study of initial values uses cells 1-12.');
end
fprintf('start study, cell %d: %s, %s data, substreams %d-%d\n', id, c.tag, design, ...
        min(subs), max(subs));
def = sced_default_cfg();
n = c.n;
p = c.p;
if strcmpi(c.signal, 'weak'), amp = 0.5; else, amp = 1.0; end
Beta = amp * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
Beta2 = def.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = calibrate_tau(Beta, Beta2, design, def.p0, Sigma, c.cr, 2e5, id + 1e6);
act = find(Beta ~= 0);

names = {'rl_bic', 'rl_ebic1', 'rl_max', 'lasso_u', 'lasso_u2', 'ridge_s', 'ridge_l', 'marg'};
K = numel(names);
N = numel(subs);
B = zeros(p, N, K);
nsel = zeros(N, K);  fn = zeros(N, K);  fp = zeros(N, K);  ok = false(N, K);
rank_sig = nan(N, numel(act), 3);
lasso_size = nan(N, 2);
used = zeros(1, N);  n1 = zeros(1, N);  smaxv = zeros(1, N);  mu_u = nan(1, N);
same_init = nan(1, N);  cr = zeros(1, N);  secs = zeros(1, N);

stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
for r = 1:N
    stream.Substream = subs(r);
    tr = tic;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, design, def.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    n1(r) = F.n1;
    smax = max(1, floor(F.n1 / 3));
    smaxv(r) = smax;
    if p <= def.init_ratio * F.n1
        [~, used(r)] = sced_init(Z, F, 'auto', def.init_ratio);
    else
        used(r) = 2;
    end

    P = psh_lasso_path(Z, F, smax);
    [~, kb] = min(P.bic);
    [~, ke] = min(P.ebic1);
    km = find(P.nS <= smax, 1, 'last');
    if strcmp(verify, 'all') || (strcmp(verify, 'first') && r == 1)
        b0 = psh_lasso(Z, F);
        same_init(r) = max(abs(b0 - P.refit(:, kb)));
    end
    S = cell(1, K);
    b = cell(1, K);
    kk = [kb, ke, km];
    for j = 1:3
        S{j} = find(P.beta(:, kk(j)) ~= 0);
        b{j} = P.refit(:, kk(j));
    end

    [~, g0, H0] = fg_hess(zeros(p, 1), Z, F);
    h = median(diag(H0));
    mu_u(r) = 2 * sqrt(h * log(2 * p) / n);
    mut = mu_u(r) * [1, 0.5];
    for j = 1:2
        k = find(P.mus >= mut(j), 1, 'last');
        if isempty(k)
            bl = zeros(p, 1);
        else
            bl = psh_lasso_steps(Z, F, mut(j), P.beta(:, k), P.t(k), 1e-10, 3000);
        end
        Sj = find(bl ~= 0);
        lasso_size(r, j) = numel(Sj);
        if numel(Sj) > smax
            [~, o] = sort(abs(bl), 'descend');
            Sj = sort(o(1:smax));
        end
        S{3 + j} = Sj;
        b{3 + j} = refit_on(Z, F, Sj);
    end

    sc = {-(H0 + 0.01 * h * eye(p)) \ g0, -(H0 + h * eye(p)) \ g0, ...
          abs(g0) ./ sqrt(max(diag(H0), realmin))};
    for j = 1:3
        [~, o] = sort(abs(sc{j}), 'descend');
        rk = zeros(p, 1);
        rk(o) = (1:p)';
        rank_sig(r, :, j) = rk(act)';
        Sj = sort(o(1:smax));
        S{5 + j} = Sj;
        b{5 + j} = refit_on(Z, F, Sj);
    end

    for j = 1:K
        B(:, r, j) = b{j};
        nsel(r, j) = numel(S{j});
        fn(r, j) = numel(setdiff(act, S{j}));
        fp(r, j) = numel(setdiff(S{j}, act));
        ok(r, j) = all(isfinite(b{j}));
    end
    secs(r) = toc(tr);
    if r == 1 || mod(r, 10) == 0
        fprintf('  data set %d of %d: %.1f s; active covariates missed: %s\n', r, N, secs(r), ...
                mat2str(fn(r, :)));
    end
end

a = struct('names', {names}, 'B', B, 'nsel', nsel, 'fn', fn, 'fp', fp, 'ok', ok, ...
           'contains', fn == 0, 'rank_sig', rank_sig, 'lasso_size', lasso_size, 'used', used, ...
           'n1', n1, 'smax', smaxv, 'mu_u', mu_u, 'same_init', same_init, ...
           'censoring_rate', cr, 'secs', secs, 'act', act, 'substreams', subs, ...
           'design', design, 'cell', id, 'n', n, 'p', p, 'rho', c.rho, 'target_cr', c.cr, ...
           'case_', c.case_, 'signal', c.signal, 'tag', c.tag);
sdir = fullfile(out_dir, 'start_study');
if ~exist(sdir, 'dir'), mkdir(sdir); end
save(fullfile(sdir, sprintf('%s_%s_starts.mat', c.tag, design)), '-struct', 'a', '-v7');
end

function b = refit_on(Z, F, S)
b = zeros(size(Z, 2), 1);
if ~isempty(S)
    b(S) = psh_newton(Z(:, S), F);
end
end
