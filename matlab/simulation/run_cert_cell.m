function res = run_cert_cell(id, out_dir, N, fit_dir, kkt_dir)
%RUN_CERT_CELL  Explicit ranges of gamma and kappa (Proposition 5) for the true active set in
%   cell id.
%
%   res = RUN_CERT_CELL(id, out_dir, N, fit_dir)
%   res = RUN_CERT_CELL(id, out_dir, N, fit_dir, kkt_dir)
if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results', 'psh', 'cert'); end
if nargin < 3 || isempty(N), N = 200; end
if nargin < 4 || isempty(fit_dir), fit_dir = fullfile(pwd, 'results', 'psh'); end
if nargin < 5 || isempty(kkt_dir), kkt_dir = fullfile(fit_dir, 'kkt'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

c = paper_cells(id);
if strcmp(c.schedule, 'paths')
    error('run_cert_cell:cell', 'cells 45-46 are the paths of Figures 4 and 5');
end
f = fullfile(fit_dir, [c.tag '_arrays.mat']);
if exist(f, 'file') ~= 2
    error('run_cert_cell:noFit', 'the SCED results of cell %d (%s) are missing', id, f);
end
a = load(f);
n = c.n;  p = c.p;
N = min(N, size(a.beta_hat, 2));
fk = fullfile(kkt_dir, [c.tag '_kkt.mat']);
have_kkt = exist(fk, 'file') == 2;
if have_kkt
    d = load(fk);
    N = min(N, d.N);
    kkt_alphas = d.alphas;
else
    kkt_alphas = [0.05 0.2];
end
na = numel(kkt_alphas);
cfg = sced_default_cfg();
Beta = a.Beta;
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = a.tau;
act = sort(a.act(:));
[gams, kaps] = sced_rule_union(cfg, a.init_used(1:N));
ng = numel(gams);
nk = numel(kaps);
fprintf('cell %d (psh): %s, explicit ranges of gamma and kappa, N = %d\n', id, c.tag, N);

lam = nan(1, N);  D = nan(1, N);  T = nan(1, N);  cc = nan(1, N);  h = nan(1, N);  K = nan(1, N);
gbar = nan(1, N);
r_ = nan(N, ng);  rho = nan(N, ng);  klo = nan(N, ng);  khi = nan(N, ng);  khi_curv = nan(N, ng);
cert_grid = false(ng, nk, N);
inrule = false(ng, nk, N);
for r = 1:N
    R = sced_rule(cfg, a.init_used(r));
    inrule(:, :, r) = ismembertol(gams(:), R.gamma_grid, 1e-9) & ismembertol(kaps(:)', R.kappa_grid, 1e-9);
end
def_gamma = nan(1, N);  def_kappa = nan(1, N);  def_cert = false(1, N);  def_exact = false(1, N);
kkt_gamma = nan(N, na);  kkt_kappa = nan(N, na);  kkt_cert = false(N, na);  kkt_exact = false(N, na);
cr = zeros(1, N);
stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, 'psh', cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);
    lam(r) = log(max(F.n0, 2));
    o = sced_certify(Z, F, act, lam(r), gams, struct('tstar', cfg.t0));
    D(r) = o.D;  T(r) = o.T;  cc(r) = o.c;  h(r) = o.h;  K(r) = o.K;  gbar(r) = o.gbar;
    r_(r, :) = o.r;  rho(r, :) = o.rho;  klo(r, :) = o.klo;  khi(r, :) = o.khi;
    khi_curv(r, :) = o.khi_curv;
    for ig = 1:ng
        cert_grid(ig, :, r) = kaps > o.klo(ig) & kaps < o.khi(ig);
    end
    def_gamma(r) = a.gamma(r);
    def_kappa(r) = a.kappa(r);
    ig = find(abs(gams - a.gamma(r)) <= 1e-9 * gams, 1);
    if ~isempty(ig)
        def_cert(r) = a.kappa(r) > o.klo(ig) && a.kappa(r) < o.khi(ig);
    end
    def_exact(r) = isequal(find(a.beta_hat(:, r) ~= 0), act);
    if have_kkt
        for ia = 1:na
            kkt_gamma(r, ia) = d.kkt_gamma(r, ia);
            kkt_kappa(r, ia) = d.kkt_kappa(r, ia);
            if ~d.kkt_fitok(r, ia), continue; end
            ig = find(abs(gams - d.kkt_gamma(r, ia)) <= 1e-9 * gams, 1);
            if ~isempty(ig)
                kkt_cert(r, ia) = d.kkt_kappa(r, ia) > o.klo(ig) && d.kkt_kappa(r, ia) < o.khi_curv(ig);
            end
            kkt_exact(r, ia) = isequal(find(d.beta_kkt(:, r, ia) ~= 0), act);
        end
    end
    if mod(r, 50) == 0
        fprintf('replication %d / %d\n', r, N);
    end
end
check_cr = max(abs(cr(:) - reshape(a.censoring_rate(1:N), [], 1)));
fprintf('check: censoring rates against the default fits %.3g\n', check_cr);

res = struct('gams', gams, 'kaps', kaps, 'lam', lam, 'D', D, 'T', T, 'c', cc, 'h', h, 'K', K, ...
             'gbar', gbar, 'r', r_, 'rho', rho, 'klo', klo, 'khi', khi, 'khi_curv', khi_curv, ...
             'cert_grid', cert_grid, 'inrule', inrule, 'def_gamma', def_gamma, 'def_kappa', def_kappa, ...
             'def_cert', def_cert, 'def_exact', def_exact, 'kkt_alphas', kkt_alphas, ...
             'kkt_gamma', kkt_gamma, 'kkt_kappa', kkt_kappa, 'kkt_cert', kkt_cert, ...
             'kkt_exact', kkt_exact, 'have_kkt', have_kkt, 'Beta', Beta, 'act', act, 'tau', tau, ...
             'n', n, 'p', p, 'rho_x', c.rho, 'target_cr', c.cr, 'signal', c.signal, 'case_', c.case_, ...
             'cell', id, 'tag', c.tag, 'model', 'psh', 'schedule', c.schedule, ...
             'censoring_rate', cr, 'check_cr', check_cr, 'N', N);
save(fullfile(out_dir, [c.tag '_cert.mat']), '-struct', 'res', '-v7');
end
