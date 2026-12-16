function out = run_paths_cell(n, p, rho, cr, signal, N, seed, out_dir, tag, design)
%RUN_PATHS_CELL  Coefficient paths over gamma and over kappa (Figures 4 and 5).
%
%   out = RUN_PATHS_CELL(n, p, rho, cr, signal, N, seed, out_dir, tag)
%   out = RUN_PATHS_CELL(..., design)   design 'psh' (default) or 'csh' of GEN_CR_DATA
%   Replication r generates its data exactly as SCED_SIM does with the same seed (substream r
%   of an 'mrg32k3a' stream; the design of PAPER_CELLS), takes the same initial
%   value and selects (gamma, kappa) on the candidate set of SCED_DEFAULT_CFG by the EBIC of
%   eq. (10) with xi = 1.
%   SCED is then refitted from that initial value over gamma from 1e-4 to 0.01 (41 log-spaced
%   values, 20 per decade; the candidate set has gamma from 5.0e-4 to 4.57e-3) with kappa held at
%   its selected value (Figure 4), and over kappa = 0.001, 0.002, ..., 0.1 with gamma held at its
%   selected value (Figure 5; the candidate set has kappa up to 0.07).
%   Saved as <tag>_paths.mat in out_dir.

cfg = sced_default_cfg();
if nargin >= 10 && ~isempty(design), cfg.model = design; end
switch lower(signal)
    case 'weak',   amp = 0.5;
    case 'strong', amp = 1.0;
    otherwise, error('signal must be ''weak'' or ''strong''.');
end
Beta = amp * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = rho .^ abs(ix - ix');
Rchol = chol(Sigma);
tau = calibrate_tau(Beta, Beta2, cfg.model, cfg.p0, Sigma, cr, 2e5, seed + 1e6);
truth = pseudo_true(Beta, Beta2, cfg.model, cfg.p0, Sigma, tau, 2e5, seed + 2e6);
gamma_path = logspace(-4, -2, 41);                % 1e-4 to 0.01, log-spaced
kappa_path = (1:100) / 1000;                       % 0.001 to 0.1
fitopt = struct('blocks', {{(1:p)'}}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                'maxit', cfg.maxit);

Pg = zeros(p, numel(gamma_path), N);
Pk = zeros(p, numel(kappa_path), N);
ghat = nan(1, N); khat = nan(1, N); Bsel = zeros(p, N); cens = zeros(1, N);

stream = RandStream('mrg32k3a', 'Seed', seed);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>
for r = 1:N
    stream.Substream = r;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cens(r) = 1 - mean(Delta);
    b0 = sced_init(Z, F, cfg.init, cfg.init_ratio);
    fitopt.df_max = max(10, floor(F.n1 / 2));
    best = sced_tune(Z, F, b0, cfg.gamma_grid, cfg.kappa_grid, [], fitopt, cfg.ebic_xi);
    ghat(r) = best.gamma;  khat(r) = best.kappa;  Bsel(:, r) = best.beta;
    for k = 1:numel(gamma_path)
        Pg(:, k, r) = sced_fit(Z, F, b0, best.lam, best.kappa, gamma_path(k) ^ (-2), fitopt);
    end
    for k = 1:numel(kappa_path)
        Pk(:, k, r) = sced_fit(Z, F, b0, best.lam, kappa_path(k), best.theta, fitopt);
    end
    if mod(r, 10) == 0, fprintf('replication %d / %d\n', r, N); end
end
out = struct('n', n, 'p', p, 'rho', rho, 'target_cr', cr, 'signal', signal, 'Beta', Beta, ...
             'truth', truth, 'tau', tau, 'seed', seed, 'gamma_path', gamma_path, ...
             'kappa_path', kappa_path, 'path_gamma', Pg, 'path_kappa', Pk, 'gamma_hat', ghat, ...
             'kappa_hat', khat, 'beta_selected', Bsel, 'censoring_rate', cens, 'model', cfg.model);
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
save(fullfile(out_dir, [tag '_paths.mat']), '-struct', 'out', '-v7');
end
