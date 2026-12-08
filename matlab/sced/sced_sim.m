function out = sced_sim(cfg)
%SCED_SIM  Monte Carlo study of SCED for the proportional subdistribution hazards (PSH) model.
%
%   out = SCED_SIM(cfg)    fields missing from cfg take the values of SCED_DEFAULT_CFG.
%
%   Each replication: generate (Z, X, Delta, Iota) -> FG_PREPARE -> initial value from the SAME
%   data (SCED_INIT: PSH_NEWTON or PSH_LASSO) -> SCED_TUNE over the (gamma, kappa) grid with EBIC ->
%   Fine-Gray sandwich on the selected set -> oracle PSH fit on the true support (benchmark).
%   Replication r uses substream r of an 'mrg32k3a' stream seeded by cfg.seed (cfg.substreams:
%   other substreams), so replications are independent and every one can be re-run on its own.
%   No auxiliary data are used.  cfg.keep_path = true also returns the criterion value, loss, FP,
%   FN and size of every grid point (out.path_*; pilot study).
%
%   out.table_model : Pcorr, MSE = (b - b0)' Sigma (b - b0), FP, FN, Size (+ Monte Carlo s.e.);
%                     one extra row per value in cfg.ebic_xi_alt (same fits, EBIC with that xi)
%   out.table_coef  : BIAS, SE, ASE, CP (given selection), selection frequency, oracle columns
%   For model = 'csh' every accuracy measure is computed against the pseudo-true PSH value;
%   for model = 'psh' (the default) it is the true coefficient vector.

if nargin < 1, cfg = struct(); end
cfg = fill_defaults(cfg, sced_default_cfg());
n = cfg.n; p = cfg.p; N = cfg.N;
subs = cfg.substreams(:)';
if isempty(subs), subs = 1:N; end
N = numel(subs);

% ------------------------------------------------------------------ design
if isempty(cfg.Beta)
    switch lower(cfg.signal)
        case 'weak',   amp = 0.5;
        case 'strong', amp = 1.0;
        otherwise, error('cfg.signal must be ''weak'' or ''strong''.');
    end
    if p < 6, error('p must be at least 6 for the default coefficient vector.'); end
    Beta = amp * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
else
    Beta = cfg.Beta(:);
end
if numel(Beta) ~= p, error('numel(Beta) must equal p.'); end
Beta2 = cfg.beta2_sign * Beta;
ix = 1:p;
Sigma = cfg.rho .^ abs(ix - ix');
Rchol = chol(Sigma);

if isempty(cfg.tau)
    tau = calibrate_tau(Beta, Beta2, cfg.model, cfg.p0, Sigma, cfg.target_cr, 2e5, cfg.seed + 1e6);
else
    tau = cfg.tau;
end
truth = pseudo_true(Beta, Beta2, cfg.model, cfg.p0, Sigma, tau, 2e5, cfg.seed + 2e6);
act = find(Beta ~= 0);
inact = setdiff((1:p)', act);

if strcmpi(cfg.schedule, 'full')
    blocks = {(1:p)'};
else
    blocks = make_blocks(p, cfg.block_size);
end
fitopt = struct('blocks', {blocks}, 't0', cfg.t0, 'tol', cfg.tol, ...
                'kkt_tol', cfg.kkt_tol, 'maxit', cfg.maxit);

% ------------------------------------------------------------------ storage
B = zeros(p, N);  SE = nan(p, N);  Binit = zeros(p, N);
Bor = zeros(p, N);  SEor = nan(p, N);
gam = nan(1, N); kap = nan(1, N); iters = zeros(1, N); conv = false(1, N); kkt = nan(1, N);
cr = zeros(1, N); runtime = zeros(1, N); fit_time = zeros(1, N); init_used = zeros(1, N);
xalt = cfg.ebic_xi_alt(:)';
nalt = numel(xalt);
Balt = zeros(p, N, nalt);              % selections by the alternative criteria
G = numel(cfg.gamma_grid) * numel(cfg.kappa_grid);
if cfg.keep_path                       % every grid point: criterion, loss, FP, FN, size
    Pic = nan(G, N); Ploss = nan(G, N); Pfp = nan(G, N); Pfn = nan(G, N); Pdf = nan(G, N);
end

stream = RandStream('mrg32k3a', 'Seed', cfg.seed);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev)); %#ok<NASGU>

% ------------------------------------------------------------------ Monte Carlo
for r = 1:N
    stream.Substream = subs(r);
    tr = tic;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, cfg.model, cfg.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    cr(r) = 1 - mean(Delta);

    tf = tic;                         % fitting time: initial value + tuning over the grid
    [b0, init_used(r)] = sced_init(Z, F, cfg.init, cfg.init_ratio);
    Binit(:, r) = b0;

    fitopt.df_max = max(10, floor(F.n1 / 2));     % models larger than n1/2 are not considered
    if isempty(cfg.lambda), lam_r = log(max(F.n0, 2)); else, lam_r = cfg.lambda; end
    lam_r = cfg.lambda_mult * lam_r;              % C * log(n0); C = 1 in the paper
    [best, tpath] = sced_tune(Z, F, b0, cfg.gamma_grid, cfg.kappa_grid, lam_r, fitopt, cfg.ebic_xi);
    B(:, r) = best.beta;
    if cfg.keep_path
        for k = 1:numel(tpath)
            nzk = tpath(k).beta ~= 0;
            Pic(k, r) = tpath(k).ic;  Ploss(k, r) = tpath(k).loss;  Pdf(k, r) = tpath(k).df;
            Pfp(k, r) = sum(nzk(inact));  Pfn(k, r) = sum(~nzk(act));
        end
    end
    for a = 1:nalt                    % same rule as SCED_TUNE, other xi
        bi = 0; bic = inf;
        for k = 1:numel(tpath)
            if ~isfinite(tpath(k).ic), continue; end          % abandoned (dense) fit
            ica = sced_ebic(tpath(k).loss, tpath(k).df, n, p, xalt(a));
            if ica < bic - 1e-12, bic = ica; bi = k; end
        end
        if bi > 0, Balt(:, r, a) = tpath(bi).beta; else, Balt(:, r, a) = b0; end
    end
    fit_time(r) = toc(tf);
    gam(r) = best.gamma;  kap(r) = best.kappa;  iters(r) = best.iter;
    conv(r) = best.converged;  kkt(r) = best.kkt;

    S = find(best.beta ~= 0);
    if cfg.do_cov && ~isempty(S)
        V = fg_sandwich(Z(:, S), F, best.beta(S), best.lam, best.kappa, best.theta);
        SE(S, r) = sqrt(max(diag(V), 0));
    end
    if cfg.oracle
        bo = psh_newton(Z(:, act), F);
        Bor(act, r) = bo;
        Vo = fg_sandwich(Z(:, act), F, bo);
        SEor(act, r) = sqrt(max(diag(Vo), 0));
    end
    runtime(r) = toc(tr);
    if cfg.verbose && mod(r, cfg.print_every) == 0
        fprintf('replication %d / %d  (%.2f s each)\n', r, N, mean(runtime(1:r)));
    end
end

% ------------------------------------------------------------------ summaries
nz = (B ~= 0);
correct = all(nz(act, :), 1) & ~any(nz(inact, :), 1);
mse = sum((B - truth) .* (Sigma * (B - truth)), 1);
FP = sum(nz(inact, :), 1);
FN = sum(~nz(act, :), 1);
Size = sum(nz, 1);
mcse = @(x) std(double(x)) / sqrt(numel(x));

vn = {'Method', 'Pcorr', 'Pcorr_MCSE', 'MSE', 'MSE_MCSE', 'FP', 'FN', 'Size', ...
      'ConvRate', 'MaxKKT', 'MedianIter'};
T_model = table({sprintf('SCED, xi = %g', cfg.ebic_xi)}, mean(correct), mcse(correct), mean(mse), ...
                mcse(mse), mean(FP), mean(FN), mean(Size), mean(conv), max(kkt), median(iters), ...
                'VariableNames', vn);
for a = 1:nalt
    nza = (Balt(:, :, a) ~= 0);
    ca = all(nza(act, :), 1) & ~any(nza(inact, :), 1);
    Da = Balt(:, :, a) - truth;
    ma = sum(Da .* (Sigma * Da), 1);
    T_model = [T_model; table({sprintf('SCED, xi = %g', xalt(a))}, mean(ca), mcse(ca), mean(ma), ...
                              mcse(ma), mean(sum(nza(inact, :), 1)), mean(sum(~nza(act, :), 1)), ...
                              mean(sum(nza, 1)), NaN, NaN, NaN, 'VariableNames', vn)]; %#ok<AGROW>
end
if cfg.oracle
    mse_or = sum((Bor - truth) .* (Sigma * (Bor - truth)), 1);
    T_model = [T_model; table({'Oracle PSH'}, NaN, NaN, mean(mse_or), mcse(mse_or), NaN, NaN, ...
                              numel(act), NaN, NaN, NaN, 'VariableNames', vn)];
end

na = numel(act);
BIAS = zeros(na, 1); SEemp = zeros(na, 1); ASE = nan(na, 1); CPsel = nan(na, 1); Sel = zeros(na, 1);
oBIAS = nan(na, 1); oSE = nan(na, 1); oASE = nan(na, 1); oCP = nan(na, 1);
for k = 1:na
    j = act(k);
    sel = nz(j, :);
    BIAS(k) = mean(B(j, :)) - truth(j);
    SEemp(k) = std(B(j, :));
    Sel(k) = mean(sel);
    if cfg.do_cov && any(sel)
        s = SE(j, sel);  bj = B(j, sel);
        ASE(k) = mean(s, 'omitnan');
        CPsel(k) = mean(bj - 1.96 * s <= truth(j) & bj + 1.96 * s >= truth(j));
    end
    if cfg.oracle
        s = SEor(j, :);  bj = Bor(j, :);
        oBIAS(k) = mean(bj) - truth(j);  oSE(k) = std(bj);  oASE(k) = mean(s);
        oCP(k) = mean(bj - 1.96 * s <= truth(j) & bj + 1.96 * s >= truth(j));
    end
end
names = arrayfun(@(j) sprintf('beta_%d', j), act, 'UniformOutput', false);
T_coef = table(names, truth(act), BIAS, SEemp, ASE, CPsel, Sel, oBIAS, oSE, oASE, oCP, ...
    'VariableNames', {'Parameter', 'Target', 'BIAS', 'SE', 'ASE', 'CP_selected', 'SelFreq', ...
                      'Oracle_BIAS', 'Oracle_SE', 'Oracle_ASE', 'Oracle_CP'});

out = struct();
out.cfg = cfg;  out.Beta = Beta;  out.truth = truth;  out.tau = tau;  out.act = act;
out.beta_hat = B;  out.se = SE;  out.beta_init = Binit;  out.init_used = init_used;
out.beta_oracle = Bor;  out.se_oracle = SEor;
out.gamma = gam;  out.kappa = kap;  out.iter = iters;  out.converged = conv;  out.kkt = kkt;
out.censoring_rate = cr;  out.runtime = runtime;  out.fit_time = fit_time;
out.ebic_xi_alt = xalt;  out.beta_alt = Balt;  out.substreams = subs;
if cfg.keep_path                     % grid points in the order of SCED_TUNE (kappa outer, gamma inner)
    [gg, kk] = ndgrid(cfg.gamma_grid(:), cfg.kappa_grid(:));
    out.path_gamma = gg(:);  out.path_kappa = kk(:);
    out.path_ic = Pic;  out.path_loss = Ploss;  out.path_fp = Pfp;  out.path_fn = Pfn;  out.path_df = Pdf;
end
out.table_model = T_model;  out.table_coef = T_coef;

if cfg.verbose
    fprintf('\nmodel = %s, tau = %.4f, mean censoring rate = %.3f, %.2f s per replication\n', ...
            cfg.model, tau, mean(cr), mean(runtime));
    disp(T_model);
    disp(T_coef);
end

if cfg.save_results
    if ~exist(cfg.out_dir, 'dir'), mkdir(cfg.out_dir); end
    tag = cfg.tag;
    if isempty(tag)
        tag = sprintf('sced_%s_%s_n%d_p%d_rho%.2f_cr%02d_%s_seed%d', cfg.model, ...
                      lower(cfg.signal), n, p, cfg.rho, round(100 * cfg.target_cr), cfg.schedule, cfg.seed);
    end
    save(fullfile(cfg.out_dir, [tag '.mat']), 'out');
    writetable(T_model, fullfile(cfg.out_dir, [tag '_model.csv']));
    writetable(T_coef, fullfile(cfg.out_dir, [tag '_coef.csv']));
end
end


function cfg = fill_defaults(cfg, def)
f = fieldnames(def);
for k = 1:numel(f)
    if ~isfield(cfg, f{k})
        cfg.(f{k}) = def.(f{k});
    end
end
extra = setdiff(fieldnames(cfg), f);
if ~isempty(extra)
    warning('sced_sim:unknownField', 'Unknown cfg field(s) ignored: %s', strjoin(extra(:)', ', '));
end
end
