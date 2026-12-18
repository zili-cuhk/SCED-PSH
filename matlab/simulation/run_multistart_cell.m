function a = run_multistart_cell(id, out_dir, design)
%RUN_MULTISTART_CELL  SCED from several initial values on the pilot data sets of cell id
%   (StartStudy.m).
%
%   a = RUN_MULTISTART_CELL(id, out_dir, design)

if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 3 || isempty(design), design = 'psh'; end
c = paper_cells(id);
if ~strcmp(c.schedule, 'block')
    error('run_multistart_cell:cell', 'Step 2 uses cells 1-12.');
end
sdir = fullfile(out_dir, 'start_study');
st = load(fullfile(sdir, sprintf('%s_%s_starts.mat', c.tag, design)));
subs = st.substreams;
fprintf('multi-start SCED, cell %d: %s, %s data, substreams %d-%d\n', id, c.tag, design, ...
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
fitopt = struct('blocks', {make_blocks(p, 10)}, 't0', def.t0, 'tol', def.tol, ...
                'kkt_tol', def.kkt_tol, 'maxit', 500);

starts = [1 3 5];
snames = st.names(starts);
strat = {'rl_bic', 'rl_max', 'bic+max', 'bic+lasso_u2', 'all3'};
members = {1, 2, [1 2], [1 3], [1 2 3]};
N = numel(subs);
S = numel(strat);
J = numel(starts);
correct = false(N, S);  fp = zeros(N, S);  fn = zeros(N, S);  nsel = zeros(N, S);
chosen = zeros(N, S);  ic = inf(N, J);  nfit = zeros(N, J);  used = zeros(1, N);
secs = zeros(1, N);

stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
for r = 1:N
    stream.Substream = subs(r);
    tr = tic;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, design, def.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    if F.n1 ~= st.n1(r) || (1 - mean(Delta)) ~= st.censoring_rate(r)
        error('run_multistart_cell:data', 'Data set %d differs from that of RUN_START_CELL.', r);
    end
    fitopt.df_max = max(10, floor(F.n1 / 2));
    lam = log(max(F.n0, 2));
    b0 = [];
    if p <= def.init_ratio * F.n1
        [b0, used(r)] = sced_init(Z, F, 'auto', def.init_ratio);
    else
        used(r) = 2;
    end
    rule = sced_rule(def, used(r));
    B = zeros(p, J);
    if used(r) == 1
        best = sced_tune(Z, F, b0, rule.gamma_grid, rule.kappa_grid, lam, fitopt, rule.ebic_xi);
        B = repmat(best.beta, 1, J);
        ic(r, :) = best.ic;
    else
        for j = 1:J
            [best, tpath] = sced_tune(Z, F, st.B(:, r, starts(j)), rule.gamma_grid, ...
                                      rule.kappa_grid, lam, fitopt, rule.ebic_xi);
            B(:, j) = best.beta;
            ic(r, j) = best.ic;
            nfit(r, j) = sum(isfinite([tpath.ic]));
        end
    end
    for s = 1:S
        m = members{s};
        [~, k] = min(ic(r, m));
        chosen(r, s) = m(k);
        nz = B(:, m(k)) ~= 0;
        nsel(r, s) = sum(nz);
        fn(r, s) = sum(~nz(act));
        fp(r, s) = nsel(r, s) - sum(nz(act));
        correct(r, s) = fp(r, s) == 0 && fn(r, s) == 0;
    end
    secs(r) = toc(tr);
    if r == 1 || mod(r, 10) == 0
        fprintf('  data set %d of %d: %.1f s; true model selected: %s\n', r, N, secs(r), ...
                mat2str(double(correct(r, :))));
    end
end

a = struct('strategies', {strat}, 'starts', {snames}, 'correct', correct, 'fp', fp, 'fn', fn, ...
           'nsel', nsel, 'chosen', chosen, 'ic', ic, 'nfit', nfit, 'used', used, 'secs', secs, ...
           'substreams', subs, 'design', design, 'cell', id, 'n', n, 'p', p, ...
           'case_', c.case_, 'signal', c.signal, 'tag', c.tag);
save(fullfile(sdir, sprintf('%s_%s_multi.mat', c.tag, design)), '-struct', 'a', '-v7');
end
