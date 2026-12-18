function a = run_ebic_gap_cell(id, out_dir, design, subs)
%RUN_EBIC_GAP_CELL  Search and criterion misses of SCED on the pilot data sets of cell id
%   (StartStudy.m).
%
%   a = RUN_EBIC_GAP_CELL(id, out_dir, design)
%   a = RUN_EBIC_GAP_CELL(id, out_dir, design, subs)

if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 3 || isempty(design), design = 'psh'; end
if nargin < 4 || isempty(subs), subs = 201:240; end
subs = subs(:)';
nadd = 10;
maxmoves = 20;
c = paper_cells(id);
if ~any(strcmp(c.schedule, {'full', 'block'}))
    error('run_ebic_gap_cell:cell', 'This study uses cells 1-44.');
end
block = strcmp(c.schedule, 'block');
sdir = fullfile(out_dir, 'start_study');
if ~exist(sdir, 'dir'), mkdir(sdir); end
if block
    st = load(fullfile(sdir, sprintf('%s_%s_starts.mat', c.tag, design)));
end
fprintf('EBIC gap, cell %d: %s, %s data, substreams %d-%d\n', id, c.tag, design, ...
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
if block
    fitopt = struct('blocks', {make_blocks(p, 10)}, 't0', def.t0, 'tol', def.tol, ...
                    'kkt_tol', def.kkt_tol, 'maxit', 500);
else
    fitopt = struct('blocks', {{(1:p)'}}, 't0', def.t0, 'tol', def.tol, ...
                    'kkt_tol', def.kkt_tol, 'maxit', def.maxit);
end

xis = [0 0.5 0.75 1];
N = numel(subs);
z = zeros(1, N);
correct = false(1, N);  fpv = z;  fnv = z;  onpath = false(1, N);  kind = z;
prefer_true = false(N, numel(xis));  e_sel = nan(1, N);  e_true = nan(1, N);
rp_correct = false(1, N);  rp_fp = z;  rp_fn = z;
pol_correct = false(1, N);  pol_fp = z;  pol_fn = z;  pol_moves = z;
used = z;  xi_used = nan(1, N);  n1 = z;  censoring_rate = z;  secs = z;

stream = RandStream('mrg32k3a', 'Seed', id);
prev = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(prev));  %#ok<NASGU>
for r = 1:N
    stream.Substream = subs(r);
    tr = tic;
    Z = randn(n, p) * Rchol;
    [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, design, def.p0, tau);
    F = fg_prepare(X, Delta, Iota);
    n1(r) = F.n1;
    censoring_rate(r) = 1 - mean(Delta);
    fitopt.df_max = max(10, floor(F.n1 / 2));
    lam = log(max(F.n0, 2));
    if block
        ir = find(st.substreams == subs(r), 1);
        if isempty(ir) || F.n1 ~= st.n1(ir) || censoring_rate(r) ~= st.censoring_rate(ir)
            error('run_ebic_gap_cell:data', ...
                  'Data set of substream %d differs from that of RUN_START_CELL.', subs(r));
        end
    end
    if block && p > def.init_ratio * F.n1
        used(r) = 2;
        b0 = st.B(:, ir, 1);
    else
        [b0, used(r)] = sced_init(Z, F, 'auto', def.init_ratio);
    end
    rule = sced_rule(def, used(r));
    xi = rule.ebic_xi;
    xi_used(r) = xi;
    [best, tpath] = sced_tune(Z, F, b0, rule.gamma_grid, rule.kappa_grid, lam, fitopt, xi);
    Ssel = find(best.beta ~= 0);
    [correct(r), fpv(r), fnv(r)] = score_sel(Ssel, act);
    for k = 1:numel(tpath)
        if isequal(find(tpath(k).beta ~= 0), act)
            onpath(r) = true;
            break;
        end
    end

    cache = containers.Map('KeyType', 'char', 'ValueType', 'double');
    ls = rloss(Z, F, Ssel, cache);
    lt = rloss(Z, F, act, cache);
    for j = 1:numel(xis)
        prefer_true(r, j) = sced_ebic(lt, numel(act), n, p, xis(j)) < ...
                            sced_ebic(ls, numel(Ssel), n, p, xis(j));
    end
    e_sel(r) = sced_ebic(ls, numel(Ssel), n, p, xi);
    e_true(r) = sced_ebic(lt, numel(act), n, p, xi);
    if ~correct(r)
        kind(r) = 2;
        if e_true(r) < e_sel(r) && local_min(Z, F, act, e_true(r), n, p, xi, cache)
            kind(r) = 1;
        end
    end

    bestk = 0;
    bestv = inf;
    for k = 1:numel(tpath)
        if ~isfinite(tpath(k).ic), continue; end
        Sk = find(tpath(k).beta ~= 0);
        v = sced_ebic(rloss(Z, F, Sk, cache), numel(Sk), n, p, xi);
        if v < bestv - 1e-12
            bestv = v;
            bestk = k;
        end
    end
    if bestk > 0, Srp = find(tpath(bestk).beta ~= 0); else, Srp = Ssel; end
    [rp_correct(r), rp_fp(r), rp_fn(r)] = score_sel(Srp, act);

    [Spol, pol_moves(r)] = polish(Z, F, Ssel, n, p, xi, cache, nadd, maxmoves);
    [pol_correct(r), pol_fp(r), pol_fn(r)] = score_sel(Spol, act);
    secs(r) = toc(tr);
    if r == 1 || mod(r, 10) == 0
        fprintf('  data set %d of %d: %.1f s; SCED %d, kind %d, refit %d, polish %d (%d moves)\n', ...
                r, N, secs(r), correct(r), kind(r), rp_correct(r), pol_correct(r), pol_moves(r));
    end
end

a = struct('correct', correct, 'fp', fpv, 'fn', fnv, 'onpath', onpath, 'kind', kind, ...
           'prefer_true', prefer_true, 'xis', xis, 'e_sel', e_sel, 'e_true', e_true, ...
           'rp_correct', rp_correct, 'rp_fp', rp_fp, 'rp_fn', rp_fn, ...
           'pol_correct', pol_correct, 'pol_fp', pol_fp, 'pol_fn', pol_fn, ...
           'pol_moves', pol_moves, 'nadd', nadd, 'maxmoves', maxmoves, 'used', used, ...
           'xi_used', xi_used, 'n1', n1, 'censoring_rate', censoring_rate, 'secs', secs, ...
           'substreams', subs, 'design', design, 'cell', id, 'n', n, 'p', p, 'rho', c.rho, ...
           'cr', c.cr, 'case_', c.case_, 'signal', c.signal, 'schedule', c.schedule, 'tag', c.tag);
if isequal(subs, 201:240), suffix = 'gap'; else, suffix = 'gapcheck'; end
save(fullfile(sdir, sprintf('%s_%s_%s.mat', c.tag, design, suffix)), '-struct', 'a', '-v7');
end

function [ok, fp, fn] = score_sel(S, act)
S = S(:);
fn = numel(setdiff(act, S));
fp = numel(setdiff(S, act));
ok = fn == 0 && fp == 0;
end

function l = rloss(Z, F, S, cache)
% l(beta) = -2 l_n(beta)/n at the unpenalized refit on the support S (Inf if the refit fails)
S = sort(S(:));
key = ['s' sprintf('%d,', S)];
if isKey(cache, key)
    l = cache(key);
    return;
end
if isempty(S)
    l = fg_core(zeros(size(Z, 1), 1), F);
else
    b = psh_newton(Z(:, S), F);
    if all(isfinite(b))
        l = fg_core(Z(:, S) * b, F);
    else
        l = Inf;
    end
end
if ~isfinite(l), l = Inf; end
cache(key) = l;
end

function lm = local_min(Z, F, act, et, n, p, xi, cache)
% true if every support obtained from act by removing or adding one covariate has e > et
lm = true;
for j = 1:numel(act)
    Sj = act([1:j - 1, j + 1:end]);
    if sced_ebic(rloss(Z, F, Sj, cache), numel(Sj), n, p, xi) <= et
        lm = false;
        return;
    end
end
for k = setdiff(1:p, act')
    Sk = [act; k];
    if sced_ebic(rloss(Z, F, Sk, cache), numel(Sk), n, p, xi) <= et
        lm = false;
        return;
    end
end
end

function [S, moves] = polish(Z, F, S, n, p, xi, cache, nadd, maxmoves)
% greedy search on e from the support S
S = sort(S(:));
v = sced_ebic(rloss(Z, F, S, cache), numel(S), n, p, xi);
moves = 0;
for it = 1:maxmoves
    b = zeros(p, 1);
    if ~isempty(S), b(S) = psh_newton(Z(:, S), F); end
    if all(isfinite(b))
        [~, g] = fg_loss_grad(b, Z, F);
    else
        g = zeros(p, 1);
    end
    g(~isfinite(g)) = 0;
    out = setdiff((1:p)', S);
    [~, o] = sort(abs(g(out)), 'descend');
    cand = cell(numel(S) + min(nadd, numel(out)), 1);
    for j = 1:numel(S)
        cand{j} = S([1:j - 1, j + 1:end]);
    end
    for m = 1:min(nadd, numel(out))
        cand{numel(S) + m} = sort([S; out(o(m))]);
    end
    found = false;
    vb = v;
    for j = 1:numel(cand)
        vj = sced_ebic(rloss(Z, F, cand{j}, cache), numel(cand{j}), n, p, xi);
        if vj < vb - 1e-12
            vb = vj;
            jb = j;
            found = true;
        end
    end
    if ~found, break; end
    S = cand{jb};
    v = vb;
    moves = moves + 1;
end
end
