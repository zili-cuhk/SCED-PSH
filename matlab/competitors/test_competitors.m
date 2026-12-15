function ok = test_competitors(sced_dir)
%TEST_COMPETITORS  Checks of the comparator code against reference values computed by an
%   independent Python implementation (test/comp_testref.json), on test data sets 1 (n = 200,
%   p = 10) and 3 (n = 200, p = 40) of TEST_SCED, then a 2-replication run of simulation cell 37.
%   Methods: LASSO, ALASSO, SCAD, MCP, SELO, GSELO (lambda paths), MIC (optimizer), GSELO as in
%   its authors' code (CMP_GSELO: initial value and theta path; Supplementary Table S7), and LSELO
%   as in its authors' code (CMP_LSELO: mu path), and the debiased intervals of Hou, Bradic and Xu
%   (HBX_DEBIAS, data set 1).
%   sced_dir (optional): SCED results folder (results/), to confirm that the
%   comparators are run on the same data sets as SCED.
%   Every check is run even when an earlier one fails; errors are reported as failures.
if nargin < 1, sced_dir = ''; end
here = fileparts(mfilename('fullpath'));
tdir = fullfile(here, 'test');
sdir = fullfile(fileparts(which('test_sced')), 'test');
ref = jsondecode(fileread(fullfile(tdir, 'comp_testref.json')));
nfail = 0;
methods = {'lasso', 'alasso', 'scad', 'mcp', 'selo', 'gselo'};
for key = {'data1', 'data3'}
    R = ref.(key{1});
    [X, D, I, Z] = read_data(fullfile(sdir, R.file));
    F = fg_prepare(X, D, I);
    [n, p] = size(Z);
    fprintf('\n== %s (n = %d, p = %d, n1 = %d)\n', R.file, n, p, F.n1);
    name = 'IRLS loss, gradient, weights, working resp.';
    try
        [Lv, u, w, y] = cmp_irls_weights(Z * R.irls_beta(:), F);
        e = max([abs(Lv - R.irls_L), max(abs(u - R.irls_u(:))), max(abs(w - R.irls_w(:))), ...
                 max(abs(y - R.irls_y(:)))]);
        nfail = nfail + report(name, e < 1e-10, sprintf('%.2e', e));
    catch err
        nfail = nfail + report(name, false, err_text(err));
    end
    name = 'standardization (crrp)';
    try
        [~, ~, sd] = cmp_std(Z);
        e = max(abs(sd - R.std_sd(:)));
        nfail = nfail + report(name, e < 1e-12, sprintf('%.2e', e));
    catch err
        nfail = nfail + report(name, false, err_text(err));
    end
    init = R.alasso_init(:);
    if strcmp(R.alasso_init_type, 'mple')
        name = 'ALASSO initial value (MPLE)';
        try
            b0 = psh_newton(Z, F);
            e = max(abs(b0 - init));
            nfail = nfail + report(name, e < 1e-8, sprintf('%.2e', e));
        catch err
            nfail = nfail + report(name, false, err_text(err));
        end
    end
    for m = 1:numel(methods)
        meth = methods{m};
        q = [];
        if strcmp(meth, 'alasso'), q = init; end
        % tight convergence: the whole lambda path must agree with the reference
        name = sprintf('%-6s path (eps 1e-10) vs reference', upper(meth));
        try
            rt = R.([meth '_tight']);
            t = tic;
            o = cmp_fit(Z, F, meth, q, struct('eps', 1e-10));
            el = toc(t);
            Pt = rt.path';
            if size(Pt, 1) ~= p, Pt = Pt'; end
            same_len = numel(o.path.lambda) == numel(rt.lambda);
            dpath = NaN; dic = NaN; dlam = NaN;
            if same_len
                dpath = max(abs(o.path.beta(:) - Pt(:)));
                dic = max(abs(o.path.ic(:) - rt.ic(:)));
                dlam = max(abs(o.path.lambda(:) - rt.lambda(:)) ./ rt.lambda(:));
            end
            % neighbouring lambdas can give the same model with the same coefficients (to 1e-10),
            % so the criterion can be flat to rounding error there; a selected index within 1e-10
            % of the reference minimum is accepted
            icr = rt.ic(:);  icr_e = icr + rt.df(:) * log(p) / n;        % EBIC, xi = 0.5
            kok = same_len && (o.k == rt.k || abs(icr(o.k) - min(icr)) < 1e-10);
            kok_e = same_len && (o.k_ebic == rt.k_ebic || abs(icr_e(o.k_ebic) - min(icr_e)) < 1e-10);
            good = same_len && dpath < 1e-6 && dic < 1e-8 && dlam < 1e-10 && kok && kok_e && ...
                   max(abs(o.beta - rt.beta(:))) < 1e-6;
            nfail = nfail + report(name, good, sprintf(['length %d/%d, beta %.1e, IC %.1e, ' ...
                'lambda %.1e, BIC k %d/%d, EBIC k %d/%d, %.2f s'], numel(o.path.lambda), ...
                numel(rt.lambda), dpath, dic, dlam, o.k, rt.k, o.k_ebic, rt.k_ebic, el));
        catch err
            nfail = nfail + report(name, false, err_text(err));
        end
        % default convergence (crrp's eps = 0.001): the same selected model
        name = sprintf('%-6s default eps, selected model', upper(meth));
        try
            rd = R.([meth '_default']);
            t = tic;
            o = cmp_fit(Z, F, meth, q);
            el = toc(t);
            icd = rd.ic(:);
            kok = o.k == rd.k || (o.k >= 1 && o.k <= numel(icd) && abs(icd(o.k) - min(icd)) < 1e-10);
            good = kok && isequal(find(o.beta ~= 0), find(rd.beta(:) ~= 0)) && ...
                   max(abs(o.beta - rd.beta(:))) < 1e-4;
            nfail = nfail + report(name, good, sprintf('support %s, BIC k %d/%d, beta %.1e, %.2f s', ...
                mat2str(find(o.beta ~= 0)'), o.k, rd.k, max(abs(o.beta - rd.beta(:))), el));
        catch err
            nfail = nfail + report(name, false, err_text(err));
        end
    end
    % MIC without the annealing step is deterministic
    name = 'MIC (BFGS from the MPLE) vs reference';
    try
        rm = R.mic;
        t = tic;
        o = cmp_mic(Z, F, [], struct('maxit_global', 0));
        el = toc(t);
        good = strcmp(o.start, rm.start) && abs(o.obj - rm.obj) <= 1e-6 * abs(rm.obj) && ...
               isequal(find(o.beta ~= 0), find(rm.beta(:) ~= 0));
        nfail = nfail + report(name, good, sprintf(['objective %.6f (ref %.6f), %d BFGS iter. ' ...
            '(ref %d), %d selected (ref %d), %.2f s'], o.obj, rm.obj, o.iter, rm.iter, ...
            nnz(o.beta), nnz(rm.beta), el));
    catch err
        nfail = nfail + report(name, false, err_text(err));
    end
    % GSELO in its authors' code (CMP_GSELO, Supplementary Table S7): SCED's initial value, then
    % the whole theta path from the reference initial value;
    % BIC can be flat to 1e-14 along the path (same model), so the selected theta may differ from
    % the reference among the values whose BIC is within 1e-10 of the minimum
    if isfield(R, 'gselo')
        rg = R.gselo;
        name = 'GSELO initial value (SCED rule)';
        try
            [bi, ui] = sced_init(Z, F);
            want = 1;
            if strcmp(rg.init_type, 'lasso'), want = 2; end
            e = max(abs(bi - rg.init(:)));
            nfail = nfail + report(name, ui == want && e < 1e-5, sprintf('%s, %.2e', rg.init_type, e));
        catch err
            nfail = nfail + report(name, false, err_text(err));
        end
        name = 'GSELO theta path vs reference';
        try
            t = tic;
            o = cmp_gselo(Z, F, rg.init(:), struct('thr', 1e-4));    % the threshold of the reference
            el = toc(t);
            Pt = rg.path';
            if size(Pt, 1) ~= p, Pt = Pt'; end
            dpath = max(abs(o.path.beta(:) - Pt(:)));
            dbic = max(abs(o.path.bic(:) - rg.bic(:)));
            debic = max(abs(o.path.ebic(:) - rg.ebic(:)));
            dth = max(abs(o.path.theta(:) - rg.theta(:)));
            good = numel(o.path.theta) == numel(rg.theta) && dth < 1e-12 && dpath < 1e-8 && ...
                   dbic < 1e-10 && debic < 1e-10 && ...
                   abs(o.path.bic(o.k) - min(rg.bic)) < 1e-10 && ...
                   abs(o.path.ebic(o.k_ebic) - min(rg.ebic)) < 1e-10 && ...
                   isequal(find(o.beta ~= 0), find(rg.beta(:) ~= 0)) && ...
                   isequal(find(o.beta_ebic ~= 0), find(rg.beta_ebic(:) ~= 0)) && ...
                   max(abs(o.beta - Pt(:, o.k))) < 1e-8 && ...
                   max(abs(o.beta_ebic - Pt(:, o.k_ebic))) < 1e-8 && all(o.path.converged);
            nfail = nfail + report(name, good, sprintf(['beta %.1e, BIC %.1e, EBIC %.1e, ' ...
                'support %s (ref %s), theta %.1f (ref %.1f), %d iter. (ref %d), %.2f s'], ...
                dpath, dbic, debic, mat2str(find(o.beta ~= 0)'), mat2str(find(rg.beta(:) ~= 0)'), ...
                o.lambda, rg.theta(rg.k), sum(o.path.iter), sum(rg.iter), el));
        catch err
            nfail = nfail + report(name, false, err_text(err));
        end
        % threshold option (Supplementary Table S7): for every threshold the same as a separate
        % run with that threshold (same selected set, criterion along the path to rounding; the
        % criterion can be flat to rounding along the path, as above), main output unchanged
        name = 'GSELO threshold list vs separate runs';
        try
            tl = [1e-5 5e-5 1e-4 2e-4 1e-3];
            o0 = cmp_gselo(Z, F, rg.init(:));
            o2 = cmp_gselo(Z, F, rg.init(:), struct('thr_list', tl));
            q4 = find(abs(tl - 2e-4) < 1e-12, 1);                     % the default threshold
            good = isequal(o2.beta ~= 0, o0.beta ~= 0) && max(abs(o2.beta - o0.beta)) < 1e-8 && ...
                   max(abs(o2.path.bic - o0.path.bic)) < 1e-10 && ...
                   max(abs(o2.path.ic_thr(q4, :) - o2.path.bic)) < 1e-12 && ...
                   isequal(o2.beta_thr(:, q4) ~= 0, o2.beta ~= 0) && ...
                   max(abs(o2.beta_thr(:, q4) - o2.beta)) < 1e-8;
            dmax = 0;
            for q = 1:numel(tl)
                oq = cmp_gselo(Z, F, rg.init(:), struct('thr', tl(q)));
                d = max(abs(o2.beta_thr(:, q) - oq.beta));
                dmax = max(dmax, d);
                good = good && isequal(o2.beta_thr(:, q) ~= 0, oq.beta ~= 0) && d < 1e-8 && ...
                       max(abs(o2.path.ic_thr(q, :) - oq.path.bic)) < 1e-10 && ...
                       abs(o2.path.ic_thr(q, o2.k_thr(q)) - min(oq.path.bic)) < 1e-10;
            end
            nfail = nfail + report(name, good, sprintf('thresholds %s: %s selected, %.1e', ...
                mat2str(tl), mat2str(sum(o2.beta_thr ~= 0, 1)), dmax));
        catch err
            nfail = nfail + report(name, false, err_text(err));
        end
    end
    % LSELO in its authors' code (CMP_LSELO): the whole mu path from the initial value of the GSELO
    % reference (SCED's initial value); the criterion can be flat to rounding along the path, as
    % for GSELO
    if isfield(R, 'hbx')
        rh = R.hbx;
        name = 'debiased intervals (Hou, Bradic and Xu) vs reference';
        try
            t = tic;
            fo = mod((0:n-1)', 10) + 1;
            o = hbx_debias(X, D, I, Z, fo, fo);
            el = toc(t);
            dl = max(abs(o.b_lasso - rh.b_lasso(:)));
            db = max(abs(o.b - rh.b(:)));
            ds = max(abs(o.se - rh.se(:)) ./ rh.se(:));
            dn = max(abs(o.lam_node - rh.lam_node(:)) ./ rh.lam_node(:));
            good = abs(o.mu - rh.mu) < 1e-12 * rh.mu && dl < 1e-6 && db < 1e-6 && ds < 1e-6 && dn < 1e-9;
            nfail = nfail + report(name, good, sprintf('lasso %.1e, b %.1e, SE %.1e (relative), nodewise lambda %.1e, %.2f s', ...
                dl, db, ds, dn, el));
        catch err
            nfail = nfail + report(name, false, err_text(err));
        end
    end
    if isfield(R, 'lselo')
        rl = R.lselo;
        name = 'LSELO mu path vs reference';
        try
            t = tic;
            o = cmp_lselo(Z, F, rl.init(:));
            el = toc(t);
            Pt = rl.path';
            if size(Pt, 1) ~= p, Pt = Pt'; end
            dpath = max(abs(o.path.beta(:) - Pt(:)));
            dbic = max(abs(o.path.bic(:) - rl.bic(:)));
            debic = max(abs(o.path.ebic(:) - rl.ebic(:)));
            good = numel(o.path.mu) == numel(rl.mu) && isequal(o.path.mu(:), rl.mu(:)) && ...
                   dpath < 1e-8 && dbic < 1e-10 && debic < 1e-10 && ...
                   abs(o.path.bic(o.k) - min(rl.bic)) < 1e-10 && ...
                   abs(o.path.ebic(o.k_ebic) - min(rl.ebic)) < 1e-10 && ...
                   isequal(find(o.beta ~= 0), find(rl.beta(:) ~= 0)) && ...
                   isequal(find(o.beta_ebic ~= 0), find(rl.beta_ebic(:) ~= 0)) && ...
                   max(abs(o.beta - Pt(:, o.k))) < 1e-8 && ...
                   max(abs(o.beta_ebic - Pt(:, o.k_ebic))) < 1e-8 && all(o.path.converged);
            nfail = nfail + report(name, good, sprintf(['beta %.1e, IC %.1e, EBIC %.1e, ' ...
                'support %s (ref %s), mu %d (ref %d), %d iter. (ref %d), %.2f s'], ...
                dpath, dbic, debic, mat2str(find(o.beta ~= 0)'), mat2str(find(rl.beta(:) ~= 0)'), ...
                o.lambda, rl.mu(rl.k), sum(o.path.iter), sum(rl.iter), el));
        catch err
            nfail = nfail + report(name, false, err_text(err));
        end
    end
end
fprintf('\n== univariate SELO rule\n');
name = 'SELO thresholding on a grid';
try
    G = ref.selo_grid;
    e = 0;
    for k = 1:numel(G.lams)
        b = cmp_selo_thresh(G.u(:), G.lams(k), 0.01);
        e = max(e, max(abs(b - G.b(k, :)')));
    end
    nfail = nfail + report(name, e < 1e-10, sprintf('%.2e', e));
catch err
    nfail = nfail + report(name, false, err_text(err));
end

fprintf('\n== univariate GSELO rule\n');
name = 'GSELO thresholding on a grid';
try
    G = ref.gselo_grid;
    e = 0;
    for k = 1:numel(G.lams)
        b = cmp_gselo_thresh(G.u(:), G.lams(k), G.theta);
        e = max(e, max(abs(b - G.b(k, :)')));
    end
    nfail = nfail + report(name, e < 1e-10, sprintf('%.2e', e));
catch err
    nfail = nfail + report(name, false, err_text(err));
end

fprintf('\n== cell 37 (Case A, n = 300, p = 10, rho = 0.25, 25%% censoring), all methods, 2 replications\n');
name = 'run_competitors_cell runs';
try
    t = tic;
    tmp = fullfile(tempdir, 'test_competitors');
    res = run_competitors_cell(37, [], 2, tmp, sced_dir);
    good = all(isfinite(res.table.Pcorr));
    nfail = nfail + report(name, good, sprintf('%.1f s', toc(t)));
    if ~isnan(res.data_check)
        nfail = nfail + report('same data sets as the SCED run', res.data_check == 0, ...
                               sprintf('max diff %.1e', res.data_check));
    end
catch err
    nfail = nfail + report(name, false, err_text(err));
end
ok = nfail == 0;
if ok
    fprintf('\nALL PASSED: 0 check(s) failed\n');
else
    fprintf('\n%d check(s) FAILED\n', nfail);
end
end


function f = report(name, good, detail)
if good, s = 'PASS'; else, s = 'FAIL'; end
fprintf('  %s  %-46s %s\n', s, name, detail);
f = double(~good);
end


function s = err_text(err)
s = sprintf('ERROR %s', err.message);
if ~isempty(err.stack)
    s = sprintf('%s (%s, line %d)', s, err.stack(1).name, err.stack(1).line);
end
end


function [X, D, I, Z] = read_data(file)
try
    M = readmatrix(file);
catch
    M = csvread(file); %#ok<CSVRD>
end
X = M(:, 1); D = M(:, 2); I = M(:, 3); Z = M(:, 4:end);
end
