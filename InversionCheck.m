function InversionCheck(mode)
%INVERSIONCHECK  The selective intervals with an infinite limit (Supplementary Sections S3.12,
%   S3.14 and S3.16): for the default rule (RUN_SI_CELL, Tables S17 and S21), the error-calibrated
%   threshold (RUN_CALIB_CELL, Tables S19-S20) and the KKT-calibrated threshold (RUN_KKT_CELL,
%   Tables S22-S24), every fit with an interval with an infinite limit, or whose observed statistic
%   W lies outside the selection event (13), is recomputed (same data set, initial value, tuning
%   parameters and step parameters) and SI_SCED is applied again.  When W lies in the event, the
%   pivot F(W_j; mu) is continuous and strictly decreasing from 1 to 0 in mu, so the interval
%   {mu : alpha/2 <= F <= 1 - alpha/2} is bounded; an infinite limit is then a failure of the
%   numerical inversion.  Each such interval is classified as
%     outside    W violates (13) (the output of Algorithm 1 is not an exact fixed point): the
%                truncation set does not contain W_j and the pivot is not defined;
%     boundary   W in the event, but W_j within 1e-6 standard deviations of a truncation limit,
%                or the truncation interval shorter than 1e-6 standard deviations: the interval
%                is bounded but longer than about 1e6 standard deviations;
%     numerical  the other infinite limits.
%   The tables count every interval with an infinite limit as a failed inversion: it is not
%   counted as covering, and the coverages are computed over the other intervals (SI_VALID).
%
%   InversionCheck            writes output/inversion_check.csv (one row per interval with an
%                             infinite limit) and output/inversion_check_summary.csv
%   InversionCheck('check')   the same code on the results in results/check
%
%   Computation: the fits concerned only (a minute).
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
cfg = sced_default_cfg();
ids = 1:44;
if o.check, ids = intersect(ids, o.cells); end
rows = cell(0, 16);
tot = zeros(5, 5);        % rules x [fits flagged, outside, boundary, numerical, fp among them]
rules = {'default', 'calib_a05', 'calib_a20', 'kkt_a05', 'kkt_a20'};
w1 = warning('off', 'MATLAB:singularMatrix');
w2 = warning('off', 'MATLAB:nearlySingularMatrix');
restore_w = onCleanup(@() warning([w1 w2])); %#ok<NASGU>
for id = ids
    c = paper_cells(id);
    fa = fullfile(o.sim, [c.tag '_arrays.mat']);
    if exist(fa, 'file') ~= 2, continue; end
    a = load(fa);
    p = c.p;  n = c.n;
    if strcmp(c.schedule, 'block')
        blocks = make_blocks(p, 10);  maxit = 500;
    else
        blocks = {(1:p)'};  maxit = cfg.maxit;
    end
    jobs = cell(0, 4);    % rule index, replication, struct of the saved results, alpha index
    fs = fullfile(o.sim, 'si', [c.tag '_si.mat']);
    if exist(fs, 'file') == 2
        s = load(fs);
        for r = flagged(s.lo, s.hi, s.done, s.in_event)
            jobs(end + 1, :) = {1, r, s, 0}; %#ok<AGROW>
        end
    end
    fb = fullfile(o.sim, 'calib', [c.tag '_calib.mat']);
    if exist(fb, 'file') == 2
        b = load(fb);
        for ia = 1:2
            for r = flagged(b.lo(:, :, ia), b.hi(:, :, ia), b.done(:, ia), b.in_event(:, ia))
                jobs(end + 1, :) = {1 + ia, r, b, ia}; %#ok<AGROW>
            end
        end
    end
    fk = fullfile(o.sim, 'kkt', [c.tag '_kkt.mat']);
    if exist(fk, 'file') == 2
        k = load(fk);
        for ia = 1:2
            for r = flagged(k.kkt_lo(:, :, ia), k.kkt_hi(:, :, ia), k.kkt_done(:, ia), k.kkt_in_event(:, ia))
                jobs(end + 1, :) = {3 + ia, r, k, ia}; %#ok<AGROW>
            end
        end
    end
    if isempty(jobs), continue; end
    ix = 1:p;
    Rchol = chol(c.rho .^ abs(ix - ix'));
    Beta = a.Beta;
    Beta2 = cfg.beta2_sign * Beta;
    isact = false(p, 1);  isact(a.act) = true;
    stream = RandStream('mrg32k3a', 'Seed', id);
    prev = RandStream.setGlobalStream(stream);
    for j = 1:size(jobs, 1)
        [ru, r, R, ia] = jobs{j, :};
        stream.Substream = r;
        Z = randn(n, p) * Rchol;
        [X, Delta, Iota] = gen_cr_data(Z, Beta, Beta2, 'psh', cfg.p0, a.tau);
        F = fg_prepare(X, Delta, Iota);
        lam = log(max(F.n0, 2));
        dfmax = max(10, floor(F.n1 / 2));
        switch ru
            case 1          % default rule (RUN_SI_CELL)
                kap = a.kappa(r);  gm = a.gamma(r);
                opt = struct('blocks', {blocks}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                             'maxit', maxit, 'df_max', dfmax);
                [bb, info] = sced_fit(Z, F, a.beta_init(:, r), lam, kap, gm ^ (-2), opt);
                saved = R.lo(:, r);  savedhi = R.hi(:, r);
            case {2, 3}     % error-calibrated threshold (RUN_CALIB_CELL)
                kap = R.kappa(r, ia);  gm = R.gamma(r, ia);
                opt = struct('blocks', {{(1:p)'}}, 't0', cfg.t0, 'tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, ...
                             'maxit', cfg.maxit, 'df_max', dfmax);
                [bb, info] = sced_fit(Z, F, R.beta_init(:, r), lam, kap, gm ^ (-2), opt);
                saved = R.lo(:, r, ia);  savedhi = R.hi(:, r, ia);
            otherwise       % KKT-calibrated threshold with curvature steps (RUN_KKT_CELL)
                kap = R.kkt_kappa(r, ia);  gm = R.kkt_gamma(r, ia);
                optc = struct('tol', cfg.tol, 'kkt_tol', cfg.kkt_tol, 'maxit', cfg.maxit, 'df_max', dfmax);
                [bb, info] = sced_fit_curv(Z, F, a.beta_init(:, r), lam, kap, gm ^ (-2), optc);
                saved = R.kkt_lo(:, r, ia);  savedhi = R.kkt_hi(:, r, ia);
        end
        q = si_sced(Z, F, bb, lam, kap, info.t);
        S = q.S;
        chk = max(abs(nan2zero(q.lo - saved(S))) + abs(nan2zero(q.hi - savedhi(S))));
        for jj = 1:numel(S)
            if isfinite(q.lo(jj)) && isfinite(q.hi(jj)), continue; end
            sd = q.se(jj);
            gap = min(q.W(jj) - q.vminus(jj), q.vplus(jj) - q.W(jj)) / sd;
            width = (q.vplus(jj) - q.vminus(jj)) / sd;
            if ~q.in_event
                kind = 'outside';  col = 2;
            elseif gap < 1e-6 || width < 1e-6
                kind = 'boundary';  col = 3;
            else
                kind = 'numerical';  col = 4;
            end
            fp = ~isact(S(jj));
            tot(ru, col) = tot(ru, col) + 1;
            tot(ru, 5) = tot(ru, 5) + fp;
            rows(end + 1, :) = {rules{ru}, id, c.tag, r, S(jj), double(fp), kind, double(q.in_event), ...
                                q.W(jj), sd, q.vminus(jj), q.vplus(jj), gap, width, q.lo(jj), q.hi(jj)}; %#ok<AGROW>
        end
        tot(ru, 1) = tot(ru, 1) + 1;
        if chk > 1e-6
            fprintf('warning: cell %d, replication %d, %s: recomputed limits differ from the saved ones by %.2g\n', ...
                    id, r, rules{ru}, chk);
        end
    end
    RandStream.setGlobalStream(prev);
end
base = fullfile(o.out, 'inversion_check');
write_csv([base '.csv'], {'rule', 'cell', 'tag', 'replication', 'covariate', 'false_positive', 'kind', ...
                          'in_event', 'W', 'sd', 'v_minus', 'v_plus', 'gap_sd', 'width_sd', 'lo', 'hi'}, rows);
write_csv([base '_summary.csv'], {'rule', 'fits', 'outside', 'boundary', 'numerical', 'false_positives'}, ...
          [rules', num2cell(tot)]);
fprintf('written %s.csv and _summary.csv:\n', base);
for k = 1:5
    fprintf('  %-10s fits %3d; infinite limits: outside %3d, boundary %3d, numerical %3d (false positives %d)\n', ...
            rules{k}, tot(k, 1), tot(k, 2), tot(k, 3), tot(k, 4), tot(k, 5));
end
end


function r = flagged(lo, hi, done, in_event)
% replications (row vector) with a selective interval with an infinite limit, or with the observed
% statistic outside the selection event
done = reshape(logical(done), 1, []);
ine = reshape(logical(in_event), 1, []);
sel = ~isnan(lo);
inf_any = any((isinf(lo) | isinf(hi)) & sel, 1);
r = find(done & (inf_any | ~ine));
end


function x = nan2zero(x)
x(isnan(x)) = 0;
end
