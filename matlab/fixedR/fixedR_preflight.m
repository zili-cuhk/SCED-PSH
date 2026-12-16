function P = fixedR_preflight(c)
%FIXEDR_PREFLIGHT  Checks of the code and the interfaces on c.Rpre replications per setting from
%   the preflight streams (FIXEDR_STREAM(c, k, 'pre')), independent of the production data.  The
%   tuning is fixed and nothing here depends on coverage.  Checked in every replication:
%   (1) identical starts: SCED_INIT gives the same b0 when called twice, and both fits start from
%       it (FIXEDR_REP passes the same vector);
%   (2) index order: S and N ascending, the target at its position in S; SI_SCED returns the
%       selected set in ascending order, equal to supp(b);
%   (3) refit scores: the refit on S solves its score equations (max |g_S| <= c.tol_refit); the
%       largest score of the refit of SI_SCED on each selected set is reported; on E the two refits
%       on S coincide; B is the same for both values of gamma;
%   (4) interval inversion: for every fit (whatever its support), FIXEDR_SI with the statistic,
%       covariance and constraints of SI_SCED reproduces the intervals, truncation limits and
%       p-values of SI_SCED (largest difference <= c.tol_check).  Then, for these intervals and
%       for the refit intervals: a statistic outside its event or truncation region is an event
%       violation and its interval is not inverted further (it does not count as
%       valid); a statistic inside with an endpoint that is not finite, or endpoints not ordered,
%       is an inversion failure (reported); at each finite endpoint of the remaining (valid)
%       intervals the truncated-normal distribution function is compared with its level
%       (1 - alpha/2 lower, alpha/2 upper).  A difference above c.tol_pivot is an endpoint-check
%       failure; it is expected in near-boundary intervals (statistic within c.tol_boundary
%       standard deviations of a truncation limit, or [V-, V+] shorter than that), where the
%       endpoints lie far in the tail, and fails the preflight elsewhere.
%   Saved: c.res/preflight.mat, c.out/fixedR_preflight.csv (one row per setting),
%   c.out/fixedR_preflight_endpoints.csv (every event violation, inversion failure and
%   endpoint-check failure, by coordinate) and c.out/fixedR_preflight_notes.txt (results and
%   interface notes).  Errors when a check fails.
if ~exist(c.res, 'dir'), mkdir(c.res); end
if ~exist(c.out, 'dir'), mkdir(c.out); end
cal = load(fullfile(c.res, 'tau.mat'));
tau = cal.cal.tau;
K = size(c.settings, 1);
G = numel(c.gammas);
rows = cell(K, 29);
D = cell(0, 17);                     % event violations, inversion failures, endpoint-check failures
fail = {};
P = struct('Q', {cell(K, 1)}, 'chk', {cell(K, 1)});
for k = 1:K
    st = fixedR_setting(c, k);
    [stream, sidx] = fixedR_stream(c, k, 'pre');
    prev = RandStream.setGlobalStream(stream);
    restore = onCleanup(@() RandStream.setGlobalStream(prev));
    R = c.Rpre;
    ch = struct('starts', true, 'init_used', zeros(1, R), 'order', true, 'refit_ok', true, ...
                'refit_gS', 0, 'si_refit_gS', 0, 'B_agree', true, 'oi_ok', true, ...
                'oi_bbar_diff', 0, 'nfits', 0, 'helper_diff', 0, 'inev_mismatch', 0, ...
                'nB', 0, 'nE', zeros(1, G), 'ninv', 0, 'si_errors', 0, 'nviol', 0, ...
                'nfail', 0, 'nvalid', 0, 'npiv', 0, 'npiv_away', 0, 'err_away', 0);
    Q = [];
    for r = 1:R
        stream.Substream = r;
        [Z, F] = fixedR_data(c, st, tau);
        [b0a, ua] = sced_init(Z, F, c.init, c.init_ratio);
        [b0b, ub] = sced_init(Z, F, c.init, c.init_ratio);
        q = fixedR_rep(c, st, Z, F);
        if r == 1, Q = repmat(q, R, 1); else, Q(r) = q; end
        ch.starts = ch.starts && isequal(b0a, b0b) && ua == ub && isequal(q.b0, b0a);
        ch.init_used(r) = q.init_used;
        ch.order = ch.order && issorted(st.S) && issorted(st.N) && st.S(st.jt) == c.target ...
                   && isequal(sort([st.S; st.N]), (1:st.p)');
        ch.refit_ok = ch.refit_ok && q.refit_ok;
        ch.refit_gS = max(ch.refit_gS, q.refit_gS);
        ch.B_agree = ch.B_agree && q.B_agree;
        ch.nB = ch.nB + q.B;
        ch.nE = ch.nE + q.E;
        if q.B && q.ri.computed
            ri = q.ri;
            [ch, st_] = classify(ch, ri.in_event && ri.within, ri.finite, ri.err_lo, ri.err_hi, ...
                                 ri.boundary, c);
            if ~isempty(st_)
                D(end + 1, :) = {k, r, NaN, 'refit', c.target, ri.x, ri.sd, ri.vminus, ri.vplus, ...
                                 ri.lo, ri.hi, ri.Flo, ri.Fhi, ri.gap_sd, ri.width_sd, ...
                                 double(ri.boundary), st_}; %#ok<AGROW>
            end
        end
        for gi = 1:G
            if q.E(gi)
                ch.oi_ok = ch.oi_ok && q.oi_Sok(gi);
                ch.oi_bbar_diff = max(ch.oi_bbar_diff, q.oi_bbar_diff(gi));
            end
            b = q.beta(:, gi);
            if q.missing(gi) || q.dense(gi) || ~any(b ~= 0), continue; end
            t = q.t(:, gi);
            try
                out = si_sced(Z, F, b, st.lam, st.kap, t);
            catch
                ch.si_errors = ch.si_errors + 1;
                continue;
            end
            Sx = find(b ~= 0);
            Nx = find(b == 0);
            ch.order = ch.order && issorted(out.S) && isequal(out.S(:), Sx);
            full = zeros(st.p, 1);
            full(Sx) = out.bbar;
            [~, g2] = fg_loss_grad(full, Z, F);
            ch.si_refit_gS = max(ch.si_refit_gS, max(abs(g2(Sx))));
            % the helper with the statistic, covariance and constraints of SI_SCED
            [~, gb] = fg_loss_grad(b, Z, F);
            Wx = [b(Sx) - gb(Sx) ./ t(Sx); gb(Nx)];
            Sig = fixedR_cov(Z, F, Sx, out.bbar);
            mx = numel(Sx);
            lk = st.lam * st.kap;
            o = fixedR_si(Wx, Sig, mx, sign(b(Sx)), true(mx, 1), lk ./ t(Sx), lk, c.alpha, ...
                          1:mx, c.tol_event);
            d = [dif(o.x, out.W), dif(o.sd, out.se), dif(o.vminus, out.vminus), ...
                 dif(o.vplus, out.vplus), dif(o.lo, out.lo), dif(o.hi, out.hi), ...
                 dif(o.pval, out.pval), dif(o.pval_naive, out.pval_naive), ...
                 dif(o.naive_lo, out.naive_lo), dif(o.naive_hi, out.naive_hi)];
            ch.helper_diff = max([ch.helper_diff, d]);
            ch.inev_mismatch = ch.inev_mismatch + (o.in_event ~= out.in_event);
            for i = 1:mx                   % validity as in Section S3.18, then the endpoint check
                gap = min(o.x(i) - o.vminus(i), o.vplus(i) - o.x(i)) / o.sd(i);
                wid = (o.vplus(i) - o.vminus(i)) / o.sd(i);
                within = o.x(i) >= o.vminus(i) - c.tol_trunc && o.x(i) <= o.vplus(i) + c.tol_trunc;
                fin = isfinite(o.lo(i)) && isfinite(o.hi(i)) && o.lo(i) <= o.hi(i);
                bnd = within && (gap < c.tol_boundary || wid < c.tol_boundary);
                elo = abs(o.Flo(i) - (1 - c.alpha / 2));
                ehi = abs(o.Fhi(i) - c.alpha / 2);
                [ch, st_] = classify(ch, o.in_event && within, fin, elo, ehi, bnd, c);
                if ~isempty(st_)
                    D(end + 1, :) = {k, r, gi, 'fit', Sx(i), o.x(i), o.sd(i), o.vminus(i), ...
                                     o.vplus(i), o.lo(i), o.hi(i), o.Flo(i), o.Fhi(i), gap, wid, ...
                                     double(bnd), st_}; %#ok<AGROW>
                end
            end
            ch.nfits = ch.nfits + 1;
            ch.ninv = ch.ninv + mx;
        end
    end
    clear restore;
    P.Q{k} = Q;
    P.chk{k} = ch;
    ok = struct('starts', ch.starts, 'order', ch.order, ...
                'refit', ch.refit_ok && ch.refit_gS <= c.tol_refit, ...
                'B_agree', ch.B_agree, 'E_refit', ch.oi_ok && ch.oi_bbar_diff <= c.tol_check, ...
                'helper', ch.helper_diff <= c.tol_check && ch.inev_mismatch == 0, ...
                'endpoints', ch.npiv_away == 0);
    f = fieldnames(ok);
    for i = 1:numel(f)
        if ~ok.(f{i})
            fail{end + 1} = sprintf('setting %d (n = %d, p = %d): check %s failed', k, st.n, st.p, f{i}); %#ok<AGROW>
        end
    end
    rows(k, :) = {k, st.n, st.p, sidx, R, ch.starts, mat2str(unique(ch.init_used)), ch.order, ...
                  ch.refit_ok, ch.refit_gS, ch.si_refit_gS, ch.B_agree, ch.nB, ch.nE(1), ch.nE(end), ...
                  ch.oi_bbar_diff, ch.nfits, ch.ninv, ch.helper_diff, ch.inev_mismatch, ...
                  ch.nviol, ch.nfail, ch.nvalid, ch.npiv, ch.npiv - ch.npiv_away, ch.npiv_away, ...
                  ch.err_away, ch.si_errors, all(cellfun(@(x) x, struct2cell(ok)))};
    fprintf(['preflight setting %d (n = %d, p = %d): %d fits and %d intervals compared with SI_SCED, ', ...
             'largest difference %.3g; event violations %d, inversion failures %d, valid %d; ', ...
             'endpoint-check failures %d (%d near the boundary), largest endpoint error away from ', ...
             'the boundary %.3g; B in %d, E in %s\n'], k, st.n, st.p, ch.nfits, ch.ninv, ...
            ch.helper_diff, ch.nviol, ch.nfail, ch.nvalid, ch.npiv, ch.npiv - ch.npiv_away, ...
            ch.err_away, ch.nB, mat2str(ch.nE));
end
hdr = {'setting', 'n', 'p', 'stream', 'replications', 'identical_starts', 'init_used', 'index_order', ...
       'refit_converged', 'refit_score_max', 'si_refit_score_max', 'B_same_both_gamma', 'B_count', ...
       'E_count_gamma1', 'E_count_gamma2', 'E_refit_difference_max', 'fits_compared', ...
       'intervals_compared', 'helper_vs_si_sced_max_difference', 'in_event_mismatches', ...
       'event_violations', 'inversion_failures', 'valid_intervals', 'endpoint_check_failures', ...
       'endpoint_check_failures_near_boundary', 'endpoint_check_failures_away_from_boundary', ...
       'endpoint_error_max_away_from_boundary', 'si_sced_errors', 'pass'};
fixedR_csv(fullfile(c.out, 'fixedR_preflight.csv'), hdr, rows);
fixedR_csv(fullfile(c.out, 'fixedR_preflight_endpoints.csv'), {'setting', 'replication', 'gamma_index', ...
           'interval', 'coordinate', 'W', 'sd', 'V_minus', 'V_plus', 'lower', 'upper', 'F_at_lower', ...
           'F_at_upper', 'gap_sd', 'width_sd', 'near_boundary', 'status'}, D);
save(fullfile(c.res, 'preflight.mat'), 'P', 'c', 'D');
L = preflight_notes(c, fail);
fid = fopen(fullfile(c.out, 'fixedR_preflight_notes.txt'), 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
if ~isempty(fail)
    error('fixedR_preflight:fail', 'preflight failed:\n%s', strjoin(fail, '\n'));
end
fprintf('preflight passed (%s)\n', fullfile(c.out, 'fixedR_preflight.csv'));
end


function [ch, status] = classify(ch, inside, fin, elo, ehi, bnd, c)
% one interval of the preflight: validity as in Section S3.18, then the endpoint check of a valid
% interval; status names an exception ('' for a valid interval whose endpoints pass)
status = '';
if ~inside
    ch.nviol = ch.nviol + 1;
    status = 'event violation';
    return;
end
if ~fin
    ch.nfail = ch.nfail + 1;
    status = 'inversion failure';
    return;
end
ch.nvalid = ch.nvalid + 1;
if ~bnd, ch.err_away = max([ch.err_away, elo, ehi]); end
if elo <= c.tol_pivot && ehi <= c.tol_pivot, return; end
ch.npiv = ch.npiv + 1;
if bnd
    status = 'endpoint check near boundary';
else
    ch.npiv_away = ch.npiv_away + 1;
    status = 'endpoint check away from boundary';
end
end


function d = dif(u, v)
% largest absolute difference, equal infinities counting as 0
u = u(:);  v = v(:);
if numel(u) ~= numel(v), d = Inf; return; end
same = (u == v) | (isnan(u) & isnan(v));
e = abs(u - v);
e(same) = 0;
d = max([0; e]);
end


function L = preflight_notes(c, fail)
L = {'Fixed-tuning study (condition (R) of Theorem 3): preflight and interface notes', ...
     sprintf('Date: %s; MATLAB %s (%s)', datestr(now, 31), version(), computer()), ''}; %#ok<TNOW1,DATST>
if isempty(fail)
    L{end + 1} = 'All preflight checks passed (fixedR_preflight.csv).';
else
    L = [L, {'Preflight checks that failed:'}, fail];
end
L = [L, {'', 'Interface notes (how the design of Supplementary Section S3.18 is carried out by the code):', ...
  ['1. PSH_NEWTON returns no convergence flag. A refit counts as converged when it is finite and ', ...
   sprintf('max_{j in S} |g_j(bbar)| <= %g, the test SCED_INIT applies to the unpenalized estimate.', c.tol_refit)], ...
  ['2. SI_SCED forms the statistic at the output, W = (b_S - g_S(b)./t_S, g_N(b)) with t = info.t, ', ...
   'and tests the event with non-strict inequalities and slack tolerance 1e-9. The refit interval ', ...
   'uses Wbar = (bbar_S, g_N(bbar)) with t0 = 1 (g_S(bbar) = 0); B itself uses the strict ', ...
   'inequality for S and <= for N, without tolerance, as in the design.'], ...
  ['3. SCED_FIT reports info.t, the step parameter of the last screening of each block; with ', ...
   'full-coordinate updates all components are equal.'], ...
  ['4. SCED_INIT(''auto'', 1) uses the unpenalized estimate when p <= n1 and its Newton iteration ', ...
   'converges, otherwise the relaxed lasso; the rule used is recorded (init_used = 1: unpenalized).'], ...
  ['5. lambda_n = log(0.55 n) is fixed within a setting, instead of log(n0) of SCED_SIM; ', ...
   'kappa_np = a_np/lambda_n, so lambda*kappa equals a_np up to rounding.'], ...
  ['6. CALIBRATE_TAU simulates only (Z1, Z2, Z6); their law is the same for p = 10 and 40, ', ...
   'so one tau_C serves all settings (checked: the two calibrations agree).'], ...
  ['7. GEN_CR_DATA draws from the global stream; each replication sets the global stream to ', ...
   'its substream, as SCED_SIM does.'], ...
  ['8. A fit is unclassifiable when the refit failed (B undefined), SCED_FIT failed (missing ', ...
   'output) or the fit was abandoned by the size cap (E undefined); nonconvergence and ', ...
   'line-search failures are recorded separately and do not make a fit unclassifiable.'], ...
  ['9. SI_SCED refits on the selected set itself; on E this refit coincides with the refit on S ', ...
   '(checked).'], ...
  ['10. Validity follows the design: the statistic satisfies its selection event and lies in its ', ...
   'truncation region, and the endpoints are finite and ordered. The solver stops at a ', ...
   'tolerance, not at an exact fixed point, so the statistic of a fit can violate the event ', ...
   'inequalities of SI_SCED slightly. SI_SCED still inverts the truncated-normal distribution ', ...
   'function then, but with the statistic outside [V-, V+] that function is 0 or 1 for every ', ...
   'mu and the root search stops at the end of its widened bracket (endpoints of about 1e16 in ', ...
   'absolute value, or infinite). Such intervals are event violations, not inversion failures.'], ...
  ['11. Diagnostic, not part of validity: at every finite endpoint of a valid interval the ', ...
   'distribution function is compared with its level, 1 - alpha/2 (lower) or alpha/2 (upper). ', ...
   'Near a truncation limit (statistic within tol_boundary standard deviations of it, or a ', ...
   'truncation region shorter than that) the endpoints lie far in the tail, where the function ', ...
   'is computed with reduced accuracy; endpoint-check failures there are reported, and one away ', ...
   'from the boundary fails the preflight.'], ...
  ['12. E uses exact nonzeros, as in the design; fits whose target estimate is nonzero but below ', ...
   sprintf('%g in magnitude are counted separately in the summary.', c.tol_tiny)], ...
  sprintf(['13. Tolerances: refit %g; event slack %g; truncation region %g (absolute); ', ...
   'constraint coefficients |.| <= 1e-14 ignored; root search widened up to 60 times; FZERO TolX ', ...
   '1e-12*sd; endpoint check %g; near boundary %g standard deviations; preflight agreement with ', ...
   'SI_SCED %g.'], c.tol_refit, c.tol_event, c.tol_trunc, c.tol_pivot, c.tol_boundary, c.tol_check)}];
end
