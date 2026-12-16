function q = fixedR_rep(c, st, Z, F)
%FIXEDR_REP  One replication of the fixed-tuning study on the data (Z, F) of setting st.
%
%   1. Initial value b0 = SCED_INIT(Z, F, 'auto', 1), as in SCED_SIM; both fits start from it.
%   2. The refit event B (fixed step t0): bbar = unpenalized refit on S padded with zeros
%      (PSH_NEWTON), g = grad l(bbar) (FG_LOSS_GRAD), B = {min_{j in S} s_j bbar_j > a/t0,
%      max_{k in N} |g_k| <= a} (FIXEDR_EVENTB).  It does not involve gamma; it is recomputed for
%      each gamma (B_gamma) as a check.
%   3. For each gamma of c.gammas: [b, info] = SCED_FIT(Z, F, b0, lam, kap, gamma^(-2), opt), the
%      solver called directly, and E = {supp(b) = S, sign(b_S) = s} with exact nonzeros of the
%      returned, non-abandoned fit.  The fit is classified when the refit converged, SCED_FIT
%      returned (no error) and the fit was not abandoned by the size cap; nonconvergence and
%      line-search failures (failure rule, info.diag.nfail > 0) are recorded separately.
%      Sensitivity: when some final-sweep t_j differs from 1, B is recomputed with t_j in place
%      of t0 in the constraints of S (Bt).
%   4. Refit interval, on B: FIXEDR_SI with (S, s), t0 and Wbar = (bbar_S, g_N(bbar)), covariance
%      FIXEDR_COV at the refit.  Output interval, on E: SI_SCED(Z, F, b, lam, kap, info.t), the
%      target located by its index in out.S.  As in Section S3.18, an interval is valid when the
%      statistic satisfies the event (slack >= -c.tol_event) and lies in [V-, V+] (tolerance
%      c.tol_trunc), and its endpoints are finite and ordered.  Diagnostics, not part of validity:
%      the truncated-normal distribution function (FIXEDR_TNCDF) at each finite endpoint against
%      its level, 1 - alpha/2 (lower) or alpha/2 (upper) (pivot_ok: both within c.tol_pivot), and
%      near-boundary intervals (statistic inside [V-, V+] within c.tol_boundary standard
%      deviations of a limit, or [V-, V+] shorter than that).
tq = tic;
p = st.p;
S = st.S;  s = st.s;  N = st.N;  m = numel(S);  jt = st.jt;
G = numel(c.gammas);
lam = st.lam;  kap = st.kap;  a = st.a;
nanG = nan(1, G);  falseG = false(1, G);
q = struct();
q.cr = 1 - F.n0 / F.n;
q.n0 = F.n0;
q.n1 = F.n1;
q.init_used = NaN;
q.b0 = nan(p, 1);
q.refit_ok = false;  q.refit_iter = NaN;  q.refit_gS = NaN;  q.refit_err = '';
q.bbarS = nan(m, 1);  q.gN_max = NaN;
q.B = false;  q.B_mact = NaN;  q.B_minact = NaN;
q.B_gamma = falseG;  q.B_agree = true;
q.ri = si_empty();
q.missing = falseG;  q.fit_err = repmat({''}, 1, G);
q.dense = falseG;  q.converged = falseG;  q.iter = nanG;  q.loss = nanG;  q.kkt = nanG;
q.kkt0 = nanG;  q.kkt1 = nanG;  q.minnz = nanG;  q.df = nanG;  q.res_act = nanG;
q.beta = nan(p, G);  q.t = nan(p, G);  q.t1 = nan(p, G);  q.supp1 = false(p, G);
q.nls = nanG;  q.ntrial = nanG;  q.nre_try = nanG;  q.nre_fail = nanG;  q.nre_acc = nanG;
q.nre_coef = nanG;  q.nfail = nanG;  q.nslack = nanG;  q.tacc_max = nanG;  q.nbig = nanG;
q.lsfail = falseG;  q.classified = falseG;  q.E = falseG;
q.t_ne1 = falseG;  q.Bt = falseG;  q.Bt_changed = falseG;  q.Bt_mact = nanG;
q.out_slack = nanG;
q.oi = repmat(si_empty(), 1, G);
q.oi_Sok = falseG;  q.oi_bbar_diff = nanG;
q.time = NaN;

% 1. initial value
[b0, q.init_used] = sced_init(Z, F, c.init, c.init_ratio);
q.b0 = b0;

% 2. the refit event B at the fixed step t0
rf = fixedR_refit(Z, F, S, c.tol_refit);
q.refit_ok = rf.ok;  q.refit_iter = rf.iter;  q.refit_gS = rf.gS;  q.refit_err = rf.err;
q.bbarS = rf.bbar(S);
if rf.ok
    q.gN_max = max(abs(rf.g(N)));
    [q.B, q.B_mact, q.B_minact] = fixedR_eventB(rf.bbar, rf.g, S, s, a, c.t0 * ones(m, 1));
end

% 4a. refit interval on B
if q.B
    Wbar = [rf.bbar(S); rf.g(N)];
    Sig = fixedR_cov(Z, F, S, rf.bbar(S));
    o = fixedR_si(Wbar, Sig, m, s, true(m, 1), (a / c.t0) * ones(m, 1), a, c.alpha, jt, c.tol_event);
    q.ri = si_fill(o, 1, c);
end

% 3. the fits
opt = struct('blocks', {{(1:p)'}}, 't0', c.t0, 'tol', c.tol, 'kkt_tol', c.kkt_tol, ...
             'maxit', c.maxit, 'df_max', max(10, floor(F.n1 / 2)));
for gi = 1:G
    gm = c.gammas(gi);
    th = gm ^ (-2);
    % B again: it does not depend on gamma
    rg = fixedR_refit(Z, F, S, c.tol_refit);
    if rg.ok
        q.B_gamma(gi) = fixedR_eventB(rg.bbar, rg.g, S, s, a, c.t0 * ones(m, 1));
    end
    if rg.ok ~= rf.ok || q.B_gamma(gi) ~= q.B || ~isequal(rg.bbar, rf.bbar)
        q.B_agree = false;
    end
    try
        [b, info] = sced_fit(Z, F, b0, lam, kap, th, opt);
    catch err
        q.missing(gi) = true;
        q.fit_err{gi} = err.message;
        continue;
    end
    q.beta(:, gi) = b;
    q.dense(gi) = info.dense;
    q.converged(gi) = info.converged;
    q.iter(gi) = info.iter;
    q.loss(gi) = info.loss;
    q.kkt(gi) = info.kkt;
    q.kkt0(gi) = info.kkt0;
    q.kkt1(gi) = info.kkt1;
    q.minnz(gi) = info.minnz;
    q.t(:, gi) = info.t;
    q.t1(:, gi) = info.t1;
    q.supp1(:, gi) = info.supp1;
    dg = info.diag;
    q.nls(gi) = dg.nls;  q.ntrial(gi) = dg.ntrial;  q.nre_try(gi) = dg.nre_try;
    q.nre_fail(gi) = dg.nre_fail;  q.nre_acc(gi) = dg.nre_acc;  q.nre_coef(gi) = dg.nre_coef;
    q.nfail(gi) = dg.nfail;  q.nslack(gi) = dg.nslack;  q.tacc_max(gi) = dg.tacc_max;
    q.nbig(gi) = dg.nbig;
    q.lsfail(gi) = dg.nfail > 0;
    nz = find(b ~= 0);
    q.df(gi) = numel(nz);
    % active-coordinate residual ||grad_{nz} Q(b)||_2 and the slack of (13) at the output
    [~, gb] = fg_loss_grad(b, Z, F);
    r = gb(nz) + lam * sced_dpsi(abs(b(nz)), kap, th) .* sign(b(nz));
    q.res_act(gi) = norm(r);
    z0 = find(b == 0);
    tt = info.t(:);
    sl = [sign(b(nz)) .* (b(nz) - gb(nz) ./ tt(nz)) - lam * kap ./ tt(nz); lam * kap - abs(gb(z0))];
    if ~isempty(sl), q.out_slack(gi) = min(sl); end
    q.classified(gi) = rf.ok && ~info.dense;
    if info.dense, continue; end
    q.E(gi) = isequal(nz(:), S) && all(sign(b(S)) == s);
    % sensitivity of B to the final-sweep step parameters
    q.t_ne1(gi) = any(info.t ~= 1);
    if rf.ok
        if q.t_ne1(gi)
            [q.Bt(gi), q.Bt_mact(gi)] = fixedR_eventB(rf.bbar, rf.g, S, s, a, info.t(S));
        else
            q.Bt(gi) = q.B;
            q.Bt_mact(gi) = q.B_mact;
        end
        q.Bt_changed(gi) = q.Bt(gi) ~= q.B;
    end
    % 4b. output interval on E
    if q.E(gi)
        out = si_sced(Z, F, b, lam, kap, info.t);
        q.oi_Sok(gi) = isequal(out.S(:), S);
        jo = find(out.S == c.target);
        if q.oi_Sok(gi) && numel(jo) == 1
            if rf.ok, q.oi_bbar_diff(gi) = max(abs(out.bbar(:) - rf.bbar(S))); end
            o = struct('in_event', out.in_event, 'slack_min', NaN, 'x', out.W(jo), ...
                       'sd', out.se(jo), 'vminus', out.vminus(jo), 'vplus', out.vplus(jo), ...
                       'lo', out.lo(jo), 'hi', out.hi(jo), 'pval', out.pval(jo), ...
                       'pval_naive', out.pval_naive(jo), 'naive_lo', out.naive_lo(jo), ...
                       'naive_hi', out.naive_hi(jo), 'Flo', NaN, 'Fhi', NaN);
            if isfinite(o.lo), o.Flo = fixedR_tncdf(o.x, o.lo, o.sd, o.vminus, o.vplus); end
            if isfinite(o.hi), o.Fhi = fixedR_tncdf(o.x, o.hi, o.sd, o.vminus, o.vplus); end
            q.oi(gi) = si_fill(o, 1, c);
        end
    end
end
q.time = toc(tq);
end


function e = si_empty()
% fields of one interval (NaN / false when not computed)
e = struct('computed', false, 'x', NaN, 'sd', NaN, 'vminus', NaN, 'vplus', NaN, 'lo', NaN, ...
           'hi', NaN, 'pval', NaN, 'pval_naive', NaN, 'naive_lo', NaN, 'naive_hi', NaN, ...
           'Flo', NaN, 'Fhi', NaN, 'err_lo', NaN, 'err_hi', NaN, 'gap_sd', NaN, 'width_sd', NaN, ...
           'boundary', false, 'in_event', false, 'slack_min', NaN, 'within', false, ...
           'finite', false, 'pivot_ok', false, 'valid', false, 'cover', false);
end


function e = si_fill(o, i, c)
% interval i of the output of FIXEDR_SI (or the corresponding fields of SI_SCED).  Validity, as
% in Section S3.18: the statistic satisfies the event (in_event) and lies in [V-, V+] (within), and
% the endpoints are finite and ordered (finite); valid = all three, cover = valid and
% lo <= 0 <= hi.  Diagnostics: err_lo and err_hi = |F(x; endpoint) - level| (pivot_ok: finite
% and both within c.tol_pivot); gap_sd and width_sd = distance of the statistic from the nearer
% truncation limit (negative outside [V-, V+]) and length of [V-, V+], in standard deviations;
% boundary = within and gap_sd or width_sd below c.tol_boundary.
e = si_empty();
e.computed = true;
e.x = o.x(i);  e.sd = o.sd(i);  e.vminus = o.vminus(i);  e.vplus = o.vplus(i);
e.lo = o.lo(i);  e.hi = o.hi(i);  e.pval = o.pval(i);  e.pval_naive = o.pval_naive(i);
e.naive_lo = o.naive_lo(i);  e.naive_hi = o.naive_hi(i);  e.Flo = o.Flo(i);  e.Fhi = o.Fhi(i);
e.err_lo = abs(e.Flo - (1 - c.alpha / 2));
e.err_hi = abs(e.Fhi - c.alpha / 2);
e.gap_sd = min(e.x - e.vminus, e.vplus - e.x) / e.sd;
e.width_sd = (e.vplus - e.vminus) / e.sd;
e.in_event = logical(o.in_event);
e.slack_min = o.slack_min;
e.within = e.x >= e.vminus - c.tol_trunc && e.x <= e.vplus + c.tol_trunc;
e.boundary = e.within && (e.gap_sd < c.tol_boundary || e.width_sd < c.tol_boundary);
e.finite = isfinite(e.lo) && isfinite(e.hi) && e.lo <= e.hi;
e.pivot_ok = e.finite && e.err_lo <= c.tol_pivot && e.err_hi <= c.tol_pivot;
e.valid = e.in_event && e.within && e.finite;
e.cover = e.valid && e.lo <= 0 && 0 <= e.hi;
end
