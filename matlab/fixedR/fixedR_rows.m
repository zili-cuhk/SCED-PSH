function [rows, hdr] = fixedR_rows(d, b)
%FIXEDR_ROWS  Summary rows, one per value of gamma, of a saved batch d = load(<tag>.mat) of batch b.
%
%   Events (over the R replications of the batch): refit failures, missing outputs, size-cap
%   exclusions, nonconvergence (returned, non-abandoned fits whose stopping rule was not met),
%   line-search failures (fits in which the failure rule was used); M classified and U = R - M
%   unclassifiable; n_uv = #{1_B = u, 1_E = v} among the classified; P(B), P(E), the joint
%   discrepancy n10/M, the miss rate given B n10/(n10 + n11), the reverse discrepancy n01/M (NA
%   for a zero denominator) and, when U > 0, the bounds [n10/R, (n10 + U)/R] of the joint
%   discrepancy; replications whose B differs between the values of gamma; fits with a final-sweep
%   t_j ~= 1 and the changes of B when t_j replaces t0.
%   Intervals for beta_{1,3}: the refit interval on every occurrence of B (refit converged; it
%   does not involve gamma) and the output interval on every classified occurrence of E.  For
%   each: the number of events; the valid count m (FIXEDR_REP: statistic in the event and in
%   [V-, V+], finite ordered endpoints); the number covering 0; the coverage c = cover/m and its
%   Monte Carlo standard error sqrt(c(1 - c)/m) (NA when m = 0); event violations (statistic
%   outside the event or its truncation region) and inversion failures (statistic inside,
%   endpoints not finite or not ordered); and diagnostics of the valid intervals: near-boundary
%   intervals, endpoint-check failures (an endpoint at which the distribution function misses its
%   level by more than c.tol_pivot), those among them that are near the boundary, and the largest
%   endpoint error away from the boundary.  For the output interval also the intervals not
%   computed, and the events, valid intervals and intervals covering 0 split by the target
%   estimate: nonzero but below c.tol_tiny in magnitude ('tiny'), or not ('other').  On B and E
%   with both intervals valid (paired): the numbers covering 0 by both, by the refit interval
%   only, by the output interval only and by neither, and the median widths.
Q = d.Q;
c = d.c;
st = d.st;
R = numel(Q);
G = numel(c.gammas);
refit_ok = [Q.refit_ok]';
B = [Q.B]';
Bagree = [Q.B_agree]';
cr = [Q.cr]';
init = [Q.init_used]';
ri = [Q.ri]';
bt = nan(R, G);                                    % the target estimate of each fit
for r = 1:R, bt(r, :) = Q(r).beta(c.target, :); end
rows = {};
hdr = {};
for gi = 1:G
    g = @(f) cellfun(@(x) x(gi), {Q.(f)})';
    miss = g('missing');  dense = g('dense');  conv = g('converged');  lsf = g('lsfail');
    cls = g('classified');  E = g('E');  tne1 = g('t_ne1');  Btc = g('Bt_changed');
    oi = repmat(Q(1).oi(gi), R, 1);
    for r = 1:R, oi(r) = Q(r).oi(gi); end
    Sok = g('oi_Sok');
    M = sum(cls);
    U = R - M;
    n11 = sum(cls & B & E);  n10 = sum(cls & B & ~E);
    n01 = sum(cls & ~B & E);  n00 = sum(cls & ~B & ~E);
    if U > 0, blo = n10 / R; bhi = (n10 + U) / R; else, blo = NaN; bhi = NaN; end
    rc = B & [ri.computed]';                       % refit intervals: every occurrence of B
    Rr = ints(ri, rc);
    oe = cls & E;                                  % output intervals: classified occurrences of E
    oc = oe & Sok & [oi.computed]';
    Oo = ints(oi, oc);
    tiny = bt(:, gi) ~= 0 & abs(bt(:, gi)) < c.tol_tiny;
    Ot = ints(oi, oc & tiny);
    Ol = ints(oi, oc & ~tiny);
    pr = cls & B & E & Rr.v & Oo.v;                % paired on B and E
    rcv = [ri.cover]';  ocv = [oi.cover]';
    wr = [ri.hi]' - [ri.lo]';  wo = [oi.hi]' - [oi.lo]';
    if any(pr), mw_r = median(wr(pr)); mw_o = median(wo(pr)); else, mw_r = NaN; mw_o = NaN; end
    v = {'batch', b; 'n', st.n; 'p', st.p; 'gamma', c.gammas(gi); 'lambda', st.lam; 'a', st.a; ...
         'kappa', st.kap; 'R', R; 'censoring_mean', mean(cr); 'censoring_min', min(cr); ...
         'censoring_max', max(cr); 'init_not_unpenalized', sum(init ~= 1); ...
         'refit_failures', sum(~refit_ok); 'missing_outputs', sum(miss); ...
         'size_cap_exclusions', sum(dense); 'nonconvergence', sum(~miss & ~dense & ~conv); ...
         'line_search_failures', sum(lsf); 'M', M; 'U', U; 'n11', n11; 'n10', n10; 'n01', n01; ...
         'n00', n00; 'P_B', ratio(n10 + n11, M); 'P_E', ratio(n01 + n11, M); ...
         'joint_discrepancy_n10_M', ratio(n10, M); 'miss_rate_given_B', ratio(n10, n10 + n11); ...
         'reverse_discrepancy_n01_M', ratio(n01, M); 'joint_bound_lower_n10_R', blo; ...
         'joint_bound_upper_n10plusU_R', bhi; 'B_differs_between_gamma', sum(~Bagree); ...
         'fits_t_not_1', sum(cls & tne1); 'B_changed_with_t', sum(cls & Btc); ...
         'E_with_nonconvergence_or_ls_failure', sum(oe & (~conv | lsf))};
    v = [v; blk('refit', sum(B), Rr)]; %#ok<AGROW>
    v = [v; blk('output', sum(oe), Oo); {'output_not_computed', sum(oe & ~oc)}]; %#ok<AGROW>
    v = [v; {'output_events_target_tiny', sum(oe & tiny); 'output_m_target_tiny', Ot.m; ...
             'output_cover0_target_tiny', Ot.cov; 'output_events_target_other', sum(oe & ~tiny); ...
             'output_m_target_other', Ol.m; 'output_cover0_target_other', Ol.cov}]; %#ok<AGROW>
    v = [v; {'BE_events', n11; 'BE_paired_m', sum(pr); 'BE_both_cover', sum(pr & rcv & ocv); ...
             'BE_refit_only_covers', sum(pr & rcv & ~ocv); ...
             'BE_output_only_covers', sum(pr & ~rcv & ocv); ...
             'BE_neither_covers', sum(pr & ~rcv & ~ocv); 'BE_median_width_refit', mw_r; ...
             'BE_median_width_output', mw_o}]; %#ok<AGROW>
    if gi == 1
        hdr = v(:, 1)';
        rows = cell(G, numel(hdr));
    end
    rows(gi, :) = v(:, 2)';
end
end


function s = ints(I, sel)
% counts for the intervals I(sel) (I: column struct array of FIXEDR_REP intervals)
inside = [I.in_event]' & [I.within]';
s.v = sel & [I.valid]';
s.m = sum(s.v);
s.cov = sum(s.v & [I.cover]');
s.viol = sum(sel & ~inside);
s.fail = sum(sel & inside & ~[I.finite]');
bnd = [I.boundary]';
piv = [I.pivot_ok]';
s.bnd = sum(s.v & bnd);
s.piv = sum(s.v & ~piv);
s.piv_bnd = sum(s.v & ~piv & bnd);
e = max([I.err_lo]', [I.err_hi]');
ea = e(s.v & ~bnd);
if isempty(ea), s.err_away = NaN; else, s.err_away = max(ea); end
end


function v = blk(name, events, s)
% the columns of one interval type
[cc, se] = cov_se(s.cov, s.m);
v = {[name '_events'], events; [name '_m'], s.m; [name '_cover0'], s.cov; ...
     [name '_coverage'], cc; [name '_mcse'], se; [name '_event_violations'], s.viol; ...
     [name '_inversion_failures'], s.fail; [name '_near_boundary'], s.bnd; ...
     [name '_endpoint_check_failures'], s.piv; ...
     [name '_endpoint_check_failures_near_boundary'], s.piv_bnd; ...
     [name '_endpoint_error_max_away_from_boundary'], s.err_away};
end


function r = ratio(a, b)
if b > 0, r = a / b; else, r = NaN; end
end


function [cc, se] = cov_se(k, m)
if m > 0
    cc = k / m;
    se = sqrt(cc * (1 - cc) / m);
else
    cc = NaN;
    se = NaN;
end
end
