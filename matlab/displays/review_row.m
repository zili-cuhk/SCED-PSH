function [v, x, e] = review_row(d, ce)
%REVIEW_ROW  One row of the fit diagnostics (FITDIAGNOSTICS) from the results of one cell.
%
%   [v, x, e] = REVIEW_ROW(d, ce)    d = load(<tag>_review.mat), ce = load(<tag>_cert.mat)
%     v   the columns of the table
%     x   counts for pooling over cells
%     e   further quantities for the .csv files
N = d.N;
if isfield(d, 'inrule')
    in = d.inrule(1:N, :);
else
    in = true(N, numel(d.kidx));
end
ch = d.chosen(1:N);
use = ch > 0;
eb = false(1, N);  ex = false(1, N);
for r = find(use)
    eb(r) = d.ebar(r, ch(r));
    ex(r) = d.exact(r, ch(r));
end
nd = ~d.dense(1:N, :) & in;
EB = d.ebar(1:N, :) & nd;
EX = d.exact(1:N, :);
v = nan(1, 9);
v(1) = 100 * mean(eb(use));
if any(eb), v(2) = 100 * mean(~ex(eb)); end
if any(EB(:)), v(3) = 100 * mean(~EX(EB)); end
v(4) = sum(d.nre_try(in) > 0);
v(5) = sum(d.nre_acc(in) > 0);
v(6) = sum(d.nfail(in) > 0);
v(7) = 100 * mean(d.init_cont(1:N));
iu = d.id_use(1:N);
memb = d.id_dist(1:N) < d.id_r(1:N);
r2 = max(d.id_r(1:N), d.id_dist(1:N));
gsel = nan(1, N);
for r = find(iu), gsel(r) = d.gams(d.gidx(ch(r))); end
D = ce.D(1:N);  K = ce.K(1:N);  c = ce.c(1:N);  lm = d.lam(1:N);
u = D - r2;
ps2 = 6 * gsel .^ 2 ./ u .^ 4 .* (1 + gsel ./ u + gsel .^ 2 ./ (3 * u .^ 2));
mu2 = exp(-2 * K .* r2) .* c - lm .* ps2;
mu2(~(u > 0)) = -Inf;
memb2 = iu & mu2 > 0;
bound2 = d.id_resid(1:N) ./ mu2;
if any(iu)
    v(8) = 100 * mean(memb2(iu));
    if any(memb2), v(9) = 1e3 * max(bound2(memb2)); end
end
x = [sum(eb), sum(eb & ~ex), sum(EB(:)), sum(~EX(EB)), sum(in(:)), v(4), v(5), v(6), ...
     sum(iu), sum(memb2), sum(use & ex & ~eb), sum(use)];
e = struct();
dfn = d.df(1:N, :);
e.dfmax = max(dfn(nd));
e.ndense = sum(~nd(in));
e.nslack = sum(d.nslack(in) > 0);
e.nbig = sum(d.nbig(in) > 0);
e.tmax = max(d.tacc_max(in));
rc = zeros(1, N);  fc = zeros(1, N);  kc = nan(1, N);  sc = zeros(1, N);
for r = find(use)
    rc(r) = d.nre_acc(r, ch(r));
    fc(r) = d.nfail(r, ch(r));
    kc(r) = d.kkt0(r, ch(r));
    sc(r) = d.nslack(r, ch(r));
end
e.re_chosen = sum(rc > 0);
e.fail_chosen = sum(fc > 0);
e.slack_chosen = sum(sc > 0);
e.kkt0_chosen = max(kc(use));
neg = find(d.out_slack(1:N) < -1e-9);
e.nout = numel(neg);
e.out_rep = neg;
e.out_kind = d.out_kind(neg);
e.out_coord = d.out_coord(neg);
e.out_slack = d.out_slack(neg);
if any(iu)
    e.resid_med = median(d.id_resid(iu));
    e.resid_max = max(d.id_resid(iu));
    e.dist_rel_med = median(d.id_dist(iu) ./ d.id_r(iu));
    e.dist_rel_max = max(d.id_dist(iu) ./ d.id_r(iu));
    e.zmargin_min = min(d.id_zmargin(iu));
    e.memb_strict_pct = 100 * mean(memb(iu));
    e.bound2_med = median(bound2(memb2));
    e.dist_max = max(d.id_dist(iu));
    e.memb_strict_n = sum(memb(iu));
    e.bound2_vals = bound2(memb2);
else
    e.resid_med = NaN;  e.resid_max = NaN;  e.dist_rel_med = NaN;  e.dist_rel_max = NaN;
    e.zmargin_min = NaN;  e.memb_strict_pct = NaN;  e.bound2_med = NaN;  e.dist_max = NaN;
    e.memb_strict_n = 0;  e.bound2_vals = [];
end
e.init_size_med = median(d.init_size(1:N));
e.init_size_max = max(d.init_size(1:N));
end
