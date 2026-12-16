function [v, x, e] = review_row(d, ce)
%REVIEW_ROW  One row of the fit diagnostics (FITDIAGNOSTICS, Supplementary Section S3.17) from the
%   results of RUN_REVIEW_CELL for one cell.
%
%   [v, x, e] = REVIEW_ROW(d, ce)     d = load(<tag>_review.mat), ce = load(<tag>_cert.mat)
%     v (1 x 9), the columns of the table:
%       Ebar     % of data sets in which the refit on the true active set S satisfies the
%                inequalities (13) at the pair chosen by the default rule (step parameter t0 = 1)
%       Ebar\E   % of these data sets in which the default rule selected another model (or S
%                with other signs): the empirical counterpart of condition (R) of Theorem 3
%       All      the same over every pair of the candidate set: % of the (data set, pair)
%                combinations with the inequalities at that pair in which the fit at that pair
%                selected another model (abandoned fits left out)
%       Re-ent.  number of fits (of N x 20) in which a trial update re-entered a zero coefficient
%       Acc.     number of fits in which such a step was accepted
%       Fail     number of fits in which the failure rule of the line search was invoked
%       Init     % of data sets whose initial value contains S
%       Memb.    % of the data sets in which the default rule selected S with its signs at a pair
%                in the window of Proposition 5 whose estimate lies in a ball around the refit on
%                which Proposition 5(c) applies: radius r2 = max(r, ||beta_hat - refit||_2), with
%                r the smallest radius of (W1), and mu_{r2} = exp(-2 K r2) c - lam Psi2(D - r2) > 0
%                (the ball contains the certified solution, at distance <= rho_r < r from the refit)
%       Bound    the largest bound ||grad_S Q(beta_hat)||_2 / mu_{r2} of Proposition 5(c) on the
%                distance of the estimate from the certified solution in these data sets, times 1000
%     x (1 x 12), counts for pooling: [data sets with Ebar, of them not selected, fits with Ebar,
%       of them not selected, fits, fits with a re-entry trial, with an accepted re-entry, with a
%       failure, data sets of Memb., of them members, data sets with the default rule selecting
%       S without Ebar, data sets with a chosen pair]
%     e (struct), further quantities for the .csv file and the text: largest number of selected
%       covariates of a fit that was not abandoned (dfmax), abandoned fits (ndense), fits with a
%       step accepted only through the rounding allowance (nslack) or with t >= 1024 t_start
%       (nbig), largest accepted t (tmax), at the chosen pair: accepted re-entries (re_chosen)
%       and failures (fail_chosen), steps accepted only through the rounding allowance
%       (slack_chosen, number of data sets), largest zero-coefficient KKT violation
%       (kkt0_chosen), number of outputs whose observed statistic violates (13) (nout) with the
%       replications, kinds and slacks (out_rep, out_kind, out_slack), the medians and largest
%       values of the residual,
%       of the distance relative to r and the smallest margin of the zero conditions (Memb.
%       data sets), the number of these data sets whose estimate lies within r itself of the refit
%       (memb_strict_n) and the values of Bound (bound2_vals), the median and largest size of
%       supp(beta_init) union S.
N = d.N;
ch = d.chosen(1:N);
use = ch > 0;
eb = false(1, N);  ex = false(1, N);
for r = find(use)
    eb(r) = d.ebar(r, ch(r));
    ex(r) = d.exact(r, ch(r));
end
nd = ~d.dense(1:N, :);
EB = d.ebar(1:N, :) & nd;
EX = d.exact(1:N, :);
v = nan(1, 9);
v(1) = 100 * mean(eb(use));
if any(eb), v(2) = 100 * mean(~ex(eb)); end
if any(EB(:)), v(3) = 100 * mean(~EX(EB)); end
v(4) = sum(d.nre_try(:) > 0);
v(5) = sum(d.nre_acc(:) > 0);
v(6) = sum(d.nfail(:) > 0);
v(7) = 100 * mean(d.init_cont(1:N));
iu = d.id_use(1:N);
memb = d.id_dist(1:N) < d.id_r(1:N);                 % within the smallest radius of (W1)
% Proposition 5(c) on the ball of radius r2 = max(r, distance) around the refit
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
x = [sum(eb), sum(eb & ~ex), sum(EB(:)), sum(~EX(EB)), numel(d.nre_try), v(4), v(5), v(6), ...
     sum(iu), sum(memb2), sum(use & ex & ~eb), sum(use)];
e = struct();
dfn = d.df(1:N, :);
e.dfmax = max(dfn(nd));
e.ndense = sum(~nd(:));
e.nslack = sum(d.nslack(:) > 0);
e.nbig = sum(d.nbig(:) > 0);
e.tmax = max(d.tacc_max(:));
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
