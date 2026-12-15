function [v, x] = cert_row(d)
%CERT_ROW  One row of Supplementary Tables S26-S27 (explicit ranges of gamma and kappa,
%   Proposition 5 of the paper) from the results of RUN_CERT_CELL for one cell.
%
%   [v, x] = CERT_ROW(d)     d = load(<tag>_cert.mat)
%     v (1 x 9): kL and kU, the medians of the ends of the window of kappa at the smallest gamma of
%       the candidate set (common step); Window, the % of data sets in which this window is not
%       empty; gbar, the median of the largest gamma with condition (W1), times 1000; Grid, the %
%       of data sets in which some pair of the candidate set lies in its window; for the default
%       rule, the % of data sets in which its pair (gamma, kappa) lies in the window (In) and in
%       which it selected exactly the true active set (Pcorr); the same for the KKT-calibrated
%       rule with alpha = 0.05 and curvature steps (NaN when its results are missing).
%     x (1 x 8): counts for the pooled conditional rates, [in, in and exact, out, out and exact]
%       for the default rule and for the KKT-calibrated rule.
N = d.N;
k1 = d.klo(1:N, 1);
k2 = d.khi(1:N, 1);
v = nan(1, 9);
v(1) = median(k1, 'omitnan');
v(2) = median(k2, 'omitnan');
v(3) = 100 * mean(k1 < k2);
v(4) = 1e3 * median(d.gbar(1:N), 'omitnan');
v(5) = 100 * mean(reshape(any(any(d.cert_grid(:, :, 1:N), 1), 2), 1, []));
v(6) = 100 * mean(d.def_cert(1:N));
v(7) = 100 * mean(d.def_exact(1:N));
x = nan(1, 8);
x(1:4) = counts(d.def_cert(1:N), d.def_exact(1:N));
if d.have_kkt
    v(8) = 100 * mean(d.kkt_cert(1:N, 1));
    v(9) = 100 * mean(d.kkt_exact(1:N, 1));
    x(5:8) = counts(d.kkt_cert(1:N, 1)', d.kkt_exact(1:N, 1)');
end
end


function x = counts(in, ex)
in = logical(in(:));
ex = logical(ex(:));
x = [sum(in), sum(in & ex), sum(~in), sum(~in & ex)];
end
