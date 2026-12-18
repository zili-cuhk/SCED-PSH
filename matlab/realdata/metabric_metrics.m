function M = metabric_metrics(time, status, strata, P, t)
%METABRIC_METRICS  Brier score and AUC for the event of interest at horizon t.
%
%   M = METABRIC_METRICS(time, status, strata, P, t)
%     P   n x m predicted cumulative incidences at t, one column per model
n = numel(time);
F = fg_prepare(time, double(status > 0), status, strata);
cas = time <= t & status == 1;
cmp = time <= t & status == 2;
alive = time > t;
w = zeros(n, 1);
evt = cas | cmp;
w(evt) = 1 ./ F.Gleft(F.gs(evt));
if any(alive)
    k1 = find(F.ux > t, 1);
    w(alive) = 1 ./ F.Gleft(k1 + F.K * (F.strata(alive) - 1));
end
m = size(P, 2);
M = struct('brier', sum(w .* (double(cas) - P) .^ 2, 1) / n, 'auc', zeros(1, m), ...
           'ncase', sum(cas), 'nctrl', sum(cmp | alive), 'ncens', sum(~evt & ~alive));
ctl = cmp | alive;
wc = w(cas);
wn = w(ctl);
for j = 1:m
    pc = P(cas, j);
    pn = P(ctl, j)';
    C = double(pc > pn) + 0.5 * double(pc == pn);
    M.auc(j) = (wc' * C * wn) / (sum(wc) * sum(wn));
end
end
