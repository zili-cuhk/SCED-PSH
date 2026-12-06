function e = est_metrics(b, s, t)
%EST_METRICS  BIAS, SE, ASE (SD) and CP of one coefficient over the replications in which it was
%   selected (b: 1 x N estimates, s: sandwich standard errors, t: target value).
sel = (b ~= 0);
ss = s(sel);  bb = b(sel);  ok = ~isnan(ss);
e = struct('BIAS', NaN, 'SE', NaN, 'ASE', NaN, 'ASE_SD', NaN, 'CP', NaN, 'Sel', mean(sel), ...
           'BIAS_all', mean(b) - t, 'SE_all', std(b));
if any(sel)
    e.BIAS = mean(bb) - t;
    e.SE = std(bb);
end
if any(ok)
    e.ASE = mean(ss(ok));
    e.ASE_SD = std(ss(ok));
    e.CP = mean(bb(ok) - 1.96 * ss(ok) <= t & bb(ok) + 1.96 * ss(ok) >= t);
end
end
