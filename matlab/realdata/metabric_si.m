function r = metabric_si(clin, G, time, status, strata, gamma, kappa)
%METABRIC_SI  Fixed-pair screen for a METABRIC analysis, as GSE5479_SI.
cfg = sced_default_cfg();
q = size(clin, 2);
Z = [clin, G];
p = size(Z, 2);
F = fg_prepare(time, double(status > 0), status, strata);
pen = [false(q, 1); true(p - q, 1)];
fitopt = struct('blocks', {make_blocks(p, 10)}, 'pen', pen, 't0', cfg.t0, 'tol', cfg.tol, ...
                'kkt_tol', cfg.kkt_tol, 'maxit', 500, 'df_max', max(10, floor(F.n1 / 2)));
b0 = sced_init(Z, F, 'auto', cfg.init_ratio, pen);
lam = log(max(F.n0, 2));
[b, info] = sced_fit(Z, F, b0, lam, kappa, gamma ^ (-2), fitopt);
w = warning('off', 'MATLAB:singularMatrix');
w2 = warning('off', 'MATLAB:nearlySingularMatrix');
restore = onCleanup(@() warning([w, w2]));  %#ok<NASGU>
s = si_sced(Z, F, b, lam, kappa, info.t, pen);
sel = find(b(q + 1:end) ~= 0);
r = struct('S', s.S, 'sel', sel(:)', 'W', s.W, 'bbar', s.bbar, 'se', s.se, 'naive_lo', s.naive_lo, ...
           'naive_hi', s.naive_hi, 'lo', s.lo, 'hi', s.hi, 'pval', s.pval, 'pval_naive', s.pval_naive, ...
           'vminus', s.vminus, 'vplus', s.vplus, 'in_event', s.in_event, 'gamma', gamma, 'kappa', kappa);
end
