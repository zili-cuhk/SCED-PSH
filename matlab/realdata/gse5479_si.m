function r = gse5479_si(clin, G, time, status, gamma, kappa)
%GSE5479_SI  Selective inference for the main GSE5479 analysis (Section 4, Table 4): SCED at the
%   selected (gamma, kappa) of GSE5479_FIT, refitted from the same initial value with the same
%   settings (the same estimate), then SI_SCED with the clinical covariates unpenalized: naive and
%   selective 95% intervals and p-values for the clinical covariates and the selected probes,
%   conditional on the selection event of the KKT screening at (gamma, kappa), treated as fixed.
%   r.S (columns of [clin, G] in the model: clin first), r.sel (selected columns of G), r.W,
%   r.bbar, r.se, r.naive_lo, r.naive_hi, r.lo, r.hi, r.pval, r.pval_naive, r.vminus, r.vplus,
%   r.in_event, r.gamma, r.kappa.
cfg = sced_default_cfg();
q = size(clin, 2);
Z = [clin, G];
p = size(Z, 2);
F = fg_prepare(time, double(status > 0), status);
pen = [false(q, 1); true(p - q, 1)];
fitopt = struct('blocks', {make_blocks(p, 10)}, 'pen', pen, 't0', cfg.t0, 'tol', cfg.tol, ...
                'kkt_tol', cfg.kkt_tol, 'maxit', 500, 'df_max', max(10, floor(F.n1 / 2)));
b0 = sced_init(Z, F, 'auto', cfg.init_ratio, pen);
lam = log(max(F.n0, 2));
[b, info] = sced_fit(Z, F, b0, lam, kappa, gamma ^ (-2), fitopt);
s = si_sced(Z, F, b, lam, kappa, info.t, pen);
sel = find(b(q + 1:end) ~= 0);
r = struct('S', s.S, 'sel', sel(:)', 'W', s.W, 'bbar', s.bbar, 'se', s.se, 'naive_lo', s.naive_lo, ...
           'naive_hi', s.naive_hi, 'lo', s.lo, 'hi', s.hi, 'pval', s.pval, 'pval_naive', s.pval_naive, ...
           'vminus', s.vminus, 'vplus', s.vplus, 'in_event', s.in_event, 'gamma', gamma, 'kappa', kappa);
end
