function paths_summary(res_dir, file)
%PATHS_SUMMARY  The numbers of Section 3.3 of the paper on the SCED paths of Figures 4 and 5
%   (RUN_PATHS_CELL, cells 45-46: Case A, p = 10, rho = 0.25, 25% censoring, n = 300 and 500, the
%   data sets of Table 1), written to file (.csv), one row per quantity with the values for
%   n = 300 and n = 500.  Over gamma (41 values from 1e-4 to 0.01, kappa at its selected value):
%     g_lo, g_hi           the smallest and largest path values of gamma in the candidate range
%                          [5e-4, 4.57e-3]
%     act_change_median, act_change_max   median and largest |beta_j(g_hi) - beta_j(g_lo)| over the
%                          active coefficients that are nonzero at g_lo
%     act_removed_band     data sets in which an active coefficient nonzero at g_lo is zero at a
%                          path value in the candidate range
%     act_absent_path      data sets in which an active coefficient is zero over the whole path
%     inact_removed_band   data sets in which an inactive coefficient nonzero at g_lo is zero at g_hi
%     true_model_g_lo, true_model_g_hi    data sets in which the fit at g_lo (g_hi) is the true model
%     ebic_gamma_1..4      data sets in which EBIC chose each candidate value of gamma
%     gain_inact_g1e-4     data sets in which the fit at gamma = 1e-4 has more inactive
%                          coefficients than the fit at g_lo, the lower end of the candidate range
%     beta1_mean_g0.01     average estimate of beta_1 (true value -0.5) at gamma = 0.01
%     act_removed_g0.01    data sets in which an active coefficient nonzero at g_lo is zero at 0.01
%   Over kappa (0.001 to 0.1, gamma at its selected value):
%     k95_beta3            smallest kappa from which on beta_3 is zero in at least 95% of the data sets
%     k90_all_inactive     smallest kappa from which on all inactive coefficients are zero in at
%                          least 90% of the data sets
%     act_retained_pct_k0.05, _k0.07, _k0.1   % of data sets retaining all active coefficients
%     k99_act              largest kappa up to which all active coefficients are retained in at
%                          least 99% of the data sets
%     best_kappa, best_pcorr                 the value of kappa with the largest % of data sets
%                          giving the true model (the smallest such value), and that %
%     pcorr_k0.05, pcorr_k0.07               % of data sets giving the true model at 0.05 and 0.07
%     k99_pcorr_lo, k99_pcorr_hi             smallest and largest kappa with the true model in at
%                          least 99% of the data sets (NaN if none)
%     ebic_kappa_median    median of the kappa chosen by EBIC
d = dir(fullfile(res_dir, 'cell*_paths.mat'));
if isempty(d)
    fprintf('no path results (cell*_paths.mat): %s skipped\n', file);
    return;
end
P = cell(1, numel(d));
for k = 1:numel(d), P{k} = load(fullfile(d(k).folder, d(k).name)); end
[~, o] = sort(cellfun(@(s) s.n, P));
P = P(o);
cfg = sced_default_cfg();
names = {};
vals = [];
for i = 1:numel(P)
    s = P{i};
    act = find(s.Beta ~= 0);
    inact = find(s.Beta == 0);
    N = size(s.path_gamma, 3);
    gp = s.gamma_path;
    band = find(gp >= min(cfg.gamma_grid) * (1 - 1e-9) & gp <= max(cfg.gamma_grid) * (1 + 1e-9));
    il = band(1);  ih = band(end);
    Yg = s.path_gamma;                     % p x numel(gamma_path) x N
    Yk = s.path_kappa;
    kp = s.kappa_path;
    q = struct();
    q.g_lo = gp(il);
    q.g_hi = gp(ih);
    ch = [];
    remb = 0;  absent = 0;  inrem = 0;  tl = 0;  th = 0;  gain = 0;  rem001 = 0;
    for r = 1:N
        Bl = Yg(:, il, r);  Bh = Yg(:, ih, r);
        nzl = act(Bl(act) ~= 0);
        ch = [ch; abs(Bh(nzl) - Bl(nzl))]; %#ok<AGROW>
        remb = remb + any(any(Yg(nzl, band, r) == 0, 2));
        absent = absent + any(all(Yg(act, :, r) == 0, 2));
        inrem = inrem + any(Bl(inact) ~= 0 & Bh(inact) == 0);
        tl = tl + (all(Bl(act) ~= 0) && all(Bl(inact) == 0));
        th = th + (all(Bh(act) ~= 0) && all(Bh(inact) == 0));
        gain = gain + (sum(Yg(inact, 1, r) ~= 0) > sum(Bl(inact) ~= 0));
        rem001 = rem001 + any(Yg(nzl, end, r) == 0);
    end
    q.act_change_median = median(ch);
    q.act_change_max = max(ch);
    q.act_removed_band = remb;
    q.act_absent_path = absent;
    q.inact_removed_band = inrem;
    q.true_model_g_lo = tl;
    q.true_model_g_hi = th;
    for g = 1:numel(cfg.gamma_grid)
        q.(sprintf('ebic_gamma_%d', g)) = sum(abs(s.gamma_hat - cfg.gamma_grid(g)) <= 1e-9 * cfg.gamma_grid(g));
    end
    q.gain_inact_g1e_4 = gain;
    q.beta1_mean_g0_01 = mean(squeeze(Yg(1, end, :)));
    q.act_removed_g0_01 = rem001;
    % kappa
    z3 = squeeze(Yk(3, :, :) == 0);                         % numel(kp) x N
    zi = squeeze(all(Yk(inact, :, :) == 0, 1));
    ka = squeeze(all(Yk(act, :, :) ~= 0, 1));
    tm = ka & zi;
    f3 = mean(z3, 2);  fi = mean(zi, 2);  fa = mean(ka, 2);  ft = mean(tm, 2);
    q.k95_beta3 = first_from(kp, f3 >= 0.95);
    q.k90_all_inactive = first_from(kp, fi >= 0.90);
    q.act_retained_pct_k0_05 = 100 * fa(near(kp, 0.05));
    q.act_retained_pct_k0_07 = 100 * fa(near(kp, 0.07));
    q.act_retained_pct_k0_1 = 100 * fa(near(kp, 0.1));
    j = find(fa < 0.99, 1, 'first');
    if isempty(j), q.k99_act = kp(end); elseif j == 1, q.k99_act = NaN; else, q.k99_act = kp(j - 1); end
    [bp, jb] = max(ft);
    q.best_kappa = kp(jb);
    q.best_pcorr = 100 * bp;
    q.pcorr_k0_05 = 100 * ft(near(kp, 0.05));
    q.pcorr_k0_07 = 100 * ft(near(kp, 0.07));
    j99 = find(ft >= 0.99);
    if isempty(j99), q.k99_pcorr_lo = NaN; q.k99_pcorr_hi = NaN; else, q.k99_pcorr_lo = kp(j99(1)); q.k99_pcorr_hi = kp(j99(end)); end
    q.ebic_kappa_median = median(s.kappa_hat);
    fn = fieldnames(q);
    if i == 1, names = fn; vals = nan(numel(fn), numel(P)); end
    for k = 1:numel(fn), vals(k, i) = q.(fn{k}); end
end
ns = cellfun(@(s) s.n, P);
hdr = [{'quantity'}, arrayfun(@(n) sprintf('n%d', n), ns, 'UniformOutput', false)];
write_csv(file, hdr, [names, num2cell(vals)]);
fprintf('written %s\n', file);
end


function x = first_from(kp, ok)
% smallest kappa from which on ok holds for every larger value of the path (NaN if not at the end)
ok = ok(:);
if ~ok(end), x = NaN; return; end
j = find(~ok, 1, 'last');
if isempty(j), x = kp(1); else, x = kp(j + 1); end
end


function j = near(kp, v)
[~, j] = min(abs(kp - v));
end
