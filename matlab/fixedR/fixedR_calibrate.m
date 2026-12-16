function cal = fixedR_calibrate(c)
%FIXEDR_CALIBRATE  tau_C of the censoring times C ~ U(0, tau_C) for 45% censoring.
%
%   CALIBRATE_TAU bisects on one sample of c.nbig = 200,000 observations drawn from its private
%   mt19937ar stream with seed c.seed_cal (separate from the streams of the data sets).  It
%   simulates only the covariates with a nonzero coefficient, (Z1, Z2, Z6), whose joint law is the
%   same for p = 10 and p = 40; the calibration is run for both and the two values must agree.
%   The censoring rate on the calibration sample is recomputed from the same draws.
%   Saved: c.res/tau.mat (cal) and c.out/fixedR_tau.csv.
if ~exist(c.res, 'dir'), mkdir(c.res); end
if ~exist(c.out, 'dir'), mkdir(c.out); end
ps = unique(c.settings(:, 2))';
taus = zeros(size(ps));
rates = zeros(size(ps));
for i = 1:numel(ps)
    st = fixedR_setting(c, find(c.settings(:, 2) == ps(i), 1));
    taus(i) = calibrate_tau(st.Beta, st.Beta2, c.model, c.p0, st.Sigma, c.target_cr, c.nbig, c.seed_cal);
    rates(i) = cal_rate(st.Beta, st.Beta2, c.p0, st.Sigma, taus(i), c.nbig, c.seed_cal);
end
if any(taus ~= taus(1))
    error('fixedR_calibrate:tau', 'tau_C differs between p = 10 and p = 40: %s', mat2str(taus, 17));
end
cal = struct('tau', taus(1), 'target', c.target_cr, 'rate_calibration_sample', rates(1), ...
             'nbig', c.nbig, 'seed', c.seed_cal, 'ps', ps, 'taus', taus, 'rates', rates, ...
             'matlab', version(), 'computer', computer(), 'date', datestr(now, 31)); %#ok<TNOW1,DATST>
save(fullfile(c.res, 'tau.mat'), 'cal');
fixedR_csv(fullfile(c.out, 'fixedR_tau.csv'), ...
           {'tau_C', 'target_censoring', 'censoring_calibration_sample', 'n_calibration', 'seed', ...
            'tau_p10', 'tau_p40'}, {cal.tau, cal.target, cal.rate_calibration_sample, cal.nbig, ...
            cal.seed, taus(1), taus(end)});
fprintf('tau_C = %.10g (target %.2f; censoring on the calibration sample %.5f)\n', cal.tau, ...
        cal.target, cal.rate_calibration_sample);
end


function rate = cal_rate(beta1, beta2, p0, Sigma, tau, nbig, seed)
% P(T > C) on the calibration sample of CALIBRATE_TAU (the same draws in the same order).
s = RandStream('mt19937ar', 'Seed', seed);
S = find(beta1(:) ~= 0 | beta2(:) ~= 0);
Zs = randn(s, nbig, numel(S)) * chol(Sigma(S, S));
eta1 = Zs * beta1(S);
eta2 = Zs * beta2(S);
U1 = rand(s, nbig, 1); U2 = rand(s, nbig, 1); U3 = rand(s, nbig, 1);
e1 = exp(eta1);
P1 = 1 - (1 - p0) .^ e1;
c1 = U1 < P1;
T = zeros(nbig, 1);
T(c1)  = -log(1 - (1 - (1 - U2(c1) .* P1(c1)) .^ (1 ./ e1(c1))) / p0);
T(~c1) = -log(1 - U2(~c1)) ./ exp(eta2(~c1));
rate = mean(T > tau * U3);
end
