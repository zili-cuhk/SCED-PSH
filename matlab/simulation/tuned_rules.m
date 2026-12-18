function [rule, T] = tuned_rules(a)
%TUNED_RULES  SCED's tuning rule for one setting, chosen on its pre-test data (TUNED_CHOICE).
%
%   [rule, T] = TUNED_RULES(a)    a: results of RUN_PRETEST_CELL
R = tuning_grid('SCED');
n = a.n;  p = a.p;
loss = a.path_loss;  df = a.path_df;
usable = isfinite(a.path_ic);
kap = a.path_kappa(:);
N = size(loss, 2);
H = numel(R.h);  C = numel(R.xi);
FP = nan(H, C, N);  FN = nan(H, C, N);
for i = 1:H
    in = kap <= R.h(i) + 1e-12;
    for c = 1:C
        xi = R.xi(c);
        if isnan(xi), xi = log(n) / (2 * log(p)); end
        crit = sced_ebic(loss, df, n, p, xi);
        crit(~usable | ~in(:, ones(1, N))) = Inf;
        for j = 1:N
            k = tune_choice(crit(:, j));
            if k > 0
                FP(i, c, j) = a.path_fp(k, j);
                FN(i, c, j) = a.path_fn(k, j);
            end
        end
    end
end
[rule, T] = tuned_choice(R, FP, FN);
end

function k = tune_choice(c)
% index chosen by the rule of SCED_TUNE (0 if no grid point is usable)
k = 0;  best = Inf;
for j = 1:numel(c)
    if ~isfinite(c(j)), continue; end
    if c(j) < best - 1e-12
        best = c(j);  k = j;
    end
end
end
