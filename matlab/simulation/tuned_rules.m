function [rule, T] = tuned_rules(a)
%TUNED_RULES  SCED's tuning rule for one setting, chosen on the pre-test data of that setting:
%   the rule of the main results (RUN_MAIN_CELL) and of Table S15, chosen as for every competing
%   method in Table S15 (RUN_TUNED_COMP_CELL): the rules of TUNING_GRID('SCED') and the choice of
%   TUNED_CHOICE.
%
%   [rule, T] = TUNED_RULES(a)     a: pre-test results of RUN_PRETEST_CELL (every grid point of
%                                  every pre-test data set kept)
%
%   The 30 rules are the combinations of
%     kappa_max : the candidate set is gamma (the 4 values of the paper) x the values of kappa
%                 in PRETEST_KAPPA_GRID up to kappa_max, kappa_max in {0.07 (the paper), 0.10,
%                 0.15, 0.20, 0.30};
%     criterion : the EBIC with xi = 0 (the BIC), 0.25, 0.5, 0.75 or 1 (the paper), or the
%                 criterion (9) (the EBIC with xi = log(n) / (2 log(p)), for which SCED_EBIC
%                 equals SCED_IC).
%   Each rule is applied to the same fits as SCED_TUNE would apply it (grid order kappa outer,
%   gamma inner; a grid point replaces the current choice only if its criterion is smaller by
%   more than 1e-12; abandoned dense fits are skipped; no usable fit = no model).
%
%   rule, T : as TUNED_CHOICE (rule.value = kappa_max, rule.xi = NaN for (9)).
R = tuning_grid('SCED');
n = a.n;  p = a.p;
loss = a.path_loss;  df = a.path_df;
usable = isfinite(a.path_ic);            % abandoned (dense) fits have an infinite criterion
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
