function k = pretest_kappa_grid()
%PRETEST_KAPPA_GRID  Values of kappa fitted on the pre-test data (RUN_PRETEST_CELL); the
%   candidate set of a tuning rule with upper limit kappa_max (TUNED_RULES, RUN_TUNED_CELL) is
%   gamma (the 4 values of the paper) x the values up to kappa_max.  The first five values are the
%   kappa values of the paper.
k = [0.01 0.02 0.03 0.05 0.07 0.10 0.15 0.20 0.30];
end
