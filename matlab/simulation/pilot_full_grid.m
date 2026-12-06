function [gamma_grid, kappa_grid] = pilot_full_grid()
%PILOT_FULL_GRID  The full (gamma, kappa) grid fitted in the pilot study (RUN_PILOT_CELL); the
%   candidate sets compared in Table S6 (TableS6.m) are subsets of it.
gamma_grid = logspace(log10(5e-4), log10(0.02), 6);
kappa_grid = [0.01 0.02 0.03 0.05 0.07 0.10 0.15 0.20];
end
