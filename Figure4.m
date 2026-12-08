function Figure4(mode)
%FIGURE4  Figure 4 of the paper: SCED coefficient paths over gamma from 1e-4 to 0.01 (log
%   scale), kappa held at its selected value, for the active beta_1 and the inactive beta_3;
%   Case A, p = 10, rho = 0.25, 25% censoring, n = 300 and 500, the data sets of Table 1; one
%   orange line per data set, their average in green, the candidate values of gamma shaded.
%
%   Figure4            writes output/figure4_paths_gamma.pdf
%   Figure4('check')   the same code on 2 data sets, n = 300 only (results/check)
%
%   Computation: RUN_PATHS_CELL in cells 45-46 of PAPER_CELLS (shared with Figure 5); about a
%   minute from scratch.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'sced', paper_cell_ids('paths'));
paths_figure(o.sim, 'gamma', fullfile(o.out, 'figure4_paths_gamma.pdf'));
end
