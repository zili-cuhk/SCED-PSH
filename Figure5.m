function Figure5(mode)
%FIGURE5  Figure 5 of the paper: as Figure 4, with kappa from 0.001 to 0.05 and gamma held at its
%   selected value.
%
%   Figure5            writes output/figure5_paths_kappa.pdf
%   Figure5('check')   the same code on 2 data sets, n = 300 only (results/check)
%
%   Computation: RUN_PATHS_CELL in cells 45-46 of PAPER_CELLS (shared with Figure 4); about a
%   minute from scratch.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'sced', paper_cell_ids('paths'));
paths_figure(o.res, 'kappa', fullfile(o.out, 'figure5_paths_kappa.pdf'));
end
