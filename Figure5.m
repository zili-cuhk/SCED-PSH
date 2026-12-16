function Figure5(mode)
%FIGURE5  Figure 5 of the paper: as Figure 4, with kappa from 0.001 to 0.1 and gamma held at its
%   selected value; the candidate values of kappa (0.01 to 0.07) are marked.  Also writes the
%   numbers of Section 3.3 on the paths of Figures 4 and 5 (PATHS_SUMMARY).
%
%   Figure5            writes output/figure5_paths_kappa.pdf and output/figure45_paths_summary.csv
%   Figure5('check')   the same code on 2 data sets, n = 300 only (results/check)
%
%   Computation: RUN_PATHS_CELL in cells 45-46 of PAPER_CELLS (shared with Figure 4); about a
%   minute from scratch.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'sced', paper_cell_ids('paths'));
paths_figure(o.sim, 'kappa', fullfile(o.out, 'figure5_paths_kappa.pdf'));
paths_summary(o.sim, fullfile(o.out, 'figure45_paths_summary.csv'));
end
