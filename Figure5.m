function Figure5(mode)
%FIGURE5  Figure 5: SCED coefficient paths over kappa, and the path summaries of Section 3.3.
%
%   Figure5            writes output/figure5_paths_kappa.pdf and output/figure45_paths_summary.csv
%   Figure5('check')   the same on 2 data sets, n = 300 (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'sced', paper_cell_ids('paths'));
paths_figure(o.sim, 'kappa', fullfile(o.out, 'figure5_paths_kappa.pdf'));
paths_summary(o.sim, fullfile(o.out, 'figure45_paths_summary.csv'));
end
