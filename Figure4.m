function Figure4(mode)
%FIGURE4  Figure 4: SCED coefficient paths over gamma.
%
%   Figure4            writes output/figure4_paths_gamma.pdf
%   Figure4('check')   the same on 2 data sets, n = 300 (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'sced', paper_cell_ids('paths'));
paths_figure(o.sim, 'gamma', fullfile(o.out, 'figure4_paths_gamma.pdf'));
end
