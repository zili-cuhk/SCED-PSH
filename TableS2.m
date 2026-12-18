function TableS2(mode)
%TABLES2  Supplementary Table S2: estimation of the active coefficients in the larger-dimensional
%   settings.
%
%   TableS2            writes output/tableS2_estimation_large_p.tex and .csv
%   TableS2('check')   the same on 2 replications of a few settings (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'main', paper_cell_ids('large'));
estimation_table(load_cells(o.main), true, fullfile(o.out, 'tableS2_estimation_large_p'));
end
