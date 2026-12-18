function Table3(mode)
%TABLE3  Table 3: estimation of the active coefficients by SCED, Case A.
%
%   Table3            writes output/table3_estimation_caseA.tex and .csv
%   Table3('check')   the same on 2 replications of a few settings (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'main', paper_cell_ids('main', 'A'));
estimation_table(load_cells(o.main), false, fullfile(o.out, 'table3_estimation_caseA'));
end
