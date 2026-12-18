function Table1(mode)
%TABLE1  Table 1: selection results for the PSH model, Case A.
%
%   Table1            writes output/table1_selection_caseA.tex and .csv
%   Table1('check')   the same on 2 replications of a few settings (results/check)
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main', 'A');
run_units(o, 'main', ids);
run_units(o, 'comp', ids);
selection_table(load_cells(o.main), 'A', paper_methods(), o.sim, fullfile(o.out, 'table1_selection_caseA'));
end
