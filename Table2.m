function Table2(mode)
%TABLE2  Table 2 of the paper: selection results for the PSH model in Case B (as Table 1, with
%   the stronger signal).
%
%   Table2            writes output/table2_selection_caseB.tex and .csv
%   Table2('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED with the tuning rule of each setting (RUN_MAIN_CELL) and the seven competing
%   methods in the 16 settings of Case B (cells 17-20, 25-28, 33-36, 41-44 of PAPER_CELLS);
%   about 40 minutes from scratch on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main', 'B');
run_units(o, 'main', ids);
run_units(o, 'comp', ids);
selection_table(load_cells(o.main), 'B', paper_methods(), o.sim, fullfile(o.out, 'table2_selection_caseB'));
end
