function Table1(mode)
%TABLE1  Table 1 of the paper: selection results for the PSH model in Case A, SCED and the eight
%   competing methods (n = 300, 500; (rho, p) = (0.25, 10), (0.25, 40), (0.5, 10), (0.5, 40);
%   censoring rates 25% and 45%; 200 replications): Pcorr (%), MSE, FP, FN and Size.
%
%   Table1            writes output/table1_selection_caseA.tex and .csv
%   Table1('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED with its default rule (RUN_SCED_CELL; with SCED_RULE=tuned, the rule chosen
%   on 200 pre-test data sets of each setting, RUN_MAIN_CELL, REPRO_SETUP) and the competing methods
%   (RUN_COMPETITORS_CELL) in the 16 settings of Case A (cells 13-16, 21-24, 29-32, 37-40 of
%   PAPER_CELLS; data from the PSH model, Section 3.1), each saved in results/psh when finished
%   and not recomputed; about 40 minutes from scratch on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
ids = paper_cell_ids('main', 'A');
run_units(o, 'main', ids);
run_units(o, 'comp', ids);
selection_table(load_cells(o.main), 'A', paper_methods(), o.sim, fullfile(o.out, 'table1_selection_caseA'));
end
