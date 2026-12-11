function Table3(mode)
%TABLE3  Table 3 of the paper: estimation of the active coefficients beta_1, beta_2 and beta_6
%   by SCED in Case A (BIAS with respect to the true value, SE, ASE (SD) and CP over the
%   replications in which the coefficient was selected; n = 300, 500; four (rho, p); censoring
%   rates 25% and 45%; 200 replications).
%
%   Table3            writes output/table3_estimation_caseA.tex and .csv (the .csv also has the
%                     selection frequencies, Table S3)
%   Table3('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED with the tuning rule of each setting (RUN_MAIN_CELL) in the 16 settings of
%   Case A; about 10 minutes from scratch.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'main', paper_cell_ids('main', 'A'));
estimation_table(load_cells(o.main), false, fullfile(o.out, 'table3_estimation_caseA'));
end
