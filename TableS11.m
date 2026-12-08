function TableS11(mode)
%TABLES11  Supplementary Table S11: selection results in Case A with data from cause-specific
%   hazards (Supplementary Section S3.7): as Table 1, SCED and the seven competing methods, the
%   same settings, with the event times generated from the cause-specific hazards
%   exp(beta_k' Z), k = 1, 2 (design 'csh' of REPRO_SETUP); the PSH model is then a working model
%   and MSE is computed with respect to its pseudo-true coefficients (PSEUDO_TRUE).
%
%   TableS11            writes output/tableS11_selection_caseA_csh.tex and .csv
%   TableS11('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED (RUN_SCED_CELL) and the competing methods (RUN_COMPETITORS_CELL) in the 16
%   settings of Case A (cells 13-16, 21-24, 29-32, 37-40 of PAPER_CELLS), saved in results/csh;
%   about 25 minutes from scratch on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode, 'csh');
ids = paper_cell_ids('main', 'A');
run_units(o, 'sced', ids);
run_units(o, 'comp', ids);
selection_table(load_cells(o.sim), 'A', paper_methods(), o.sim, ...
                fullfile(o.out, 'tableS11_selection_caseA_csh'), ...
                'Table S11. Selection results in Case A, data from cause-specific hazards.');
end
