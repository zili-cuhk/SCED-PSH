function TableS13(mode)
%TABLES13  Supplementary Table S13: estimation of the active coefficients by SCED in Case A with
%   data from cause-specific hazards (Supplementary Section S3.7); as Table 3, with BIAS and
%   coverage computed with respect to the pseudo-true PSH coefficients (PSEUDO_TRUE).
%
%   TableS13            writes output/tableS13_estimation_caseA_csh.tex and .csv (the .csv also
%                       has the selection frequencies)
%   TableS13('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED in the 16 settings of Case A (RUN_SCED_CELL), saved in results/csh; about
%   5 minutes from scratch.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode, 'csh');
run_units(o, 'sced', paper_cell_ids('main', 'A'));
estimation_table(load_cells(o.sim), false, fullfile(o.out, 'tableS13_estimation_caseA_csh'), ...
                 'Table S13. Estimation results for Case A, data from cause-specific hazards.');
end
