function TableS12(mode)
%TABLES12  Supplementary Table S12: selection results in Case B with data from cause-specific
%   hazards (Supplementary Section S3.7); as Table S11, with the stronger signal of Table 2.
%
%   TableS12            writes output/tableS12_selection_caseB_csh.tex and .csv
%   TableS12('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED and the seven competing methods in the 16 settings of Case B (cells 17-20,
%   25-28, 33-36, 41-44 of PAPER_CELLS), saved in results/csh; about 25 minutes from scratch on
%   one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode, 'csh');
ids = paper_cell_ids('main', 'B');
run_units(o, 'sced', ids);
run_units(o, 'comp', ids);
selection_table(load_cells(o.sim), 'B', paper_methods(), o.sim, ...
                fullfile(o.out, 'tableS12_selection_caseB_csh'), ...
                'Table S12. Selection results in Case B, data from cause-specific hazards.');
end
