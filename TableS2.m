function TableS2(mode)
%TABLES2  Supplementary Table S2: estimation of the active coefficients by SCED in the
%   larger-dimensional settings (Cases A and B; rho = 0.25; 45% censoring; n = 300 with p = 100,
%   200, 400 and n = 500 with p = 200, 400, 600), computed as in Table 3.
%
%   TableS2            writes output/tableS2_estimation_large_p.tex and .csv
%   TableS2('check')   the same code on 2 replications of a few settings (results/check)
%
%   Computation: SCED in cells 1-12 of PAPER_CELLS (block-coordinate update), shared with
%   Figure 3 and Table S4; about 40 minutes from scratch on one core.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
run_units(o, 'sced', paper_cell_ids('large'));
estimation_table(load_cells(o.sim), true, fullfile(o.out, 'tableS2_estimation_large_p'));
end
