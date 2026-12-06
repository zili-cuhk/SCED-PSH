function table3(res_dir, out_dir)
%TABLE3  Table 3: estimation results of SCED for the active coefficients beta_1, beta_2, beta_6 in
%   Case A (BIAS, SE, ASE (SD), CP; n = 300, 500; four (rho, p); 25% and 45% censoring).
%   Writes table3_estimation_caseA.tex/.csv to out_dir.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(res_dir, '..', 'output'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
C = load_cells(res_dir);
estimation_table(C, false, fullfile(out_dir, 'table3_estimation_caseA'));
end
