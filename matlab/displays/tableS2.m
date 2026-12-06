function tableS2(res_dir, out_dir)
%TABLES2  Supplementary Table S2: estimation results of SCED in the larger-dimensional settings
%   (Cases A and B; rho = 0.25; 45% censoring; n = 300 with p = 100, 200, 400 and n = 500 with
%   p = 200, 400, 600; cells 1-12).  Writes tableS2_estimation_large_p.tex/.csv to out_dir.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(res_dir, '..', 'output'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
C = load_cells(res_dir);
estimation_table(C, true, fullfile(out_dir, 'tableS2_estimation_large_p'));
end
