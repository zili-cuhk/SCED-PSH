function make_all_displays(res_dir, out_dir)
%MAKE_ALL_DISPLAYS  Every table and figure of the simulation study, from the results in res_dir
%   (RUN_SCED_CELL, RUN_COMPETITORS_CELL), written to out_dir:
%     Tables 1-2 (selection, eight methods), Table 3 (estimation), Figure 3 (larger dimensions),
%     Figures 4-5 (paths over gamma and kappa), Figure 6 (computing times), Supplementary
%     Table S2 (estimation, larger dimensions), and Supplementary Table S7 (GSELO's threshold)
%     when the results of RUN_THRESHOLD_CELL for all 32 cells of Tables 1-2 are in
%     res_dir/threshold.
%   Table 4 (GSE5479 data) is made by TABLE4_GSE5479.  (Figures 1 and 2 only draw the penalty
%   functions and need no data.)
if nargin < 2 || isempty(out_dir), out_dir = fullfile(res_dir, '..', 'output'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
table1(res_dir, out_dir);
table2(res_dir, out_dir);
table3(res_dir, out_dir);
figure3(res_dir, out_dir);
figure4(res_dir, out_dir);
figure5(res_dir, out_dir);
figure6(res_dir, out_dir);
tableS2(res_dir, out_dir);
if numel(dir(fullfile(res_dir, 'threshold', 'GSELO_THR_*_arrays.mat'))) >= 32
    tableS7(res_dir, out_dir);
end
fprintf('all displays written to %s\n', out_dir);
end
