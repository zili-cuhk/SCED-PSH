function table1(res_dir, out_dir)
%TABLE1  Table 1: selection results for the PSH model in Case A (SCED and the seven competing
%   methods; n = 300, 500; (rho, p) = (0.25, 10), (0.25, 40), (0.5, 10), (0.5, 40); censoring rates
%   25% and 45%; 200 replications).  Reads the results of RUN_SCED_CELL and RUN_COMPETITORS_CELL
%   (cells 13-44) in res_dir; writes table1_selection_caseA.tex/.csv to out_dir.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(res_dir, '..', 'output'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
C = load_cells(res_dir);
selection_table(C, 'A', paper_methods(), res_dir, fullfile(out_dir, 'table1_selection_caseA'));
end
