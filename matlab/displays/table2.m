function table2(res_dir, out_dir)
%TABLE2  Table 2: selection results for the PSH model in Case B (as Table 1, stronger signal).
%   Writes table2_selection_caseB.tex/.csv to out_dir.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(res_dir, '..', 'output'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
C = load_cells(res_dir);
selection_table(C, 'B', paper_methods(), res_dir, fullfile(out_dir, 'table2_selection_caseB'));
end
