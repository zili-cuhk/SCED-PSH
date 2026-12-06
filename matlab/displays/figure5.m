function figure5(res_dir, out_dir)
%FIGURE5  Figure 5: robustness of SCED with respect to kappa (kappa from 0.001 to 0.05, gamma
%   held at its selected value), Case A, p = 10, 25% censoring, n = 300 and 500 (cells 45-46).
%   Writes figure5_paths_kappa.pdf to out_dir.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(res_dir, '..', 'output'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
paths_figure(res_dir, 'kappa', fullfile(out_dir, 'figure5_paths_kappa.pdf'));
end
