function figure4(res_dir, out_dir)
%FIGURE4  Figure 4: robustness of SCED with respect to gamma (gamma from 1e-4 to 0.01, log scale,
%   kappa held at its selected value; the candidate range of gamma shaded), Case A, p = 10, 25%
%   censoring, n = 300 and 500 (cells 45-46).
%   Writes figure4_paths_gamma.pdf to out_dir.
if nargin < 2 || isempty(out_dir), out_dir = fullfile(res_dir, '..', 'output'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
paths_figure(res_dir, 'gamma', fullfile(out_dir, 'figure4_paths_gamma.pdf'));
end
