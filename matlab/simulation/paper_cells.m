function cells = paper_cells(id)
%PAPER_CELLS  Simulation settings of the paper, one "cell" per setting.
%
%   cells = PAPER_CELLS()      all 46 cells (struct array)
%   c = PAPER_CELLS(id)        cell id
%   PAPER_CELLS('list')        prints the cells
%
%   Data (Section 3.1 and Supplementary Section S2): the PSH model of Fine and Gray (1999, Sec. 5),
%   P(T <= t, cause 1 | Z) = 1 - [1 - p0 (1 - exp(-t))]^exp(beta1' Z) with p0 = 0.5 and, given
%   cause 2, T exponential with rate exp(beta2' Z), beta2 = -beta1 (design 'psh' of GEN_CR_DATA);
%   Case A beta1 = 0.5 * (-1, 1, 0, 0, 0, -1, 0, ..., 0)', Case B beta1 = (-1, 1, 0, 0, 0, -1, 0, ..., 0)',
%   Z ~ N(0, Sigma) with Sigma_ij = rho^|i-j|, censoring C ~ U(0, tau) with tau calibrated to the
%   censoring rate (CALIBRATE_TAU), 200 replications.  The same cells with data from the
%   cause-specific hazards lambda_k(t; Z) = exp(beta_k' Z) (design 'csh') give Supplementary
%   Tables S11-S13 (Section S3.7) and the pilot study (Table S6).
%
%   Cells 1-12  larger dimensions (Figure 3, Supplementary Table S2): n = 300 with p = 100, 200,
%               400 and n = 500 with p = 200, 400, 600; rho = 0.25, 45% censoring; Cases A, B;
%               block-coordinate implementation (blocks of 10, at most 500 sweeps).
%   Cells 13-44 main settings (Tables 1-3, Figure 6): n = 300, 500; p = 10, 40; rho = 0.25, 0.5;
%               25% and 45% censoring; Cases A, B; full-coordinate implementation.
%   Cells 45-46 robustness paths (Figures 4 and 5): Case A, p = 10, rho = 0.25, 25% censoring,
%               n = 300 and 500; the data sets of cells 37 and 29.
%   The cell number is the random seed (replication r uses substream r of an 'mrg32k3a' stream).
%   Cells 1-44 are numbered from the longest expected run time to the shortest.

persistent C
if isempty(C), C = make_list(); end
if nargin == 0
    cells = C;
elseif ischar(id) || isstring(id)
    if strcmpi(id, 'list'), disp(struct2table(C)); end
    cells = C;
else
    cells = C(id);
end
end


function cells = make_list()
cells = struct('id', {}, 'case_', {}, 'signal', {}, 'n', {}, 'p', {}, 'rho', {}, 'cr', {}, ...
               'schedule', {}, 'tag', {});
big = [500 600; 500 400; 300 400; 500 200; 300 200; 300 100];        % larger p, longest first
for k = 1:size(big, 1)
    for cs = 'AB'
        cells(end + 1) = make_cell(numel(cells) + 1, cs, big(k, 1), big(k, 2), 0.25, 0.45, 'block'); %#ok<AGROW>
    end
end
for np = [500 40; 300 40; 500 10; 300 10]'                            % main settings
    for cs = 'AB'
        for rho = [0.25 0.5]
            for cr = [0.25 0.45]
                cells(end + 1) = make_cell(numel(cells) + 1, cs, np(1), np(2), rho, cr, 'full'); %#ok<AGROW>
            end
        end
    end
end
for n = [300 500]                                                     % Figures 4 and 5
    cells(end + 1) = make_cell(numel(cells) + 1, 'A', n, 10, 0.25, 0.25, 'paths'); %#ok<AGROW>
end
end


function c = make_cell(id, cs, n, p, rho, cr, schedule)
if cs == 'A', signal = 'weak'; else, signal = 'strong'; end
tag = sprintf('cell%02d_case%s_n%d_p%d_rho%.2f_cr%02d', id, cs, n, p, rho, round(100 * cr));
c = struct('id', id, 'case_', cs, 'signal', signal, 'n', n, 'p', p, 'rho', rho, 'cr', cr, ...
           'schedule', schedule, 'tag', tag);
end
