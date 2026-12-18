function cells = paper_cells(id)
%PAPER_CELLS  Simulation settings of the paper, one cell per setting; the cell number is the seed.
%
%   cells = PAPER_CELLS()   all 46 cells
%   c = PAPER_CELLS(id)     cell id
%   PAPER_CELLS('list')     prints the cells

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
big = [500 600; 500 400; 300 400; 500 200; 300 200; 300 100];
for k = 1:size(big, 1)
    for cs = 'AB'
        cells(end + 1) = make_cell(numel(cells) + 1, cs, big(k, 1), big(k, 2), 0.25, 0.45, 'block');  %#ok<AGROW>
    end
end
for np = [500 40; 300 40; 500 10; 300 10]'
    for cs = 'AB'
        for rho = [0.25 0.5]
            for cr = [0.25 0.45]
                cells(end + 1) = make_cell(numel(cells) + 1, cs, np(1), np(2), rho, cr, 'full');  %#ok<AGROW>
            end
        end
    end
end
for n = [300 500]
    cells(end + 1) = make_cell(numel(cells) + 1, 'A', n, 10, 0.25, 0.25, 'paths');  %#ok<AGROW>
end
end

function c = make_cell(id, cs, n, p, rho, cr, schedule)
if cs == 'A', signal = 'weak'; else, signal = 'strong'; end
tag = sprintf('cell%02d_case%s_n%d_p%d_rho%.2f_cr%02d', id, cs, n, p, rho, round(100 * cr));
c = struct('id', id, 'case_', cs, 'signal', signal, 'n', n, 'p', p, 'rho', rho, 'cr', cr, ...
           'schedule', schedule, 'tag', tag);
end
