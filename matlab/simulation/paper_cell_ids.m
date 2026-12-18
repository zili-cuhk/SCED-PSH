function ids = paper_cell_ids(group, cs)
%PAPER_CELL_IDS  Numbers of the cells of PAPER_CELLS in one group of settings.
%
%   ids = PAPER_CELL_IDS(group)       'main', 'large', 'paths', 'lam' or 'csh'
%   ids = PAPER_CELL_IDS(group, cs)   only Case cs ('A' or 'B')
C = paper_cells();
switch group
    case 'main'
        k = strcmp({C.schedule}, 'full');
    case 'lam'
        k = strcmp({C.schedule}, 'full') & abs([C.rho] - 0.25) < 1e-9;
    case 'csh'
        k = strcmp({C.schedule}, 'full') & abs([C.rho] - 0.25) < 1e-9 & abs([C.cr] - 0.45) < 1e-9;
    case 'large'
        k = strcmp({C.schedule}, 'block');
    case 'paths'
        k = strcmp({C.schedule}, 'paths');
    otherwise
        error('paper_cell_ids:group', 'Unknown group ''%s''.', group);
end
if nargin > 1 && ~isempty(cs)
    k = k & ([C.case_] == cs);
end
ids = [C(k).id];
end
