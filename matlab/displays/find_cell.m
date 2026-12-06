function k = find_cell(C, cs, n, p, rho, cr)
%FIND_CELL  Index in C of the cell with Case cs, n, p, rho and censoring rate cr ([] if absent).
if isempty(C), k = []; return; end
k = find([C.n] == n & [C.p] == p & abs([C.rho] - rho) < 1e-9 & abs([C.cr] - cr) < 1e-9 & ...
         [C.case_] == cs, 1);
end
