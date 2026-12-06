function C = load_cells(res_dir)
%LOAD_CELLS  SCED results of every simulation cell in res_dir (files cell*_arrays.mat).
d = dir(fullfile(res_dir, 'cell*_arrays.mat'));
C = struct('cell', {}, 'tag', {}, 'case_', {}, 'n', {}, 'p', {}, 'rho', {}, 'cr', {}, 'a', {});
for k = 1:numel(d)
    a = load(fullfile(d(k).folder, d(k).name));
    tag = erase(d(k).name, '_arrays.mat');
    if strcmp(a.signal, 'weak'), cs = 'A'; else, cs = 'B'; end
    C(end + 1) = struct('cell', a.cell, 'tag', tag, 'case_', cs, 'n', a.n, 'p', a.p, ...
                        'rho', a.rho, 'cr', a.target_cr, 'a', a); %#ok<AGROW>
end
if isempty(C)
    error('no SCED results (cell*_arrays.mat) in %s', res_dir);
end
end
