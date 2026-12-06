function t = method_time(C, k, m, res_dir)
%METHOD_TIME  Computing time per data set (1 x N, seconds) of method m in cell k ([] if absent).
t = [];
if strcmp(m, 'SCED')
    if isfield(C(k).a, 'fit_time'), t = C(k).a.fit_time; end
    return;
end
f = fullfile(res_dir, [m '_' C(k).tag '_arrays.mat']);
if exist(f, 'file')
    s = load(f);
    if isfield(s, 'fit_time'), t = s.fit_time; end
end
end
