function f = unit_files(o, kind, id)
%UNIT_FILES  Result files of one unit of computation (RUN_UNITS).
if strcmp(kind, 'main') && strcmp(o.rule, 'default'), kind = 'sced'; end
if any(strcmp(kind, {'sced', 'main', 'comp', 'pilot', 'thr', 'crit', 'lam', 'se', 'pre', 'tun', 'ctun', 'si', 'cal', 'dbx', 'kkt', ...
                     'cert', 'rev'}))
    c = paper_cells(id);
end
switch kind
    case 'sced'
        if strcmp(c.schedule, 'paths')
            f = {fullfile(o.sim, [c.tag '_paths.mat'])};
        else
            f = {fullfile(o.sim, [c.tag '_arrays.mat'])};
        end
    case 'main'
        f = {fullfile(o.sim, 'main', [c.tag '_arrays.mat'])};
    case 'comp'
        m = {'LASSO', 'ALASSO', 'SCAD', 'MCP', 'SELO', 'MIC', 'GSELO', 'LSELO'};
        f = cell(1, numel(m));
        for k = 1:numel(m)
            f{k} = fullfile(o.sim, [m{k} '_' c.tag '_arrays.mat']);
        end
    case 'pilot'
        f = {fullfile(o.sim, 'pilot', [c.tag '_pilot.mat'])};
    case 'thr'
        f = {fullfile(o.sim, 'threshold', ['GSELO_THR_' c.tag '_arrays.mat'])};
    case 'crit'
        f = {fullfile(o.sim, 'crit', [c.tag '_crit.mat'])};
    case 'lam'
        f = {fullfile(o.sim, 'lam', [c.tag '_lam.mat'])};
    case 'se'
        f = {fullfile(o.se, [c.tag '_se.mat'])};
    case 'pre'
        f = {fullfile(o.sim, 'pretest', [c.tag '_pretest.mat'])};
    case 'tun'
        f = {fullfile(o.sim, 'tuned', [c.tag '_tuned.mat'])};
    case 'ctun'
        m = {'LSELO', 'GSELO', 'MIC', 'SELO', 'SCAD', 'MCP', 'ALASSO', 'LASSO'};
        f = cell(1, numel(m) + 1);
        f{1} = fullfile(o.sim, 'pretest', [c.tag '_pretest_comp.mat']);
        for k = 1:numel(m)
            f{k + 1} = fullfile(o.sim, 'tuned', [m{k} '_' c.tag '_tuned.mat']);
        end
    case 'si'
        f = {fullfile(o.sim, 'si', [c.tag '_si.mat'])};
    case 'cal'
        f = {fullfile(o.sim, 'calib', [c.tag '_calib.mat'])};
    case 'dbx'
        f = {fullfile(o.sim, 'debias', [c.tag '_debias.mat'])};
    case 'kkt'
        f = {fullfile(o.sim, 'kkt', [c.tag '_kkt.mat'])};
    case 'cert'
        f = {fullfile(o.sim, 'cert', [c.tag '_cert.mat'])};
    case 'rev'
        f = {fullfile(o.sim, 'review', [c.tag '_review.mat'])};
    case 'gse'
        S = gse5479_settings();
        f = {fullfile(o.res, 'gse5479', ['fit_' S.analyses{id} '.mat'])};
    case 'gsesi'
        f = {fullfile(o.res, 'gse5479', 'si_main.mat')};
    case 'boot'
        [b1, b2] = gse5479_boot_range(o, id);
        f = {fullfile(o.res, 'gse5479', 'bootstrap', sprintf('resamples_%03d_%03d.mat', b1, b2))};
    case 'gsecv'
        f = {fullfile(o.res, 'gse5479', 'cv', sprintf('partition_%d.mat', id))};
    case 'mb'
        S = metabric_settings();
        f = {fullfile(o.res, 'metabric', ['fit_' S.analyses(id).name '.mat'])};
    case 'mbsi'
        S = metabric_settings();
        f = {fullfile(o.res, 'metabric', ['si_' S.analyses(id).name '.mat'])};
    otherwise
        error('unit_files:kind', 'Unknown kind of unit ''%s''.', kind);
end
end
