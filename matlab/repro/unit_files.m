function f = unit_files(o, kind, id)
%UNIT_FILES  Result files of one unit of computation (RUN_UNITS), in the folders of REPRO_SETUP;
%   the unit is finished when all of them exist.  The simulation units ('sced', 'comp', 'pilot',
%   'thr', 'crit', 'lam', 'se') are kept in the folder of the design, o.sim = <results>/<design>.
%     'sced'   <tag>_arrays.mat (RUN_SCED_CELL); cells 45-46: <tag>_paths.mat (RUN_PATHS_CELL)
%     'comp'   <METHOD>_<tag>_arrays.mat for the seven competing methods (RUN_COMPETITORS_CELL)
%     'pilot'  pilot/<tag>_pilot.mat (RUN_PILOT_CELL)
%     'thr'    threshold/GSELO_THR_<tag>_arrays.mat (RUN_THRESHOLD_CELL)
%     'crit'   crit/<tag>_crit.mat (RUN_CRIT_CELL)
%     'lam'    lam/<tag>_lam.mat (RUN_LAM_CELL)
%     'se'     se/<tag>_se.mat (RUN_SE_CELL)
%     'gse'    gse5479/fit_<analysis>.mat (GSE5479_UNIT)
%     'boot'   gse5479/bootstrap/resamples_<first>_<last>.mat (GSE5479_UNIT)
%   <tag> is the tag of the cell in PAPER_CELLS.
if any(strcmp(kind, {'sced', 'comp', 'pilot', 'thr', 'crit', 'lam', 'se'}))
    c = paper_cells(id);
end
switch kind
    case 'sced'
        if strcmp(c.schedule, 'paths')
            f = {fullfile(o.sim, [c.tag '_paths.mat'])};
        else
            f = {fullfile(o.sim, [c.tag '_arrays.mat'])};
        end
    case 'comp'
        m = {'LASSO', 'ALASSO', 'SCAD', 'MCP', 'SELO', 'MIC', 'GSELO'};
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
        f = {fullfile(o.sim, 'se', [c.tag '_se.mat'])};
    case 'gse'
        S = gse5479_settings();
        f = {fullfile(o.res, 'gse5479', ['fit_' S.analyses{id} '.mat'])};
    case 'boot'
        [b1, b2] = gse5479_boot_range(o, id);
        f = {fullfile(o.res, 'gse5479', 'bootstrap', sprintf('resamples_%03d_%03d.mat', b1, b2))};
    otherwise
        error('unit_files:kind', 'Unknown kind of unit ''%s''.', kind);
end
end
