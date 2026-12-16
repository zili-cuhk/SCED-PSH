function f = unit_files(o, kind, id)
%UNIT_FILES  Result files of one unit of computation (RUN_UNITS), in the folders of REPRO_SETUP;
%   the unit is finished when all of them exist.  The simulation units ('sced', 'main', 'comp',
%   'pilot', 'thr', 'crit', 'lam', 'se', 'pre', 'tun', 'ctun', 'si', 'cal', 'dbx', 'kkt', 'cert', 'rev') are kept in the folder of the
%   design, o.sim = <results>/<design>.
%     'sced'   <tag>_arrays.mat (RUN_SCED_CELL); cells 45-46: <tag>_paths.mat (RUN_PATHS_CELL)
%     'main'   main/<tag>_arrays.mat (RUN_MAIN_CELL)
%     'comp'   <METHOD>_<tag>_arrays.mat for the eight competing methods (RUN_COMPETITORS_CELL)
%     'pilot'  pilot/<tag>_pilot.mat (RUN_PILOT_CELL)
%     'thr'    threshold/GSELO_THR_<tag>_arrays.mat (RUN_THRESHOLD_CELL)
%     'crit'   crit/<tag>_crit.mat (RUN_CRIT_CELL)
%     'lam'    lam/<tag>_lam.mat (RUN_LAM_CELL)
%     'se'     se/<tag>_se.mat (RUN_SE_CELL)
%     'pre'    pretest/<tag>_pretest.mat (RUN_PRETEST_CELL)
%     'tun'    tuned/<tag>_tuned.mat (RUN_TUNED_CELL)
%     'ctun'   pretest/<tag>_pretest_comp.mat and tuned/<METHOD>_<tag>_tuned.mat for the eight
%              competing methods (RUN_TUNED_COMP_CELL)
%     'si'     si/<tag>_si.mat (RUN_SI_CELL)
%     'cal'    calib/<tag>_calib.mat (RUN_CALIB_CELL)
%     'dbx'    debias/<tag>_debias.mat (RUN_DEBIAS_CELL)
%     'kkt'    kkt/<tag>_kkt.mat (RUN_KKT_CELL)
%     'cert'   cert/<tag>_cert.mat (RUN_CERT_CELL)
%     'rev'    review/<tag>_review.mat (RUN_REVIEW_CELL)
%     'gse'    gse5479/fit_<analysis>.mat (GSE5479_UNIT)
%     'gsesi'  gse5479/si_main.mat (GSE5479_UNIT)
%     'boot'   gse5479/bootstrap/resamples_<first>_<last>.mat (GSE5479_UNIT)
%   <tag> is the tag of the cell in PAPER_CELLS.
if strcmp(kind, 'main') && strcmp(o.rule, 'default'), kind = 'sced'; end   % SCED_RULE=default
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
    otherwise
        error('unit_files:kind', 'Unknown kind of unit ''%s''.', kind);
end
end
