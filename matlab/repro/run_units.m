function run_units(o, kind, ids)
%RUN_UNITS  Computes the units of one kind that are not yet saved (UNIT_DONE).
%
%   RUN_UNITS(o, kind, ids)    o from REPRO_SETUP
%     'sced' RUN_SCED_CELL       'main' RUN_MAIN_CELL        'comp' RUN_COMPETITORS_CELL
%     'pilot' RUN_PILOT_CELL     'thr' RUN_THRESHOLD_CELL    'crit' RUN_CRIT_CELL
%     'lam' RUN_LAM_CELL         'se' RUN_SE_CELL            'pre' RUN_PRETEST_CELL
%     'tun' RUN_TUNED_CELL       'ctun' RUN_TUNED_COMP_CELL  'si' RUN_SI_CELL
%     'cal' RUN_CALIB_CELL       'dbx' RUN_DEBIAS_CELL       'kkt' RUN_KKT_CELL
%     'cert' RUN_CERT_CELL       'rev' RUN_REVIEW_CELL
%     'gse', 'gsesi', 'boot', 'gsecv'   GSE5479_UNIT
%     'mb', 'mbsi'                      METABRIC_UNIT
if strcmp(kind, 'main') && strcmp(o.rule, 'default'), kind = 'sced'; end
simk = {'sced', 'main', 'comp', 'pilot', 'thr', 'crit', 'lam', 'se', 'pre', 'tun', 'ctun', 'si', 'cal', 'dbx', 'kkt', ...
        'cert', 'rev'};
if o.check && any(strcmp(kind, simk))
    ids = intersect(ids, o.cells);
end
todo = [];
for id = ids(:)'
    if ~unit_done(o, kind, id), todo(end + 1) = id; end  %#ok<AGROW>
end
if isempty(todo), return; end
sim = any(strcmp(kind, simk));
if sim
    nt = maxNumCompThreads(1);
    restore = onCleanup(@() maxNumCompThreads(nt));  %#ok<NASGU>
end
for id = todo
    t = tic;
    if sim, lab = sprintf('%s %d (%s)', kind, id, o.design); else, lab = sprintf('%s %d', kind, id); end
    fprintf('[%s] %s: computing\n', char(datetime('now', 'Format', 'HH:mm:ss')), lab);
    switch kind
        case 'sced'
            run_sced_cell(id, o.sim, o.N, o.design);
        case 'main'
            run_units(o, 'sced', id);
            op = o;
            op.design = 'psh';
            op.sim = fullfile(o.res, 'psh');
            if ~exist(op.sim, 'dir'), mkdir(op.sim); end
            run_units(op, 'pre', id);
            run_main_cell(id, fullfile(o.sim, 'main'), o.N, o.design, o.sim, fullfile(op.sim, 'pretest'));
        case 'comp'
            cc = paper_cells(id);
            for m = {'lasso', 'scad', 'mcp', 'selo', 'alasso', 'gselo', 'lselo', 'mic'}
                if exist(fullfile(o.sim, [upper(m{1}) '_' cc.tag '_arrays.mat']), 'file') ~= 2
                    run_competitors_cell(id, m, o.N, o.sim, o.sim, o.design);
                end
            end
        case 'pilot'
            run_pilot_cell(id, o.sim, o.subs, o.design);
        case 'thr'
            run_threshold_cell(id, fullfile(o.sim, 'threshold'), o.N, [], o.design);
        case 'crit'
            run_crit_cell(id, fullfile(o.sim, 'crit'), o.N, o.sim);
        case 'lam'
            run_lam_cell(id, fullfile(o.sim, 'lam'), o.N, o.sim);
        case 'se'
            run_units(o, 'main', id);
            run_se_cell(id, o.se, o.N, o.main);
        case 'pre'
            if o.check, subs = 401:(400 + o.N); else, subs = 401:600; end
            run_pretest_cell(id, o.sim, subs, o.design);
        case 'tun'
            run_units(o, 'sced', id);
            run_units(o, 'pre', id);
            run_tuned_cell(id, fullfile(o.sim, 'tuned'), o.N, o.sim, fullfile(o.sim, 'pretest'));
        case 'ctun'
            if o.check, subs = 401:(400 + o.N); else, subs = 401:600; end
            run_tuned_comp_cell(id, o.sim, o.N, o.sim, subs);
        case 'si'
            run_units(o, 'sced', id);
            run_si_cell(id, fullfile(o.sim, 'si'), o.N, o.sim);
        case 'cal'
            run_units(o, 'sced', id);
            if o.check, nb = 2e4; else, nb = 1e5; end
            run_calib_cell(id, fullfile(o.sim, 'calib'), o.N, o.sim, [0.05 0.2], 2000, nb);
        case 'dbx'
            run_units(o, 'sced', id);
            run_debias_cell(id, fullfile(o.sim, 'debias'), o.N, o.sim);
        case 'kkt'
            run_units(o, 'sced', id);
            run_kkt_cell(id, fullfile(o.sim, 'kkt'), o.N, o.sim, [0.05 0.2], 2000);
        case 'cert'
            run_units(o, 'kkt', id);
            run_cert_cell(id, fullfile(o.sim, 'cert'), o.N, o.sim, fullfile(o.sim, 'kkt'));
        case 'rev'
            run_units(o, 'cert', id);
            run_review_cell(id, fullfile(o.sim, 'review'), o.N, o.sim, fullfile(o.sim, 'cert'));
        case {'gse', 'boot', 'gsesi', 'gsecv'}
            gse5479_unit(o, kind, id);
        case {'mb', 'mbsi'}
            metabric_unit(o, kind, id);
        otherwise
            error('run_units:kind', 'Unknown kind of unit ''%s''.', kind);
    end
    fprintf('[%s] %s: finished (%.0f s)\n', char(datetime('now', 'Format', 'HH:mm:ss')), lab, toc(t));
end
end
