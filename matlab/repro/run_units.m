function run_units(o, kind, ids)
%RUN_UNITS  Computes the units of computation of one kind that are not yet saved (UNIT_DONE).
%
%   RUN_UNITS(o, kind, ids)     o from REPRO_SETUP (the simulation units use its design,
%                               o.design, and are saved in o.sim)
%     kind 'sced'   SCED in cells ids of PAPER_CELLS (RUN_SCED_CELL; cells 45-46 give the paths
%                   of Figures 4 and 5, RUN_PATHS_CELL)
%          'comp'   the seven competing methods in cells ids (RUN_COMPETITORS_CELL)
%          'pilot'  the pilot study for SCED's candidate set in cells ids (RUN_PILOT_CELL)
%          'thr'    GSELO's zero threshold in cells ids (RUN_THRESHOLD_CELL)
%          'crit'   SCED and the competing methods tuned by three common criteria in cells ids
%                   (RUN_CRIT_CELL; Table S14)
%          'lam'    SCED with lambda = C log(n0), C = 1/4, ..., 4, and with the relaxed LASSO as
%                   initial value, in cells ids (RUN_LAM_CELL; Table S15)
%          'se'     three sandwich standard errors for the SCED fits of cells ids (RUN_SE_CELL;
%                   Table S16; computes the 'sced' unit first if it is missing)
%          'gse'    GSE5479 analyses ids (1 main, 2-4 sensitivity analyses; GSE5479_UNIT)
%          'boot'   GSE5479 bootstrap, units ids of GSE5479_SETTINGS().chunk resamples each
%
%   Every unit is saved as soon as it is finished, so an interrupted run resumes where it
%   stopped, and a unit used by several displays is computed once.  The simulation units run
%   on one computational thread, as in the paper (the computing times of Figure 6).  In check
%   mode only the cells o.cells are computed.
simk = {'sced', 'comp', 'pilot', 'thr', 'crit', 'lam', 'se'};
if o.check && any(strcmp(kind, simk))
    ids = intersect(ids, o.cells);
end
todo = [];
for id = ids(:)'
    if ~unit_done(o, kind, id), todo(end + 1) = id; end %#ok<AGROW>
end
if isempty(todo), return; end
sim = any(strcmp(kind, simk));
if sim
    nt = maxNumCompThreads(1);
    restore = onCleanup(@() maxNumCompThreads(nt)); %#ok<NASGU>
end
for id = todo
    t = tic;
    if sim, lab = sprintf('%s %d (%s)', kind, id, o.design); else, lab = sprintf('%s %d', kind, id); end
    fprintf('[%s] %s: computing\n', char(datetime('now', 'Format', 'HH:mm:ss')), lab);
    switch kind
        case 'sced'
            run_sced_cell(id, o.sim, o.N, o.design);
        case 'comp'
            run_competitors_cell(id, [], o.N, o.sim, o.sim, o.design);
        case 'pilot'
            run_pilot_cell(id, o.sim, o.subs, o.design);
        case 'thr'
            run_threshold_cell(id, fullfile(o.sim, 'threshold'), o.N, [], o.design);
        case 'crit'
            run_crit_cell(id, fullfile(o.sim, 'crit'), o.N, o.sim);
        case 'lam'
            run_lam_cell(id, fullfile(o.sim, 'lam'), o.N, o.sim);
        case 'se'
            run_units(o, 'sced', id);
            run_se_cell(id, fullfile(o.sim, 'se'), o.N, o.sim);
        case {'gse', 'boot'}
            gse5479_unit(o, kind, id);
        otherwise
            error('run_units:kind', 'Unknown kind of unit ''%s''.', kind);
    end
    fprintf('[%s] %s: finished (%.0f s)\n', char(datetime('now', 'Format', 'HH:mm:ss')), lab, toc(t));
end
end
