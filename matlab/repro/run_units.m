function run_units(o, kind, ids)
%RUN_UNITS  Computes the units of computation of one kind that are not yet saved (UNIT_DONE).
%
%   RUN_UNITS(o, kind, ids)     o from REPRO_SETUP (the simulation units use its design,
%                               o.design, and are saved in o.sim)
%     kind 'sced'   SCED with the default rule in cells ids of PAPER_CELLS (RUN_SCED_CELL; cells
%                   45-46 give the paths of Figures 4 and 5, RUN_PATHS_CELL)
%          'main'   the SCED results of Tables 1-3, Figures 3 and 6 and Tables S2-S4, S7, S11,
%                   S14 and S16: with the default rule (SCED_RULE unset or 'default', REPRO_SETUP)
%                   the 'sced' unit; with SCED_RULE=tuned, SCED with the tuning rule of its
%                   setting, chosen on the pre-test data of the PSH design, in cells ids
%                   (RUN_MAIN_CELL; computes the 'sced' unit and the 'pre' unit of the PSH design
%                   first)
%          'comp'   the eight competing methods in cells ids (RUN_COMPETITORS_CELL)
%          'pilot'  the pilot study for SCED's candidate set in cells ids (RUN_PILOT_CELL)
%          'thr'    the zero threshold of GSELO in its authors' code in cells ids
%                   (RUN_THRESHOLD_CELL; Table S7)
%          'crit'   SCED and the competing methods tuned by three common criteria in cells ids
%                   (RUN_CRIT_CELL; Table S12)
%          'lam'    SCED with lambda = C log(n0), C = 1/4, ..., 4, and with the relaxed LASSO as
%                   initial value, in cells ids (RUN_LAM_CELL; Table S13)
%          'se'     three sandwich standard errors for the SCED fits of Tables 1-3 in cells ids
%                   (RUN_SE_CELL on the fits of the 'main' unit; Table S14; computes the 'main'
%                   unit first if it is missing)
%          'pre'    pre-test data for SCED's setting-specific tuning rule in cells ids
%                   (RUN_PRETEST_CELL; substreams 401-600, in check mode 401-402; PSH design)
%          'tun'    SCED with the tuning rule chosen on the pre-test data of cells ids
%                   (RUN_TUNED_CELL; Table S15; computes the 'sced' and 'pre' units first)
%          'ctun'   the eight competing methods, each with its tuning rule chosen on the same
%                   pre-test data sets (RUN_TUNED_COMP_CELL; Table S15)
%          'si'     selective inference after SCED with the default rule, and the support
%                   after its first sweep, in cells ids (RUN_SI_CELL on the fits of RUN_SCED_CELL;
%                   Tables S17 and S18; computes the 'sced' unit first if it is missing)
%          'gse'    GSE5479 analyses ids (1 main, 2-4 sensitivity analyses; GSE5479_UNIT)
%          'cal'    SCED with the error-calibrated screening threshold, alpha = 0.05 and 0.2, and
%                   selective inference after it, in cells ids (RUN_CALIB_CELL on the data sets
%                   and initial values of RUN_SCED_CELL; Tables S19-S20; computes the 'sced' unit
%                   first if it is missing)
%          'dbx'    debiased intervals of Hou, Bradic and Xu (2019) for every coefficient, in cells
%                   ids (RUN_DEBIAS_CELL on the data sets of RUN_SCED_CELL; Table S21; computes the
%                   'sced' unit first if it is missing)
%          'kkt'    SCED with the KKT-calibrated screening threshold, alpha = 0.05 and 0.2, with
%                   curvature steps, and selective inference after it and after the default rule,
%                   in cells ids (RUN_KKT_CELL on the data sets and initial values of
%                   RUN_SCED_CELL; Tables S22-S24; computes the 'sced' unit first if it is missing)
%          'cert'   explicit ranges of gamma and kappa for the true active set (Proposition 5), and
%                   whether the pairs chosen by the default rule and by the KKT-calibrated rule
%                   lie in them, in cells ids (RUN_CERT_CELL on the data sets of RUN_SCED_CELL and
%                   the fits of RUN_KKT_CELL; used by the 'rev' unit; computes the 'kkt' unit first
%                   if it is missing)
%          'rev'    the selection event at the true model, the line search of Algorithm 1 and the
%                   identification of the certified solution, in cells ids (RUN_REVIEW_CELL on the
%                   data sets and initial values of RUN_SCED_CELL and the results of
%                   RUN_CERT_CELL; FITDIAGNOSTICS, Supplementary Section S3.17; computes the
%                   'cert' unit first if it is missing)
%          'gsesi'  selective inference for the main GSE5479 analysis (id 1; GSE5479_UNIT)
%          'boot'   GSE5479 bootstrap, units ids of GSE5479_SETTINGS().chunk resamples each
%
%   Every unit is saved as soon as it is finished, so an interrupted run resumes where it
%   stopped, and a unit used by several displays is computed once.  The simulation units run
%   on one computational thread, as in the paper (the computing times of Figure 6).  In check
%   mode only the cells o.cells are computed.
if strcmp(kind, 'main') && strcmp(o.rule, 'default'), kind = 'sced'; end   % SCED_RULE=default
simk = {'sced', 'main', 'comp', 'pilot', 'thr', 'crit', 'lam', 'se', 'pre', 'tun', 'ctun', 'si', 'cal', 'dbx', 'kkt', ...
        'cert', 'rev'};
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
        case 'main'
            run_units(o, 'sced', id);
            op = o;                                  % the rule is chosen on PSH pre-test data
            op.design = 'psh';
            op.sim = fullfile(o.res, 'psh');
            if ~exist(op.sim, 'dir'), mkdir(op.sim); end
            run_units(op, 'pre', id);
            run_main_cell(id, fullfile(o.sim, 'main'), o.N, o.design, o.sim, fullfile(op.sim, 'pretest'));
        case 'comp'
            % one method at a time, each saved when finished, so that a long cell (Table S16)
            % resumes with the methods still missing; the data and results are those of a joint run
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
        case {'gse', 'boot', 'gsesi'}
            gse5479_unit(o, kind, id);
        otherwise
            error('run_units:kind', 'Unknown kind of unit ''%s''.', kind);
    end
    fprintf('[%s] %s: finished (%.0f s)\n', char(datetime('now', 'Format', 'HH:mm:ss')), lab, toc(t));
end
end
