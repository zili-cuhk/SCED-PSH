function repro_todo(file)
%REPRO_TODO  Lists the units of computation of the paper (RUN_UNITS) that are not yet saved in
%   results/, for the parallel workers of run_all.sh: one line per unit in file, roughly the
%   longest first; 'kind id design' for the simulation units (design 'psh' or 'csh', REPRO_SETUP)
%   and 'kind id' for the GSE5479 units.  The GSE5479 units are listed when the data are
%   available; the analysis data are prepared here (GSE5479_DATA), before the workers start.
%
%   Data from the PSH model ('psh'): SCED with the default rule in cells 1-46 ('sced': Tables 1-3,
%   S2-S4, S7, S16, Figures 3-6, and the reference of the other units; the 'main' units are these
%   unless SCED_RULE=tuned, REPRO_SETUP), the pre-test data in cells 1-44 ('pre'), the competing
%   methods in cells 13-44 (Tables 1-2, Figure 6) and in the larger-dimensional cells 1-12 (Table
%   S16), and the threshold study of GSELO in its authors'
%   code (Table S7) in cells 13-44.
%   Data from cause-specific hazards ('csh'): SCED with the default rule and with the rule chosen
%   for the same setting on PSH data, and the competing methods, in the 8 settings of Table S11
%   (rho = 0.25, 45% censoring), and the pilot study in cells 1-44 (Table S6).
%   Further studies on the data from the PSH model: the constant in lambda and the initial value
%   (Table S13, cells with rho = 0.25), common tuning criteria (Table S12, cells 13-44), three
%   sandwich standard errors (Table S14, Case A of cells 13-44), and every method with a tuning
%   rule chosen separately in each of cells 13-44 on the same pre-test data (Table S15: the
%   competing methods in the 'ctun' units; SCED in the 'pre' units, then the 'tun' units), and
%   selective inference after SCED with the default rule in cells 13-44 ('si'; Tables S17-S18),
%   SCED with the error-calibrated threshold in cells 13-44 ('cal'; Tables S19-S20), the debiased
%   intervals of Hou, Bradic and Xu in cells 13-44 ('dbx'; Table S21), SCED with the
%   KKT-calibrated threshold and curvature steps in cells 1-44 ('kkt'; Tables S22-S24), the
%   explicit ranges of gamma and kappa of Proposition 5 in cells 1-44 ('cert'), and the selection
%   event at the true model, the line search and the certified solution in cells 1-44 ('rev'; with
%   'cert', the fit diagnostics of Supplementary Section S3.17, FITDIAGNOSTICS).
o = repro_setup();
c = repro_setup('', 'csh');
S = gse5479_settings();
gse = exist(fullfile(o.res, 'gse5479', 'data.mat'), 'file') == 2 || ...
      exist(fullfile(o.data, 'GSE5479_Final_processed_data_1.txt'), 'file') == 2;
if gse
    gse5479_data(o);
end
L = {};
L = add_units(L, o, 'sced', 1:12);
L = add_units(L, o, 'pre', 1:12);
L = add_units(L, o, 'main', 1:12);
L = add_units(L, o, 'comp', 1:12);
L = add_units(L, o, 'kkt', 1:12);
L = add_units(L, o, 'cert', 1:12);
L = add_units(L, o, 'rev', 1:12);
L = add_units(L, c, 'pilot', 1:12);
if gse, L = add_units(L, o, 'boot', 1:ceil(o.B / S.chunk)); end
L = add_units(L, o, 'comp', 13:28);
L = add_units(L, c, 'comp', paper_cell_ids('csh'));
if gse, L = add_units(L, o, 'gse', 1:numel(S.analyses)); end
L = add_units(L, c, 'pilot', 13:44);
L = add_units(L, o, 'comp', 29:44);
L = add_units(L, o, 'thr', 13:44);
L = add_units(L, o, 'sced', 13:46);
L = add_units(L, c, 'sced', paper_cell_ids('csh'));
L = add_units(L, o, 'lam', paper_cell_ids('lam'));
L = add_units(L, o, 'crit', paper_cell_ids('main'));
L = add_units(L, o, 'se', paper_cell_ids('main', 'A'));
L = add_units(L, o, 'ctun', paper_cell_ids('main'));
L = add_units(L, o, 'pre', paper_cell_ids('main'));
L = add_units(L, o, 'tun', paper_cell_ids('main'));
L = add_units(L, o, 'main', paper_cell_ids('main'));
L = add_units(L, c, 'main', paper_cell_ids('csh'));
L = add_units(L, o, 'si', paper_cell_ids('main'));
L = add_units(L, o, 'cal', paper_cell_ids('main'));
L = add_units(L, o, 'dbx', paper_cell_ids('main'));
L = add_units(L, o, 'kkt', paper_cell_ids('main'));
L = add_units(L, o, 'cert', paper_cell_ids('main'));
L = add_units(L, o, 'rev', paper_cell_ids('main'));
fid = fopen(file, 'w');
if ~isempty(L), fprintf(fid, '%s\n', L{:}); end
fclose(fid);
fprintf('%d units of computation are not yet in %s\n', numel(L), o.res);
if ~gse
    fprintf('GSE5479 files not found in %s: Tables 4 and S8-S10 will be skipped\n', o.data);
end
end


function L = add_units(L, o, kind, ids)
sim = any(strcmp(kind, {'sced', 'main', 'comp', 'pilot', 'thr', 'crit', 'lam', 'se', 'pre', 'tun', 'ctun', 'si', 'cal', 'dbx', 'kkt', ...
                        'cert', 'rev'}));
for id = ids
    if ~unit_done(o, kind, id)
        if sim
            L{end + 1} = sprintf('%s %d %s', kind, id, o.design); %#ok<AGROW>
        else
            L{end + 1} = sprintf('%s %d', kind, id); %#ok<AGROW>
        end
    end
end
end
