function repro_todo(file)
%REPRO_TODO  Lists the units of computation of the paper (RUN_UNITS) that are not yet saved in
%   results/, for the parallel workers of run_all.sh: one line per unit in file, roughly the
%   longest first; 'kind id design' for the simulation units (design 'psh' or 'csh', REPRO_SETUP)
%   and 'kind id' for the GSE5479 units.  The GSE5479 units are listed when the data are
%   available; the analysis data are prepared here (GSE5479_DATA), before the workers start.
%
%   Data from the PSH model ('psh'): SCED in cells 1-46 (Tables 1-3, S2-S4, Figures 3-6), the
%   competing methods (Tables 1-2, Figure 6) and GSELO's threshold study (Table S7) in cells 13-44.
%   Data from cause-specific hazards ('csh'): SCED and the competing methods in cells 13-44
%   (Tables S11-S13) and the pilot study in cells 1-44 (Table S6).
%   Further studies on the data from the PSH model: the constant in lambda and the initial value
%   (Table S15, cells with rho = 0.25), common tuning criteria (Table S14, cells 13-44) and three
%   sandwich standard errors (Table S16, Case A of cells 13-44).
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
L = add_units(L, c, 'pilot', 1:12);
if gse, L = add_units(L, o, 'boot', 1:ceil(o.B / S.chunk)); end
L = add_units(L, o, 'comp', 13:28);
L = add_units(L, c, 'comp', 13:28);
if gse, L = add_units(L, o, 'gse', 1:numel(S.analyses)); end
L = add_units(L, c, 'pilot', 13:44);
L = add_units(L, o, 'comp', 29:44);
L = add_units(L, c, 'comp', 29:44);
L = add_units(L, o, 'thr', 13:44);
L = add_units(L, o, 'sced', 13:46);
L = add_units(L, c, 'sced', 13:44);
L = add_units(L, o, 'lam', paper_cell_ids('lam'));
L = add_units(L, o, 'crit', paper_cell_ids('main'));
L = add_units(L, o, 'se', paper_cell_ids('main', 'A'));
fid = fopen(file, 'w');
if ~isempty(L), fprintf(fid, '%s\n', L{:}); end
fclose(fid);
fprintf('%d units of computation are not yet in %s\n', numel(L), o.res);
if ~gse
    fprintf('GSE5479 files not found in %s: Tables 4 and S8-S10 will be skipped\n', o.data);
end
end


function L = add_units(L, o, kind, ids)
sim = any(strcmp(kind, {'sced', 'comp', 'pilot', 'thr', 'crit', 'lam', 'se'}));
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
