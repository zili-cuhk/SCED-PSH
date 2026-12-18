function repro_todo(file)
%REPRO_TODO  Writes to file the units of computation (RUN_UNITS) not yet saved, longest first.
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
if gse, L = add_units(L, o, 'gsecv', 1:S.cv_partitions); end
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
    fprintf('GSE5479 files not found in %s: Tables 4, 5 and S8-S10 will be skipped\n', o.data);
end
end

function L = add_units(L, o, kind, ids)
sim = any(strcmp(kind, {'sced', 'main', 'comp', 'pilot', 'thr', 'crit', 'lam', 'se', 'pre', 'tun', 'ctun', 'si', 'cal', 'dbx', 'kkt', ...
                        'cert', 'rev'}));
for id = ids
    if ~unit_done(o, kind, id)
        if sim
            L{end + 1} = sprintf('%s %d %s', kind, id, o.design);  %#ok<AGROW>
        else
            L{end + 1} = sprintf('%s %d', kind, id);  %#ok<AGROW>
        end
    end
end
end
