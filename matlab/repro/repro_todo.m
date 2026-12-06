function repro_todo(file)
%REPRO_TODO  Lists the units of computation of the paper (RUN_UNITS) that are not yet saved in
%   results/, for the parallel workers of run_all.sh: one 'kind id' per line in file, roughly the
%   longest first.  The GSE5479 units are listed when the data are available; the analysis data
%   are prepared here (GSE5479_DATA), before the workers start.
o = repro_setup();
S = gse5479_settings();
gse = exist(fullfile(o.res, 'gse5479', 'data.mat'), 'file') == 2 || ...
      exist(fullfile(o.data, 'GSE5479_Final_processed_data_1.txt'), 'file') == 2;
if gse
    gse5479_data(o);
end
L = {};
L = add_units(L, o, 'sced', 1:12);
L = add_units(L, o, 'pilot', 1:12);
if gse, L = add_units(L, o, 'boot', 1:ceil(o.B / S.chunk)); end
L = add_units(L, o, 'comp', 13:28);
if gse, L = add_units(L, o, 'gse', 1:numel(S.analyses)); end
L = add_units(L, o, 'pilot', 13:44);
L = add_units(L, o, 'comp', 29:44);
L = add_units(L, o, 'thr', 13:44);
L = add_units(L, o, 'sced', 13:46);
fid = fopen(file, 'w');
if ~isempty(L), fprintf(fid, '%s\n', L{:}); end
fclose(fid);
fprintf('%d units of computation are not yet in %s\n', numel(L), o.res);
if ~gse
    fprintf('GSE5479 files not found in %s: Tables 4 and S8-S10 will be skipped\n', o.data);
end
end


function L = add_units(L, o, kind, ids)
for id = ids
    if ~unit_done(o, kind, id), L{end + 1} = sprintf('%s %d', kind, id); end %#ok<AGROW>
end
end
