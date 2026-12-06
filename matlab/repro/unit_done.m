function ok = unit_done(o, kind, id)
%UNIT_DONE  True when every result file of the unit (UNIT_FILES) exists and can be read.
f = unit_files(o, kind, id);
ok = true;
for k = 1:numel(f)
    if exist(f{k}, 'file') ~= 2
        ok = false;
        return;
    end
    try
        w = whos('-file', f{k});
    catch
        w = [];
    end
    if isempty(w)
        ok = false;
        return;
    end
end
end
